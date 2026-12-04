import sys
import os
import multiprocessing
import subprocess
import json

import shutil
import re

import pyfastx

from .genomeSplitter import genomeSplitter
from .new_seq_reader import json_loader, bed_worker, json_structure
from .new_tir_tsd import tsd_tir_checker
from .output_compressor import compress, write_formatted_json

import numpy as np

program_root = os.path.abspath(os.path.dirname(os.path.dirname(__file__)))

reflib_regex = re.compile(r'(.+)##(.+)##(.+)')

def blast_init(wd):
	global workdir
	workdir = wd

def make_one_db(infile):
	output_database = os.path.join(workdir, 'module1', f'{os.path.basename(infile)}.blast.db')
	output_database_check = os.path.join(workdir, 'module1', f'{os.path.basename(infile)}.blast.db.complete')
	
	if not os.path.exists(output_database_check):
		comm = f'makeblastdb -in {infile} -out {output_database} -parse_seqids -dbtype nucl'
		comm = comm.split()
		
		subprocess.run(comm, stdout = subprocess.DEVNULL, stderr = subprocess.DEVNULL)
		with open(output_database_check, 'w') as out:
			pass
			
	return output_database


def blast_ref_vs_genome(args):
	query, database = args[0], args[1]
	original_sequence = os.path.basename(database).replace('.blast.db', '')
	original_sequence = os.path.join(workdir, 'module1', original_sequence)
	
	blast_format = '6 qseqid sseqid length pident gaps mismatch qstart qend sstart send evalue qcovhsp'
	blast_command = f'blastn -max_hsps 5 -perc_identity 80 -qcov_hsp_perc 100 -query {query} -db {database} -outfmt'
	blast_command = blast_command.split()
	blast_command.append(blast_format)
	
	#print(f'Querying {os.path.basename(query)} vs {os.path.basename(database)}')
	proc = subprocess.run(blast_command, capture_output = True, text=True)
	
	seen_values = {}
	cleaned_proc = {}
	
	#Clean blast output to select one best hit per genomic region
	for line in proc.stdout.splitlines():
		segs = line.strip().split('\t')
		genome_seqid = segs[1]
		
		reference_library_seqid = segs[0]
		
		#Get tir type info about the sequence
		tag = re.match(reflib_regex, reference_library_seqid).groups()
		tir_type = tag[1]
		
		#Skip non-tirs; this really shouldn't ever happen with the ref homolog search
		if tir_type != 'NonTIR':
			#Start + stop, 1-indexed because BLAST
			q1, q2 = int(segs[8]), int(segs[9])
			if q2 > q1:
				start, end = q1, q2
			else:
				start, end = q2, q1
				
			#Skip short sequences
			sub_length =  end - start + 1
			if sub_length >= 50:
				#Hit quality score
				evalue = float(segs[10])
				
				#If the genome seqid is new, add a whole new record, which is a dict of starts: {end : info}
				if genome_seqid not in seen_values:
					seen_values[genome_seqid]  = {start:{end:evalue}}
					cleaned_proc[genome_seqid] = {start:{end:tir_type}}
				else:
					#If it's a new start, it must be a new start + end pair, add it
					if start not in seen_values[genome_seqid]:
						seen_values[genome_seqid][start]  = {end:evalue}
						cleaned_proc[genome_seqid][start] = {end:tir_type}
					else:
						#If it's NOT a new end, compare e values and retain the lowest e-value / the single best match
						if end in seen_values[genome_seqid][start]:
							if evalue < seen_values[genome_seqid][start][end]:
								seen_values[genome_seqid][start][end]  = evalue
								cleaned_proc[genome_seqid][start][end] = tir_type
						else:
							#New end just gets added
							seen_values[genome_seqid][start][end]  = evalue
							cleaned_proc[genome_seqid][start][end] = tir_type
		
	#Clean up an unneeded part
	seen_values = None
	
	#Load the relevant genome chunk
	my_seqs = {}
	seqlens = {}
	for name, seq in pyfastx.Fasta(original_sequence, build_index = False):
		my_seqs[name] = seq		
		seqlens[name] = len(seq)
	
	clean_json, final_gff3, final_fasta, keep_indices = homology_records(cleaned_proc, my_seqs, seqlens, original_sequence, 'Module1')
	return original_sequence, clean_json, final_gff3, final_fasta, keep_indices

def homology_records(cleaned_proc, my_seqs, seqlens, source, module):
	#Shared by Module1 (reference hits in the genome) and Module2 (de novo candidates matching the reference library).
	#cleaned_proc: {genome_seqid: {start: {end: tir_type}}}, 1-indexed inclusive TIR-to-TIR coordinates in the chunk.
	#Checks TIR presence + family conservation + family TSD, then formats records and resolves overlaps.
	#Returns (clean_json, gff3_lines, fasta_records, keep_indices), each keyed by seqid.
	
	#translator for revcomp
	rc = str.maketrans('ATCG', 'TAGC')
	
	#Prepare TIR+TSD checker, final output data
	tt = tsd_tir_checker()
	tsd_check_size = 10
	
	result_json = json_structure(seqlens, include_label = True)
	
	tsd_pcts = {}
	tir_pcts = {}
	#process cleaned BLAST output for TIR and TSD presence/absence; most other checks have already been done
	for genome_seqid in cleaned_proc:
		for start in cleaned_proc[genome_seqid]:
			for end in cleaned_proc[genome_seqid][start]:
				tir_type = cleaned_proc[genome_seqid][start][end]
		
				sub_length = end - start + 1
		
				#This is the in-genome homology TIR sequence we're looking at - it should be from TIR-TIR but probably not include TSD
				substring = my_seqs[genome_seqid][start-1:end]
				
				#Because we don't know how big the TIR will be, we extract the longest valid de-novo TIR
				midpt = int(sub_length / 2)
				#Break the sequence in half
				front = substring[0:midpt]
				#Select back half + reverse + complement
				back = substring[-midpt:][::-1].translate(rc)
				
				#Align the halves and check for a >80% similar aligned invert
				has_tir, left_tir_size, right_tir_size, ref_starts_at, query_starts_at, pct = tt.wfa_align(front, back, min_size = 10, min_similarity = 0.8)
					
				#If such a region is found, proceed
				if has_tir:
					#Check if the TIR starts or ends with the correct sequence for the recovered type
					conserved_ok = tt.check_tir_conservation(tir_type, front, back)
					
					#If the TIR start is correct, proceed
					if conserved_ok:
						
						#Extend the genome slice 10 bp left and right
						tsd_left_start = max([0, start - tsd_check_size-1])
						left_tsd_string = my_seqs[genome_seqid][tsd_left_start:(tsd_left_start+tsd_check_size)]
						right_tsd_string = my_seqs[genome_seqid][(end):(end+tsd_check_size)]
						
						#Find the longest correctly positioned TSD in that region at or above 80% seqid
						has_tsd, left_tsd_size, right_tsd_size, tsd_percent = tt.check_tsd(left_tsd_string, 
																			right_tsd_string, 
																			tir_type = tir_type,
																			min_similarity = 0.8)
						
						#If such a TSD exists, add it as a record
						if has_tsd:
							#Stops with TSD included
							full_element_start = start - left_tsd_size
							full_element_stop = end + right_tsd_size
							
							if genome_seqid not in tsd_pcts:
								tsd_pcts[genome_seqid] = []
								tir_pcts[genome_seqid] = []
							
							tsd_pcts[genome_seqid].append(tsd_percent)
							tir_pcts[genome_seqid].append(pct)
							
							#This should include tsd and TIR percentages...
							result_json.add_record(seqid = genome_seqid, 
												start = full_element_start, 
												stop = full_element_stop, 
												tsd1 = left_tsd_size, 
												tsd2 = right_tsd_size,
												tir1 = left_tir_size, 
												tir2 = right_tir_size, 
												tir_label = tir_type)
	
	#Sort records for use
	result_json.sort_records()
	
	#Spoof loading the genome since we already did that once
	#Python copy by ref for dicts is actually useful, here
	bl = bed_worker((source, result_json.json_record), has_names = True)
	bl.source = source
	bl.my_ref_genome = my_seqs
	bl.my_seqlens = seqlens
	
	tir_types, tsd_pcts, tir_pcts = bl.convert_json_to_sequences_for_BLAST(tsd_pcts, tir_pcts, minimum_seq_size = 0)
	#for this code, passing indices is just 1:num_seqs
	clean_json, final_gff3, final_fasta, keep_indices = bl.cnn_filter_json(passing_indices = list(
																							range(0, len(bl.my_loaded_sequences))
																							),
																			tir_types = tir_types,
																			tsd_percents = tsd_pcts,
																			tir_percents = tir_pcts,
																			module = module)
	
	return clean_json, final_gff3, final_fasta, keep_indices
	
#This is the code for executing a de-novo sequences vs. reference libraries search.
#
def json_blast(args):
	workload, target_database = args
	bl = bed_worker(workload, has_names = True, working_directory = '.')
	
	bl.load_refgen()
	bl.convert_json_to_sequences(index_names = True)
	bl.fake_fasta()
	
	blast_format = '6 qseqid sseqid length pident gaps mismatch qstart qend sstart send evalue qcovhsp'
	blast_command = f'blastn -max_hsps 5 -perc_identity 80 -qcov_hsp_perc 80 -db {target_database} -outfmt'
	
	blast_command = blast_command.split()
	blast_command.append(blast_format)
		
	proc = subprocess.run(blast_command, input = bl.my_loaded_sequences, capture_output = True, text = True)
	
	#All we need to do here is filter the input JSON and write a "no_homologs" output, 
	#which really just means return "no_homolog" indices to main
	
	#Record all the appearances of every unique GRF or TIRvish record that passes 80% id, 80 qcovhsp filters,
	#with the TIR superfamily of its best (lowest e-value) reference hit, as v3 Module 2 labels them
	sequences_with_homolog_hits = {}
	best_hit = {}
	for line in proc.stdout.splitlines():
		segs = line.strip().split('\t')
		grf_or_tirvish_name = segs[0]
		tir_type = re.match(reflib_regex, segs[1]).groups()[1]
		evalue = float(segs[10])
		seqid = grf_or_tirvish_name.split(':')[0]
		if seqid not in sequences_with_homolog_hits:
			sequences_with_homolog_hits[seqid] = set([grf_or_tirvish_name])
		else:
			sequences_with_homolog_hits[seqid].add(grf_or_tirvish_name)
		if tir_type != 'NonTIR' and (grf_or_tirvish_name not in best_hit or evalue < best_hit[grf_or_tirvish_name][0]):
			best_hit[grf_or_tirvish_name] = (evalue, tir_type)
	
	#Module 2: candidates with a reference match, TIR-to-TIR span (TSD removed), checked like Module 1 hits
	m2_proc = {}
	for name, (evalue, tir_type) in best_hit.items():
		fields = dict(f.split('=') for f in name.split(':')[1:])
		seqid = name.split(':')[0]
		start = int(fields['start']) + int(fields['tsd1_sz'])
		end = int(fields['stop']) - int(fields['tsd2_sz'])
		if end - start + 1 >= 50:
			m2_proc.setdefault(seqid, {}).setdefault(start, {})[end] = tir_type
	m2 = homology_records(m2_proc, bl.my_ref_genome, bl.my_seqlens, bl.source, 'Module2') if m2_proc else None
	
	#prepare output repository
	non_homolog_records = {}
	#Every seqid in the workload, so a chunk with no hits at all keeps all of its candidates
	for seqid in bl.homolog_filter_indices:
		#Collect all the original sequence names
		all_seqs = set(list(bl.homolog_filter_indices[seqid].keys()))
		
		#Use set difference to find sequences that have no blast hits
		non_homologs = all_seqs - sequences_with_homolog_hits.get(seqid, set())
		
		#If there are any, record the positional indices of those sequences within the JSON under that seqid header
		if len(non_homologs) > 0:
			non_homolog_records[seqid] = []
			for key in non_homologs:
				non_homolog_records[seqid].append(bl.homolog_filter_indices[seqid][key])
			
			#And sort those indices for easier retrieval, since key sorting will almost certainly not preserve order
			non_homolog_records[seqid].sort()
			
		#print(bl.source, seqid)
		#print(non_homolog_records[seqid])
		
	return bl.source, non_homolog_records, m2

class blaster:
	def __init__(self, reference_genome, species, working_dir, threads = 1):
		self.rg = reference_genome
		self.species = species
		
		self.species_libraries = None
		
		self.wd = working_dir
		self.blast_dir = os.path.join(self.wd, 'module1')
		if not os.path.exists(self.blast_dir):
			os.makedirs(self.blast_dir, exist_ok = True)
		
		self.threads = threads
		
		self.gs = genomeSplitter(genome_file = self.rg,
								output_directory = self.blast_dir,
								chunk_size = 0,
								#Use a safe overlap size, Ensure that extension is possible later
								overlap_size = 0,
								minimum_seq_size = 0,
								procs = self.threads,
								smart = False,
								post_index = False,
								verbose = True,
								overwrite = False,
								do_bedtools_prep = True)
		
		self.reference_genome_chunks = None
		
		self.ref_blast_databases = None
		
		self.library_blast_dbs = None
		
		self.get_species_ref()

		self.ref_homolog_file = None
		self.tirvish_homologs = None
		self.grf_homologs = None
		
		
	def get_species_ref(self):
		#global species_ref_dict
		#species_ref_dict = {}
	
		reference_libraries = os.path.join(program_root, 'JointRefLib')
		self.species_libraries = []
		for f in os.listdir(reference_libraries):
			if self.species in f:
				if f.endswith('_TEs.fasta'):
					this_library = os.path.join(reference_libraries, f)
					self.species_libraries.append(this_library)
					#for record in pyfastx.Fasta(this_library, build_index = True):
					#	species_ref_dict[record.name] = record.description
			
		#Sort by size to push longer searches earlier
		self.species_libraries.sort(key=lambda x: os.path.getsize(x), reverse=True)
			
	#Create a set of reference blast databases from the input genome chunks
	def make_reference_blast_databases(self):		
		self.ref_blast_databases = []
		with multiprocessing.Pool(self.threads, initializer=blast_init, initargs=(self.wd,)) as pool:
			for r in pool.imap_unordered(make_one_db, self.reference_genome_chunks):
				self.ref_blast_databases.append(r)
		
		#Sort by file size, descending; useful for load balancing as best as possible
		self.ref_blast_databases.sort(key=lambda x: os.path.getsize(f'{x}.nsq'), reverse=True)
		
	#This code will have to be aware of genome split boundaries so it can encode which sub-file sequences ought to be retrieved from
	#For short sequences, this means just knowing which file each short sequence is contained within / need a record of: 
	#seqid : is_long + short_seq : my_file + long_seq : break starts ends
	def ref_blast(self, queries, targets):
		args = []
		for query_file in queries:
			for blast_db in targets:
				next_arg = (query_file, blast_db,)
				args.append(next_arg)
		
		mod1_gff = os.path.join(self.wd, 'module1', 'Module1_homology_hits_against_genome_gff.txt')
		mod1_gff_filt= os.path.join(self.wd, 'module1', 'Module1_homology_hits_against_genome_gff_filtered.txt')
		mod1_fasta = os.path.join(self.wd, 'module1', 'Module1_homology_hits_against_genome_fa.txt')
		mod1_fasta_filt = os.path.join(self.wd, 'module1', 'Module1_homology_hits_against_genome_fa_filtered.txt')
		json_outfile = os.path.join(self.wd, 'module1', 'Module1_homology_hits_against_genome_json.txt')
		
		with open(mod1_fasta, 'w') as o1, open(mod1_gff, 'w') as o2, open(mod1_fasta_filt, 'w') as o3, open(mod1_gff_filt, 'w') as o4:
				#could use a progress tracker.

			#We put a bunch if info into this function and then filter what we need
			final_json = {}
			with multiprocessing.Pool(self.threads, initializer=blast_init, initargs=(self.wd,)) as pool:
				#blast_ref_vs_genome returns (seqid, json, gff3, fasta, keeps); unpacking fasta/gff3 the other way round swapped the two output files
				for og_seqid, this_result, gff3, fasta, keeps in pool.imap_unordered(blast_ref_vs_genome, args):
					for seqid in keeps:
						this_result[seqid]['sequence_kept_after_overlaps'] = keeps[seqid].astype(int).tolist()
						for i in range(0, keeps[seqid].shape[0]):
							print(fasta[seqid][i], file = o1)
							print(gff3[seqid][i], file = o2)
							if keeps[seqid][i]:
								print(fasta[seqid][i], file = o3)
								print(gff3[seqid][i], file = o4)

					final_json[og_seqid] = this_result
		
		write_formatted_json(final_json, json_outfile)
			
		return json_outfile, mod1_fasta, mod1_fasta_filt, mod1_gff, mod1_gff_filt
	
	
	#Functionally module 1
	def genome_homology(self):
		checkf = os.path.join(self.wd, 'checkpoints', 'Module1_homology_hits_against_genome_json.txt')
		checkf2 = os.path.join(self.wd, 'checkpoints', 'Module1_homology_hits_against_genome_fa.txt')
		checkf3 = os.path.join(self.wd, 'checkpoints', 'Module1_homology_hits_against_genome_fa_filtered.txt')
		checkf4 = os.path.join(self.wd, 'checkpoints', 'Module1_homology_hits_against_genome_gff.txt')
		checkf5 = os.path.join(self.wd, 'checkpoints', 'Module1_homology_hits_against_genome_gff_filtered.txt')
		
		if not os.path.exists(checkf):
			print("BLASTing reference sequences against genome...")
			
			#Split the genome into #threads chunks
			self.reference_genome_chunks = self.gs.approx_even()
			self.make_reference_blast_databases()
			
			json_outfile, mod1_fasta, mod1_fasta_filt, mod1_gff, mod1_gff_filt = self.ref_blast(self.species_libraries, 
																								self.ref_blast_databases)
			
			#Compress beforehand to make copy lighter weight
			compress(json_outfile, self.threads)
			if os.path.exists(f'{json_outfile}.gz'):
				shutil.copy(f'{json_outfile}.gz', f'{checkf}.gz')
			else:
				shutil.copy(json_outfile, checkf)
			
			shutil.copy(mod1_fasta, checkf2)
			shutil.copy(mod1_fasta_filt, checkf3)
			shutil.copy(mod1_gff, checkf4)
			shutil.copy(mod1_gff_filt, checkf5)
			
		else:
			print('Reflib vs. genome homology search already completed.')
			
		self.ref_homolog_file = checkf
		
	#Prep work for module 2, assumes GRF has already been run
	def make_library_databases(self):
		self.library_blast_dbs = []
	
		self.get_species_ref()
				
		ok_threads = min([self.threads, len(self.species_libraries)])
		with multiprocessing.Pool(ok_threads, initializer=blast_init, initargs=(self.wd,)) as pool:
			for r in pool.imap_unordered(make_one_db, self.species_libraries):
				self.library_blast_dbs.append(r)
				
		#Sort by size descending
		self.library_blast_dbs.sort(key=lambda x: os.path.getsize(f'{x}.nsq'), reverse=True)
		
	def blast_from_json(self, json_file):
		print(f'BLASTing {json_file}')
		json_manager = json_loader(working_dir = self.wd)
		
		json_manager.load_json(json_file, get_names = True)
		
		args = [(w, self.library_blast_dbs[0],) for w in json_manager.workloads]
		json_manager.workloads = None
		
		clean_json_data = {}
		
		with multiprocessing.Pool(self.threads) as pool:
			for source_file, non_homolog_indices, m2 in pool.imap_unordered(json_blast, args):
				if m2 is not None:
					_, gff3, fasta, keeps = m2
					for seqid in keeps:
						for i in range(keeps[seqid].shape[0]):
							self.m2_lines.append((gff3[seqid][i], fasta[seqid][i], bool(keeps[seqid][i])))
				clean_json_data[source_file] = {}
				#original = json_manager.json_data[source_file]
				for seqid in non_homolog_indices:
					clean_json_data[source_file][seqid] = {'seq_length':json_manager.json_data[source_file][seqid]['seq_length'],
															'chunking_offset':json_manager.json_data[source_file][seqid]['chunking_offset'],
															'seq_start_incl_tsd':[],
															'seq_stop_incl_tsd':[],
															'tsd1_size':[],
															'tsd2_size':[],
															'tir1_size':[],
															'tir2_size':[]}
															
					for index in non_homolog_indices[seqid]:
						clean_json_data[source_file][seqid]['seq_start_incl_tsd'].append(json_manager.json_data[source_file][seqid]['seq_start_incl_tsd'][index])
						clean_json_data[source_file][seqid]['seq_stop_incl_tsd'].append(json_manager.json_data[source_file][seqid]['seq_stop_incl_tsd'][index])
						clean_json_data[source_file][seqid]['tsd1_size'].append(json_manager.json_data[source_file][seqid]['tsd1_size'][index])
						clean_json_data[source_file][seqid]['tsd2_size'].append(json_manager.json_data[source_file][seqid]['tsd2_size'][index])
						clean_json_data[source_file][seqid]['tir1_size'].append(json_manager.json_data[source_file][seqid]['tir1_size'][index])
						clean_json_data[source_file][seqid]['tir2_size'].append(json_manager.json_data[source_file][seqid]['tir2_size'][index])
					
					#free up some space
					json_manager.json_data[source_file][seqid] = None
					
		return clean_json_data	
		
	def blast_de_novo(self):
		de_novo_directory = os.path.join(self.wd, 'checkpoints')
		self.m2_lines = []
		m2_check = os.path.join(self.wd, 'checkpoints', 'Module2_homology_matched_de_novo_gff.txt')
		m2_done = os.path.exists(m2_check)
		grf_json     = os.path.join(de_novo_directory, 'GRF_json.txt')
		tirvish_json = os.path.join(de_novo_directory, 'TIRVish_json.txt')
		
		has_grf = os.path.exists(grf_json)
		has_tirv = os.path.exists(tirvish_json)
		
		if has_tirv:
			checkf = os.path.join(self.wd, 'checkpoints', 'TIRVish_json_no_homologs.txt')
			
			if not os.path.exists(checkf):
				clean_json = self.blast_from_json(tirvish_json)
				non_homolog_tirvish_json_file = os.path.join(self.wd, 'module1', 'TIRVish_json_no_homologs.txt')
				write_formatted_json(clean_json, non_homolog_tirvish_json_file)
					
				shutil.copy(non_homolog_tirvish_json_file, checkf)
				compress(checkf, self.threads)
			else:
				print('TIRVish homology search already completed.')
			
			self.tirvish_homologs = checkf
			
		if has_grf:
			checkf = os.path.join(self.wd, 'checkpoints', 'GRF_json_no_homologs.txt')
			if not os.path.exists(checkf):
				clean_json = self.blast_from_json(grf_json)
				non_homolog_grf_json_file = os.path.join(self.wd, 'module1', 'GRF_json_no_homologs.txt')
				write_formatted_json(clean_json, non_homolog_grf_json_file)
					
				shutil.copy(non_homolog_grf_json_file, checkf)
				compress(checkf, self.threads)
			else:
				print('GRF homology search already completed.')
			
			self.grf_homologs = checkf
		
		#Module 2 output (written once both de novo sources are searched; kept in checkpoints for resumes)
		if not m2_done:
			write_module2(self.m2_lines, os.path.join(self.wd, 'checkpoints'))
		self.m2_lines = None
			
	def de_novo_homology(self):
		self.make_library_databases()
		self.blast_de_novo()
		


def _gff_key(gff_line):
	c = gff_line.split('\t')
	return c[0], int(c[3]), int(c[4])

def write_module2(m2_lines, out_dir):
	#GRF and TIRvish often find the same element: keep the first of any records sharing a start or an end (v3 rule)
	m2_lines.sort(key = lambda x: _gff_key(x[0]))
	names = {'gff': 'Module2_homology_matched_de_novo_gff.txt', 'fa': 'Module2_homology_matched_de_novo_fa.txt',
			'gff_f': 'Module2_homology_matched_de_novo_gff_filtered.txt', 'fa_f': 'Module2_homology_matched_de_novo_fa_filtered.txt'}
	seen_start, seen_end = set(), set()
	with open(os.path.join(out_dir, names['gff']), 'w') as o1, open(os.path.join(out_dir, names['fa']), 'w') as o2, \
		 open(os.path.join(out_dir, names['gff_f']), 'w') as o3, open(os.path.join(out_dir, names['fa_f']), 'w') as o4:
		for gff, fa, keep in m2_lines:
			sq, st, en = _gff_key(gff)
			if (sq, st) in seen_start or (sq, en) in seen_end:
				continue
			seen_start.add((sq, st)); seen_end.add((sq, en))
			print(gff, file = o1); print(fa, file = o2)
			if keep:
				print(gff, file = o3); print(fa, file = o4)

def _read_pairs(gff_file, fa_file):
	#gff lines and 2-line fasta records written in step, one per element
	with open(gff_file) as g, open(fa_file) as f:
		gffs = [l.rstrip('\n') for l in g if l.strip()]
		fl = [l.rstrip('\n') for l in f if l.strip()]
	fas = ['\n'.join(fl[i:i+2]) for i in range(0, len(fl), 2)]
	assert len(gffs) == len(fas), f'{gff_file} and {fa_file} differ in record count'
	return list(zip(gffs, fas))

def merge_homology_into_final(check_dir, final_fa, final_g3, final_fa_filt, final_g3_filt):
	#Species mode, as v3's FinalAnn: Module1 (reference hits) + Module2 (de novo candidates matching the reference)
	#+ CNN calls. A record sharing a start or an end with a higher-priority record is dropped (Module1 > Module2 > CNN),
	#v3's _combine_all rule. No Module1/Module2 files (no -s): the CNN output is left untouched.
	sources = [('Module1_homology_hits_against_genome_gff.txt', 'Module1_homology_hits_against_genome_fa.txt',
				'Module1_homology_hits_against_genome_gff_filtered.txt', 'Module1_homology_hits_against_genome_fa_filtered.txt'),
			   ('Module2_homology_matched_de_novo_gff.txt', 'Module2_homology_matched_de_novo_fa.txt',
				'Module2_homology_matched_de_novo_gff_filtered.txt', 'Module2_homology_matched_de_novo_fa_filtered.txt')]
	sources = [[os.path.join(check_dir, f) for f in s] for s in sources]
	sources = [s for s in sources if all(os.path.exists(f) for f in s)]
	if not sources:
		return
	for idx, (fa_out, g3_out) in enumerate([(final_fa, final_g3), (final_fa_filt, final_g3_filt)]):
		records = []
		for s in sources:
			records += _read_pairs(s[2*idx], s[2*idx+1])
		records += _read_pairs(g3_out, fa_out)
		seen_start, seen_end, kept = set(), set(), []
		for gff, fa in records:
			sq, st, en = _gff_key(gff)
			if (sq, st) in seen_start or (sq, en) in seen_end:
				continue
			seen_start.add((sq, st)); seen_end.add((sq, en))
			kept.append((gff, fa))
		kept.sort(key = lambda x: _gff_key(x[0]))
		with open(g3_out, 'w') as og, open(fa_out, 'w') as of:
			for gff, fa in kept:
				print(gff, file = og); print(fa, file = of)
