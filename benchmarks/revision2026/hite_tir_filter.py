"""HiTE's TIR filter applied to TIR-Learner v4's rice library (exploratory).

HiTE 3.3.3 (module/judge_TIR_transposons.py, is_transposons) judges TIR candidates with
Util.flank_region_align_v5, three passes, each on the previous pass's consensi:
  - full-length genome copies of each candidate (minimap2 -ax map-ont, <= 100 copies), +-50 bp flanks;
    copies > 1 kb are first judged on their outer 500 + 500 bp
  - MAFFT alignment of the copies; >= 2 full-length copies needed
  - homologous-boundary test (judge_boundary_v5): the copies agree inside the element (sliding 20-column
    windows, 70-95 % identity by copy number) and diverge in the flanks; homology that runs past the
    boundary means the candidate is part of a longer repeat and is rejected
  - candidates starting TG and ending CA (LTR termini) are rejected
  - <= 5 copies: kept only with a TIR found by itrsearch or a >= 95 % complete transposase (TIRPeps.lib)
then drops consensi shorter than 80 bp. HiTE clusters candidates first with
cd-hit-est -aS 0.95 -aL 0.95 -c 0.8 -G 0 -g 1 -A 80 (hite_filter.sbatch does the same).

  run      inside the HiTE container:  python hite_tir_filter.py run <candidates.fa> <genome.fa> <work dir> <threads>
  collect  on the host:                python3 -I hite_tir_filter.py collect <rice dir>
           writes the scoring libraries (labels are v4's, so lib-test.py sees each entry's superfamily):
             hf_cdhit  cd-hit representatives, no filter (control for the clustering)
             hf_keep   v4 sequences of the representatives that pass HiTE's filter
             hf_cons   HiTE's refined consensi of the same entries
"""
import os
import sys

MIN_TE_LEN = 80     # HiTE --min_TE_len default


def run(cands, genome, work, threads):
    sys.path.insert(0, "/HiTE")
    sys.path.insert(0, "/HiTE/module")
    from Util import Logger, flank_region_align_v5, read_fasta, store_fasta
    log = Logger(os.path.join(work, "hite_tir_filter.log"), level="debug")
    low_copy = os.path.join(work, "all_low_copy_tir.fa")
    open(low_copy, "w").close()
    inp = cands
    for i in range(3):
        out = os.path.join(work, f"pass.r{i}.fa")
        flank_region_align_v5(inp, out, 50, genome, os.path.join(work, "split_ref"), "tir", work, threads,
                              "v4", log, "/HiTE/tools/ready_for_MSA.sh", 1, 0, i, low_copy, "cons")
        names, seqs = read_fasta(out)
        print(f"pass {i}: {len(names)} of {len(read_fasta(inp)[0])} kept", flush=True)
        inp = out
    names, seqs = read_fasta(inp)
    store_fasta({n: s for n, s in seqs.items() if len(s) >= MIN_TE_LEN}, os.path.join(work, "passed.fa"))


def fasta(path):
    name, seq = None, []
    for line in open(path):
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(seq)
            name, seq = line[1:].strip().split()[0], []
        else:
            seq.append(line.strip())
    if name is not None:
        yield name, "".join(seq)


def collect(rice):
    work = os.path.join(rice, "hf_work")
    lib = dict(fasta(os.path.join(rice, "v4", "library.fa")))
    reps = dict(fasta(os.path.join(work, "cdhit.fa")))
    passed = dict(fasta(os.path.join(work, "passed.fa")))
    unknown = [n for n in passed if n not in lib]
    if unknown:
        sys.exit(f"{len(unknown)} passed names are not in v4/library.fa, e.g. {unknown[0]}")
    variants = {"hf_cdhit": reps, "hf_keep": {n: lib[n] for n in passed}, "hf_cons": passed}
    total_bp = sum(len(s) for s in lib.values())
    with open(os.path.join(rice, "variants_summary.tsv"), "a") as summ:
        for v, seqs in variants.items():
            d = os.path.join(rice, v)
            os.makedirs(d, exist_ok=True)
            with open(os.path.join(d, "library.fa"), "w") as out:
                out.writelines(f">{n}\n{s}\n" for n, s in seqs.items())
            bp = sum(len(s) for s in seqs.values())
            rule = {"hf_cdhit": "cd-hit-est representatives (HiTE settings), no filter",
                    "hf_keep": "representatives passing HiTE's TIR filter, v4 sequence",
                    "hf_cons": "representatives passing HiTE's TIR filter, HiTE consensus"}[v]
            summ.write(f"{v}\t{rule}\t{len(seqs)}\t{len(seqs) / len(lib):.3f}\t{bp}\t{bp / total_bp:.3f}\n")
            print(f"{v}: {len(seqs)} entries ({len(seqs) / len(lib):.1%} of v4's {len(lib)}), "
                  f"{bp / 1e6:.2f} Mbp ({bp / total_bp:.1%})")
    vf = os.path.join(rice, "variants.txt")
    have = open(vf).read().split() if os.path.exists(vf) else []
    open(vf, "w").write(" ".join(have + [v for v in variants if v not in have]) + "\n")
    print(f"score with: EVAL_TOOLS=\"{' '.join(variants)}\" BENCH_CONFIG=config.osc.sh bash submit.sh rice_variants")


if __name__ == "__main__":
    if len(sys.argv) == 6 and sys.argv[1] == "run":
        run(sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5]))
    elif len(sys.argv) == 3 and sys.argv[1] == "collect":
        collect(sys.argv[2])
    else:
        sys.exit(__doc__)
