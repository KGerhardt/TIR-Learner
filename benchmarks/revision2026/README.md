# Revision benchmarks (2026)

SLURM jobs for the TIR-Learner v4 manuscript revision.

| Job | Cluster | What it answers |
|---|---|---|
| `timing` | OSC (Anvil also works) | Stage-wise wall-clock and CPU time, v3 vs v4 (R2; R3 major 1) |
| `shrimp_timing` | OSC | Fig 2A: v3 vs v4 on the Pacific white shrimp assembly and seeded ~312 / ~640 Mbp contig subsets, same nodes for both (`get_shrimp.sh` first). v2 is no longer timed. |
| `r1p4` | OSC (Anvil also works) | Superfamily counts before/after the TSD motif fix, fugu and rice (R1 point 4) |
| `rice_tools` | OSC | Rice: v2.5, v3, v4, HiTE, MITE-Hunter, MITE-Tracker, miteFinder; runtime and peak RAM (R2; R3 majors 2, 3) |
| `rice_eval` | OSC | Rice accuracy: each tool's library masks the genome (MaskerAide), scored against the curated rice library's mask with EDTA `lib-test.py` (R3 major 3) |

Every run takes a whole node (`--exclusive`) and uses `$THREADS` (48) threads. `/usr/bin/time -v` records peak RAM.

## Setup (once per cluster)

1. Copy `config.sh` to `config.anvil.sh` / `config.osc.sh` and fill in the `FILL_ME`s.
   `submit.sh` checks only the settings each job uses. `MASKERAIDE_PACK` is OSC-only; `FUGU_GENOME` defaults to the `get_vgp.sh` download.
2. OSC: MaskerAide is a private repository, so build a source pack on a machine that has it,
   then copy the pack over. The pack vendors every crate, so it builds offline:
   ```
   MaskerAide/tools/make_pack.sh HEAD .        # -> maskeraide-<sha>.tar.gz
   scp maskeraide-<sha>.tar.gz osc:...         # set MASKERAIDE_PACK to its path
   ```
3. Timing genomes: `get_vgp.sh` writes `$BENCH_ROOT/genomes.tsv` (tab-separated, one line per genome):
   ```
   rice    $BENCH_ROOT/data/rice/RICE_GENOME_MSU7.fa    rice      (write the path out in full)
   fugu    /path/fugu.fa                none
   ```
   `species` is `rice`, `maize`, or `none` (no homology modules; VGP animals).
4. Build environments and tools, and download the rice inputs (`get_rice.sh`):
   ```
   BENCH_CONFIG=config.anvil.sh bash setup_envs.sh anvil
   BENCH_CONFIG=config.osc.sh   bash setup_envs.sh osc
   ```
   - **wfa2-py** comes from the v0.1.0 GitHub release wheel, so the bioconda recipe
     doesn't need to be merged. If the wheel won't install, the script builds it from source.
   - **Rice** (`get_rice.sh`, both clusters): the MSU7 genome from rice.uga.edu, plus
     `Rice_MSU7.fasta.std7.0.1.out.gz`, the curated `rice7.0.1.liban` library's
     whole-genome mask (the standard). The standard is pinned to an EDTA commit, and every
     file is checked by sha256.
   - **v2.5** is TIR-Learner 2.5 as shipped in EDTA 2.1.0.
   - **Scoring** (OSC): MaskerAide is built from the pack into `$TOOLS_DIR/maskeraide/bin`.
     EDTA's `lib-test.py` is fetched at the same commit as the standard. A 200 kb smoke
     test fills `MASKERAIDE_HOME` once, so the array tasks don't each download Dfam data.
   - **Peer tools** are built from source: MITE-Tracker, MITE-Hunter (original code,
     legacy BLAST) and miteFinder. HiTE uses the authors' container,
     `docker://kanghu/hite:3.3.3`, through apptainer.

## Run

```
BENCH_CONFIG=config.anvil.sh bash submit.sh timing
BENCH_CONFIG=config.anvil.sh bash submit.sh r1p4
BENCH_CONFIG=config.osc.sh   bash submit.sh rice_tools
BENCH_CONFIG=config.osc.sh   bash submit.sh rice_eval      # after rice_tools finishes
```

## Collect

```
python collect_timings.py $BENCH_ROOT/timing --threads 48 --out timing_summary
cat $BENCH_ROOT/r1p4/*/superfamily_counts.tsv
python collect_accuracy.py $BENCH_ROOT/rice --out rice_accuracy.tsv   # TIR metrics + runtime/RAM per tool
```

`collect_timings.py` sums v3's steps into v4's stages, writes them side by side, and
splits the speedup into two factors: CPU reduction × utilisation gain. Utilisation is
CPU seconds ÷ (wall seconds × threads).

## Notes

- v4 is run with `--stage_timings`. The v3 branch `v3-stage-timers` always times itself.
- TIR-Learner output scored in the accuracy test: `TIR-Learner_FinalAnn_filter.fa`
  (set `TL_LIB_FILE` to use `TIR-Learner_FinalAnn.fa` instead).
- Accuracy follows the EDTA benchmark (Ou et al. 2019). Each tool's library masks the genome
  with `-q -no_is -norna -nolow -div 40 -cutoff 225`, using MaskerAide, whose output
  is byte-identical to RepeatMasker's. `lib-test.py` then compares that mask, base by base, with
  the curated standard. Its TIR category includes MITE hits.
- `label_library.py` relabels FASTA headers so the mask records a TIR class.
  TIR-Learner calls become `#DNA/DTx`. Unclassified MITE tools become `#MITE`.
  HiTE keeps its own class.
- HiTE runs with `--te_type tir`. That limits its output to TIRs, but it may still run every module.
  Check its log before comparing runtimes.
- Expected output files for MITE-Hunter (`rice_Step8_*.fa`), MITE-Tracker
  (`results/rice/all.fasta`) and miteFinder come from their READMEs. Each job fails
  with a clear message if its file is missing.
