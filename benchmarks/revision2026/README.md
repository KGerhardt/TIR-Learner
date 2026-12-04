# Revision benchmarks (2026)

SLURM jobs for the TIR-Learner v4 manuscript revision.

| Job | Cluster | What it answers |
|---|---|---|
| `timing` | Anvil | Stage-wise wall-clock and CPU time, v3 vs v4 (R2; R3 major 1) |
| `r1p4` | Anvil | Superfamily counts before/after the TSD motif fix, fugu and rice (R1 point 4) |
| `rice_tools` | OSC | Rice: v2.5, v3, v4, HiTE, MITE-Hunter, MITE-Tracker, miteFinder; runtime and peak RAM (R2; R3 majors 2, 3) |
| `rice_eval` | OSC | Rice accuracy of each tool's library with RepeatMasker + EDTA `lib-test.pl -cat TIR` (R3 major 3) |

Every run takes a whole node (`--exclusive`) and uses `$THREADS` (48) threads. `/usr/bin/time -v` records peak RAM.

## Setup (once per cluster)

1. Copy `config.sh` to `config.anvil.sh` / `config.osc.sh` and fill in every `FILL_ME`.
2. Anvil: write `$BENCH_ROOT/genomes.tsv` (tab-separated, one line per genome):
   ```
   rice    /path/RICE_GENOME_MSU7.fa    rice
   fugu    /path/fugu.fa                none
   ```
   `species` is `rice`, `maize`, or `none` (no homology modules; VGP animals).
3. Build environments and tools:
   ```
   BENCH_CONFIG=config.anvil.sh bash setup_envs.sh anvil
   BENCH_CONFIG=config.osc.sh   bash setup_envs.sh osc
   ```
   - **wfa2-py** comes from the v0.1.0 GitHub release wheel, so the bioconda recipe
     doesn't need to be merged. If the wheel won't install, the script builds it from source.
   - **v2.5** is TIR-Learner 2.5 as shipped in EDTA 2.1.0. That env also provides
     RepeatMasker and `lib-test.pl` for scoring.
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
cat $BENCH_ROOT/rice/*/eval/*.lib.report
```

`collect_timings.py` sums v3's steps into v4's stages, writes them side by side, and
splits the speedup into two factors: CPU reduction × utilisation gain. Utilisation is
CPU seconds ÷ (wall seconds × threads).

## Notes

- v4 is run with `--stage_timings`. The v3 branch `v3-stage-timers` always times itself.
- TIR-Learner output scored in the accuracy test: `TIR-Learner_FinalAnn_filter.fa`
  (set `TL_LIB_FILE` to use `TIR-Learner_FinalAnn.fa` instead).
- `label_library.py` relabels FASTA headers so RepeatMasker records a TIR class.
  TIR-Learner calls become `#DNA/DTx`. Unclassified MITE tools become `#MITE`.
  HiTE keeps its own class.
- HiTE runs with `--te_type tir`. That limits its output to TIRs, but it may still run every module.
  Check its log before comparing runtimes.
- Expected output files for MITE-Hunter (`rice_Step8_*.fa`), MITE-Tracker
  (`results/rice/all.fasta`) and miteFinder come from their READMEs. Each job fails
  with a clear message if its file is missing.
