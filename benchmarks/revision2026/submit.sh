#!/bin/bash
# Submit a benchmark job with the cluster settings from the config file.
#   BENCH_CONFIG=config.anvil.sh bash submit.sh timing      # v3 + v4 stage timings, every genome in genomes.tsv
#   BENCH_CONFIG=config.osc.sh   bash submit.sh shrimp_timing  # v3 + v4 on the Fig 2A shrimp sets (get_shrimp.sh first)
#   BENCH_CONFIG=config.anvil.sh bash submit.sh r1p4        # R1.4 superfamily counts, fugu + rice, 3 code versions
#   BENCH_CONFIG=config.osc.sh   bash submit.sh rice_tools  # rice: v2.5, v3, v4, HiTE, MITE-Hunter, MITE-Tracker, miteFinder
#   BENCH_CONFIG=config.osc.sh   bash submit.sh rice_eval   # MaskerAide mask + EDTA lib-test.py for each tool (after rice_tools)
#   BENCH_CONFIG=config.osc.sh   bash submit.sh rice_variants   # the same for filter_variants.py's filtered v4 libraries
#   BENCH_CONFIG=config.osc.sh   bash submit.sh hite_filter     # HiTE's TIR filter on v4's rice library (exploratory)
#   ARRAY=0-2,4-6 bash submit.sh rice_tools   # only some tasks (task numbers as in the .sbatch file)
# timing and r1p4 (whole array) refuse to submit while a job of the same name is queued or running (FORCE=1 overrides);
# with ARRAY= they submit only those tasks, e.g. ARRAY=1-15:2 reruns the v4 timing tasks.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
export BENCH_CONFIG="${BENCH_CONFIG:-config.sh}"
source "$HERE/$BENCH_CONFIG"
source "$HERE/common.sh"
need() {  # refuse to submit while a setting this job uses is still FILL_ME
  require SLURM_ACCOUNT SLURM_PARTITION BENCH_ROOT CONDA_ROOT "$@"
  mkdir -p "$BENCH_ROOT/logs"
}

once() {  # timing/r1p4 tasks share output folders: a second copy of the array would clobber the first
  [ "${FORCE:-0}" = 1 ] && return
  local running; running=$(squeue -h -u "$USER" -n "$1" -o %i 2> /dev/null | sort -u | tr '\n' ' ')
  [ -z "$running" ] || { echo "$1 is already queued or running (jobs: $running). scancel it first, or FORCE=1."; exit 1; }
}

COMMON=(--account="$SLURM_ACCOUNT" --partition="$SLURM_PARTITION" --time="$WALLTIME"
        --nodes=1 --ntasks=1 --cpus-per-task="$THREADS"
        --output="$BENCH_ROOT/logs/%x_%A_%a.log" --export=ALL,BENCH_CONFIG="$BENCH_CONFIG",BENCH_DIR="$HERE")
[ "$EXCLUSIVE" = "1" ] && COMMON+=(--exclusive)      # whole node; 0 for shared partitions
[ -n "$MEM" ] && COMMON+=(--mem="$MEM")             # e.g. 180G; empty = the partition's default

case "${1:?job name}" in
  timing)
    need; [ -n "${ARRAY:-}" ] || once tl_timing; n=$(grep -cv '^\s*\(#\|$\)' "$GENOMES_TSV")
    sbatch "${COMMON[@]}" --time="$TIMING_WALLTIME" --job-name=tl_timing --array="${ARRAY:-0-$((2 * n - 1))}" "$HERE/timing.sbatch" ;;
  shrimp_timing)
    need; [ -s "$SHRIMP_TSV" ] || { echo "no $SHRIMP_TSV: run get_shrimp.sh first"; exit 1; }
    [ -n "${ARRAY:-}" ] || once tl_shrimp; n=$(grep -cv '^\s*\(#\|$\)' "$SHRIMP_TSV")
    TIMING_GENOMES="$SHRIMP_TSV" TIMING_SUBDIR=timing_shrimp \
      sbatch "${COMMON[@]}" --time="$TIMING_WALLTIME" --job-name=tl_shrimp --array="${ARRAY:-0-$((2 * n - 1))}" "$HERE/timing.sbatch" ;;
  r1p4)
    need FUGU_GENOME; [ -n "${ARRAY:-}" ] || once tl_r1p4; sbatch "${COMMON[@]}" --job-name=tl_r1p4 --array="${ARRAY:-0-5}" "$HERE/r1p4_counts.sbatch" ;;
  rice_tools)
    need; sbatch "${COMMON[@]}" --job-name=tl_rice --array="${ARRAY:-0-6}" "$HERE/rice_tools.sbatch" ;;
  rice_eval)
    need; sbatch "${COMMON[@]}" --job-name=tl_rice_eval --array="${ARRAY:-0-6}" "$HERE/rice_eval.sbatch" ;;
  hite_filter)     # HiTE's TIR filter on v4's rice library (hite_tir_filter.py); then submit.sh rice_variants
    need; sbatch "${COMMON[@]}" --job-name=tl_hite_filter "$HERE/hite_filter.sbatch" ;;
  rice_variants)   # score the filtered v4 libraries written by filter_variants.py
    need; V="$BENCH_ROOT/rice/variants.txt"   # or an explicit list: EVAL_TOOLS="ex20 ex50" submit.sh rice_variants
    [ -n "${EVAL_TOOLS:-}" ] || [ -s "$V" ] || { echo "no $V: run python3 -I filter_variants.py $BENCH_ROOT/rice"; exit 1; }
    L="${EVAL_TOOLS:-$(cat "$V")}"; n=$(wc -w <<< "$L")
    EVAL_TOOLS="$L" sbatch "${COMMON[@]}" --job-name=tl_rice_var --array="${ARRAY:-0-$((n - 1))}" "$HERE/rice_eval.sbatch" ;;
  *) echo "unknown job: $1"; exit 1 ;;
esac
