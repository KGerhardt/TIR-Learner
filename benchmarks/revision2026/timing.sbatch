#!/bin/bash
# Stage-wise timing, v3 vs v4. Array task i: genome = i / 2, version = (i % 2 == 0 ? v3 : v4).
# Each task gets a whole node (--exclusive) and runs with $THREADS threads.
# Output: $BENCH_ROOT/$TIMING_SUBDIR/<genome>/<version>/  (stage_timings.tsv, time_v.txt, run.log)
# TIMING_SUBDIR is timing (VGP genomes) or timing_shrimp (submit.sh shrimp_timing).
set -euo pipefail
source "${BENCH_DIR:?submit with submit.sh}/${BENCH_CONFIG:-config.sh}"
source "$BENCH_DIR/common.sh"

# TIMING_GENOMES (set by submit.sh shrimp_timing) wins over the config's GENOMES_TSV, which sourcing the config resets
mapfile -t LINES < <(grep -v '^\s*\(#\|$\)' "${TIMING_GENOMES:-$GENOMES_TSV}")
idx=$SLURM_ARRAY_TASK_ID
IFS=$'\t' read -r NAME GENOME SPECIES <<< "${LINES[$((idx / 2))]}"
VERSION=$([ $((idx % 2)) -eq 0 ] && echo v3 || echo v4)

OUT="$BENCH_ROOT/${TIMING_SUBDIR:-timing}/$NAME/$VERSION"
rm -rf "$OUT"; mkdir -p "$OUT"; cd "$OUT"
# Own link to the genome: v4 writes its pyfastx index beside the genome (<genome>.fxi); with a private link each
# v4 run builds its own index (counted in its time, as for a user's first run) and runs never share or race on one.
ln -s "$(readlink -f "$GENOME")" "$(basename "$GENOME")"; GENOME="$OUT/$(basename "$GENOME")"
{ echo "host=$(hostname) cpu=$(lscpu | sed -n 's/^Model name:\s*//p') threads=$THREADS";
  echo "genome=$GENOME species=$SPECIES version=$VERSION start=$(date -Is)"; } > run_info.txt

if [ "$VERSION" = v3 ]; then
  activate "$ENV_V3"
  export GLIBC_TUNABLES=glibc.rtld.execstack=2   # harmless on older glibc; needed on glibc >= 2.41
  S_ARG=$([ "$SPECIES" = none ] && echo others || echo "$SPECIES")
  /usr/bin/time -v -o time_v.txt python "$BENCH_ROOT/TIR-Learner-v3/TIR-Learner3/TIR-Learner.py" \
      -f "$GENOME" -s "$S_ARG" -t "$THREADS" -o "$OUT/result" > run.log 2>&1
  cp result/stage_timings.tsv .
else
  activate "$ENV_V4"
  S_ARGS=(); [ "$SPECIES" != none ] && S_ARGS=(-s "$SPECIES")
  /usr/bin/time -v -o time_v.txt python "$TL_REPO/TIR-Learner4/TIR-Learner.py" \
      -f "$GENOME" "${S_ARGS[@]}" -t "$THREADS" -o "$OUT/result" --stage_timings > run.log 2>&1
  cp result/TIR-Learner-Result/stage_timings.tsv .
fi
echo "end=$(date -Is) commit=$(git -C "$([ $VERSION = v3 ] && echo "$BENCH_ROOT/TIR-Learner-v3" || echo "$TL_REPO")" rev-parse --short HEAD)" >> run_info.txt
