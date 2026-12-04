#!/bin/bash
# Reviewer 1, point 4: superfamily counts before/after the TSD motif fix.
# Array 0-5: genome (fugu, rice) x code version:
#   prefix = v4 before any revision fix (V4_PREFIX_COMMIT)
#   motif  = only the TSD motif fix (V4_MOTIF_COMMIT)
#   head   = the revision branch (all fixes)
# Old commits import pywfa; the import is switched to wfa2py, which gives identical
# alignments (149,811 test alignments compared), so only the intended fixes differ.
# Output: $BENCH_ROOT/r1p4/<genome>_<version>/superfamily_counts.tsv
set -euo pipefail
source "${BENCH_DIR:?submit with submit.sh}/${BENCH_CONFIG:-config.sh}"
source "$BENCH_DIR/common.sh"
HERE="$BENCH_DIR"

GENOMES=(fugu rice); PATHS=("$FUGU_GENOME" "$RICE_GENOME"); SPECIES=(none none)   # de novo only, as in the rice tool comparison
VERSIONS=(prefix motif head)
g=$((SLURM_ARRAY_TASK_ID / 3)); v=$((SLURM_ARRAY_TASK_ID % 3))
NAME="${GENOMES[$g]}_${VERSIONS[$v]}"

CODE="$BENCH_ROOT/r1p4/code_${VERSIONS[$v]}"     # created by setup_envs.sh
[ -d "$CODE" ] || { echo "$CODE missing; run setup_envs.sh first"; exit 1; }

OUT="$BENCH_ROOT/r1p4/$NAME"; rm -rf "$OUT"; mkdir -p "$OUT"; cd "$OUT"
# Own link to the genome: v4 writes its pyfastx index beside the genome (<genome>.fxi), and tasks sharing one
# file race on it (a half-written index is then reused and reads as an empty genome).
GENOME_LINK="$OUT/$(basename "${PATHS[$g]}")"; ln -s "$(readlink -f "${PATHS[$g]}")" "$GENOME_LINK"
activate "$ENV_V4"
S_ARGS=(); [ "${SPECIES[$g]}" != none ] && S_ARGS=(-s "${SPECIES[$g]}")
/usr/bin/time -v -o time_v.txt python "$CODE/TIR-Learner4/TIR-Learner.py" \
    -f "$GENOME_LINK" "${S_ARGS[@]}" -t "$THREADS" -o "$OUT/result" > run.log 2>&1
python "$HERE/tally_superfamilies.py" result/TIR-Learner-Result/TIR-Learner_FinalAnn.gff3 \
    --label "$NAME" > superfamily_counts.tsv
echo "commit=$(git -C "$CODE" rev-parse --short HEAD)" > run_info.txt
