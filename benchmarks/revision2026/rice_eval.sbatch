#!/bin/bash
# Rice accuracy, after rice_tools. Each tool's TIR library masks the genome, and that mask
# is scored against the curated rice library's mask (EDTA's std7.0.1 annotation):
#   maskeraide (RepeatMasker-identical output) -q -no_is -norna -nolow -div 40 -cutoff 225 -lib library.fa
#   EDTA lib-test.py --genome --test --reference     (sens, spec, accu, prec, FDR, F1 per TE category)
# Masking parameters are the EDTA benchmark's (Ou et al. 2019).
# Output: $BENCH_ROOT/rice/<tool>/eval/<tool>.out.repeatmasker.lib.report (+ confusion matrix)
set -euo pipefail
source "${BENCH_DIR:?submit with submit.sh}/${BENCH_CONFIG:-config.sh}"
source "$BENCH_DIR/common.sh"
TOOLS=(v2.5 v3 v4 hite mitehunter mitetracker mitefinder)
[ -n "${EVAL_TOOLS:-}" ] && read -ra TOOLS <<< "$EVAL_TOOLS"   # filtered v4 libraries (filter_variants.py)
TOOL=${TOOLS[$SLURM_ARRAY_TASK_ID]}
DIR="$BENCH_ROOT/rice/$TOOL"
[ -s "$DIR/library.fa" ] || { echo "$DIR/library.fa missing; run rice_tools first"; exit 1; }
[ -x "$MASKERAIDE_BIN/maskeraide" ] || { echo "maskeraide not in $MASKERAIDE_BIN; run setup_envs.sh osc"; exit 1; }
export MASKERAIDE_HOME

activate "$ENV_EVAL"
E="$DIR/eval"; rm -rf "$E"; mkdir -p "$E"; cd "$E"
cp "$RICE_GENOME" rice.fa       # per-task copy: maskeraide writes beside it, lib-test.py indexes it (rice.fa.fxi)
echo "MaskerAide $(cut -c1-7 "$MASKERAIDE_BIN/PACK_COMMIT"); EDTA lib-test.py $EDTA_COMMIT" > versions.txt
MASKERAIDE_REPORT=maskeraide_report.txt /usr/bin/time -v -o time_v.txt \
  "$MASKERAIDE_BIN/maskeraide" -pa "$THREADS" -q -no_is -norna -nolow -div 40 -cutoff 225 \
    -lib "$DIR/library.fa" rice.fa > maskeraide.log 2>&1
mv rice.fa.out "$TOOL.out"
python -I "$LIBTEST_DIR/lib-test.py" --genome rice.fa --test "$TOOL.out" --reference "$RICE_STD_OUT" \
  > libtest.log 2>&1
grep -E "^$TOOL\.out\.(tir|mite|any)\.lib\.report" "$TOOL.out.repeatmasker.lib.report"
