#!/bin/bash
# Rice accuracy, after rice_tools: annotate the genome with each tool's library and score it
# against the curated standard library's annotation (EDTA benchmark, Ou et al. 2019):
#   RepeatMasker -q -no_is -norna -nolow -div 40 -cutoff 225 -lib library.fa
#   lib-test.pl -cat TIR   (sensitivity, specificity, accuracy, precision, FDR, F1)
# RepeatMasker and lib-test.pl (with its EDTA helper scripts) come from the EDTA 2.1.0 env.
# Output: $BENCH_ROOT/rice/<tool>/eval/*.TIR.lib.report
set -euo pipefail
source "${BENCH_DIR:?submit with submit.sh}/${BENCH_CONFIG:-config.sh}"
TOOLS=(v2.5 v3 v4 hite mitehunter mitetracker mitefinder)
TOOL=${TOOLS[$SLURM_ARRAY_TASK_ID]}
DIR="$BENCH_ROOT/rice/$TOOL"
[ -s "$DIR/library.fa" ] || { echo "$DIR/library.fa missing; run rice_tools first"; exit 1; }

activate "$ENV_V2"
LIBTEST=$(find "$CONDA_PREFIX" -name lib-test.pl -path '*util*' -print -quit)
[ -n "$LIBTEST" ] || { echo "lib-test.pl not found in the EDTA env"; exit 1; }

E="$DIR/eval"; rm -rf "$E"; mkdir -p "$E"; cd "$E"
cp "$RICE_GENOME" rice.fa                       # RepeatMasker writes next to its input
ln -s "$RICE_STD_OUT" std.out
RepeatMasker -pa $((THREADS / 4)) -q -no_is -norna -nolow -div 40 -cutoff 225 \
    -lib "$DIR/library.fa" rice.fa > rm.log 2>&1
mv rice.fa.out "$TOOL.out"
perl "$LIBTEST" -genome rice.fa -std std.out -tst "$TOOL.out" -cat TIR > libtest.log 2>&1
ls *.lib.report
