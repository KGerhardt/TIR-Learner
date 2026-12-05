#!/bin/bash
# HiTE's TIR filter on TIR-Learner v4's rice library (exploratory; see hite_tir_filter.py).
#   BENCH_CONFIG=config.osc.sh bash submit.sh hite_filter
# Work dir $BENCH_ROOT/rice/hf_work: cdhit.fa (HiTE's clustering of v4/library.fa), passed.fa (filter
# survivors), run.log, time_v.txt; then hite_tir_filter.py collect writes rice/hf_{cdhit,keep,cons}/library.fa.
# minimap2 is replaced by mm2plus (accelerated minimap2, from $ENV_PEERS) unless USE_MM2PLUS=0.
set -euo pipefail
source "${BENCH_DIR:?submit with submit.sh}/${BENCH_CONFIG:-config.sh}"
source "$BENCH_DIR/common.sh"
R="$BENCH_ROOT/rice"; W="$R/hf_work"
[ -s "$R/v4/library.fa" ] || { echo "no $R/v4/library.fa: run rice_tools for v4"; exit 1; }
rm -rf "$W"; mkdir -p "$W"; cd "$W"
cp "$RICE_GENOME" rice.fa; cp "$R/v4/library.fa" v4_library.fa
APPT=$(command -v apptainer || command -v singularity)
SIF="$TOOLS_DIR/HiTE_3.3.3.sif"
BIND=(-B "$W" -B "$BENCH_DIR"); PRE=""
if [ "${USE_MM2PLUS:-1}" = 1 ]; then
  activate "$ENV_PEERS"; MM2P=$(command -v mm2plus) || { echo "mm2plus not in $ENV_PEERS: run setup_envs.sh"; exit 1; }
  mkdir -p shim; printf '#!/bin/sh\nexec %s "$@"\n' "$MM2P" > shim/minimap2; chmod +x shim/minimap2
  BIND+=(-B "$CONDA_PREFIX"); PRE="export PATH=$W/shim:\$PATH; "; deactivate
fi
echo "host=$(hostname) cpu=$(lscpu | sed -n 's/^Model name:\s*//p') threads=$THREADS aligner=$([ -n "$PRE" ] && echo mm2plus || echo minimap2) start=$(date -Is)" > run_info.txt
C=("$APPT" run "${BIND[@]}" "$SIF" bash -c)       # an array, not a function: /usr/bin/time cannot run functions
"${C[@]}" "${PRE}minimap2 --version" >> run_info.txt 2>&1 || true
/usr/bin/time -v -o time_cdhit.txt "${C[@]}" "${PRE}cd-hit-est -aS 0.95 -aL 0.95 -c 0.8 -G 0 -g 1 -A 80 -d 0 -i $W/v4_library.fa -o $W/cdhit.fa -T $THREADS -M 0" > cdhit.log 2>&1
/usr/bin/time -v -o time_v.txt "${C[@]}" "${PRE}cd $W && python $BENCH_DIR/hite_tir_filter.py run $W/cdhit.fa $W/rice.fa $W $THREADS" > run.log 2>&1
echo "end=$(date -Is) representatives=$(grep -c '^>' cdhit.fa) passed=$(grep -c '^>' passed.fa)" >> run_info.txt
python3 -I "$BENCH_DIR/hite_tir_filter.py" collect "$R"
