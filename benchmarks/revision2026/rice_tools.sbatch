#!/bin/bash
# Rice (MSU7): run each TIR/MITE tool once on a whole node; record runtime and peak RAM.
# Array 0-6: v2.5, v3, v4, HiTE, MITE-Hunter, MITE-Tracker, miteFinder.
# TIR-Learner runs are de novo only (no homology search against the rice reference library), so the
# versions are compared on the de novo annotation that every genome gets: v2.5/v3 "-s others", v4 no -s.
# Output: $BENCH_ROOT/rice/<tool>/{library.fa, time_v.txt, run.log}
#   library.fa = the tool's TIR/MITE sequences, headers relabelled so the mask carries a TIR class for lib-test.py
set -euo pipefail
source "${BENCH_DIR:?submit with submit.sh}/${BENCH_CONFIG:-config.sh}"
source "$BENCH_DIR/common.sh"
TOOLS=(v2.5 v3 v4 hite mitehunter mitetracker mitefinder hite_all)   # 7 = exploratory, not in the table
TOOL=${TOOLS[$SLURM_ARRAY_TASK_ID]}
TL_LIB_FILE="${TL_LIB_FILE:-TIR-Learner_FinalAnn_filter.fa}"   # TIR-Learner output scored as the library

OUT="$BENCH_ROOT/rice/$TOOL"
# MH_STEPS (MITE-Hunter only): resume a run in place from a later step, e.g. MH_STEPS=678; the earlier
# parts' time_v.txt / run.log are kept as time_v_part<N>.txt / run_part<N>.log (runtime = sum of parts).
MH_STEPS="${MH_STEPS:-12345678}"
if [ "$TOOL" = mitehunter ] && [ "$MH_STEPS" != 12345678 ]; then
  cd "$OUT"; n=1; while [ -e "time_v_part$n.txt" ] || [ -e "run_part$n.log" ]; do n=$((n + 1)); done
  [ -s time_v.txt ] && mv time_v.txt "time_v_part$n.txt"; [ -s run.log ] && mv run.log "run_part$n.log"
else
  rm -rf "$OUT"; mkdir -p "$OUT"; cd "$OUT"; ln -s "$RICE_GENOME" rice.fa
fi
echo "host=$(hostname) cpu=$(lscpu | sed -n 's/^Model name:\s*//p') threads=$THREADS tool=$TOOL steps=$MH_STEPS start=$(date -Is)" >> run_info.txt
T=(/usr/bin/time -v -o time_v.txt)

case $TOOL in
  v2.5)
    activate "$ENV_V2"
    TL25=$(sed -n 's/^TIR-Learner2.5: //p' "$BENCH_ROOT/tl25_path.txt")
    # as EDTA 2.1.0 calls it (EDTA_raw.pl): bash, -l 5000 (max TIR spacer for GRF); -s others = de novo only
    "${T[@]}" bash "$TL25" -g rice.fa -s others -t "$THREADS" -l 5000 > run.log 2>&1
    RAW=$(find . -name "$TL_LIB_FILE" -print -quit); [ -n "$RAW" ] || RAW=$(find . -name 'TIR-Learner_FinalAnn.fa' -print -quit)
    FORMAT=tirlearner ;;
  v3)
    activate "$ENV_V3"; export GLIBC_TUNABLES=glibc.rtld.execstack=2
    "${T[@]}" python "$BENCH_ROOT/TIR-Learner-v3/TIR-Learner3/TIR-Learner.py" -f rice.fa -s others -t "$THREADS" -o "$OUT/result" > run.log 2>&1
    RAW=result/TIR-Learner-Result/$TL_LIB_FILE; FORMAT=tirlearner ;;
  v4)
    activate "$ENV_V4"
    "${T[@]}" python "$TL_REPO/TIR-Learner4/TIR-Learner.py" -f rice.fa -t "$THREADS" -o "$OUT/result" > run.log 2>&1
    RAW=result/TIR-Learner-Result/$TL_LIB_FILE; FORMAT=tirlearner ;;
  hite)
    APPT=$(command -v apptainer || command -v singularity)
    "${T[@]}" "$APPT" run -B "$OUT" -B "$(dirname "$(readlink -f rice.fa)")" "$TOOLS_DIR/HiTE_3.3.3.sif" \
        python /HiTE/main.py --genome "$(readlink -f rice.fa)" --thread "$THREADS" --out_dir "$OUT/hite_out" \
        --plant 1 --te_type tir > run.log 2>&1
    RAW=$(ls hite_out/confident_tir*.fa | sed -n 1p); FORMAT=keep_or_mite ;;
  hite_all)   # every TE type: the LTR / Helitron / non-LTR consensi are hite_exclusion.py's canvas (ARRAY=7)
    APPT=$(command -v apptainer || command -v singularity)
    "${T[@]}" "$APPT" run -B "$OUT" -B "$(dirname "$(readlink -f rice.fa)")" "$TOOLS_DIR/HiTE_3.3.3.sif" \
        python /HiTE/main.py --genome "$(readlink -f rice.fa)" --thread "$THREADS" --out_dir "$OUT/hite_out" \
        --plant 1 --te_type all > run.log 2>&1
    RAW=hite_out/confident_TE.cons.fa; FORMAT=keep_or_mite ;;
  mitehunter)
    activate "$ENV_PEERS"
    "${T[@]}" perl "$TOOLS_DIR/mitehunter/MITE_Hunter_manager.pl" -i rice.fa -g rice -c "$THREADS" -n 5 -S "$MH_STEPS" > run.log 2>&1
    cat rice_Step8_*.fa > mitehunter_all.fa; RAW=mitehunter_all.fa; FORMAT=mite ;;
  mitetracker)
    activate "$ENV_PEERS"
    # MITE-Tracker calls ./vsearch-2.7.1/bin/vsearch only at clustering, ~30 min in: check it up front
    [ -x "$TOOLS_DIR/MITE-Tracker/vsearch-2.7.1/bin/vsearch" ] \
      || { echo "no $TOOLS_DIR/MITE-Tracker/vsearch-2.7.1/bin/vsearch: run setup_envs.sh" | tee run.log; exit 1; }
    cp -r "$TOOLS_DIR/MITE-Tracker" mt && cd mt
    "${T[@]}" python3 -m MITETracker -g "$OUT/rice.fa" -w "$THREADS" -j rice > ../run.log 2>&1
    mv time_v.txt ..; cd ..; RAW=mt/results/rice/all.fasta; FORMAT=mite ;;
  mitefinder)
    activate "$ENV_PEERS"
    MF="$TOOLS_DIR/miteFinder"
    "${T[@]}" "$MF/bin/miteFinder" -input rice.fa -output mitefinder.fa \
        -pattern_scoring "$MF/profile/pattern_scoring.txt" -threshold 0.5 > run.log 2>&1
    RAW=mitefinder.fa; FORMAT=mite ;;
esac

[ -s "$RAW" ] || { echo "No output library found for $TOOL (expected $RAW)"; exit 1; }
python "$BENCH_DIR/label_library.py" "$RAW" library.fa --format "$FORMAT" --prefix "$TOOL"
echo "end=$(date -Is) raw=$RAW sequences=$(grep -c '^>' library.fa)" >> run_info.txt
