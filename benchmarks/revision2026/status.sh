#!/bin/bash
# What has finished, what is queued or running, and what still needs submitting.
#   BENCH_CONFIG=config.osc.sh bash status.sh
# States: done | RUNNING / PENDING (in the queue) | NEEDS SUBMIT (no output, not queued) | STALE (redo)
#         | failed (recorded with record_failure.sh: reported as a result, not rerun).
# Ends with the submit commands for everything marked NEEDS SUBMIT or STALE.
set -uo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/${BENCH_CONFIG:-config.sh}"
source "$HERE/common.sh"
require BENCH_ROOT
R="$BENCH_ROOT"
CFG="BENCH_CONFIG=${BENCH_CONFIG:-config.sh}"

# queue: "<jobname> <task>" -> state, with pending ranges (0-15, 1-15:2, 3,5) expanded
declare -A Q
while read -r name tasks state; do
  for part in ${tasks//,/ }; do
    part="${part%%\%*}"; step=1
    [[ "$part" == *:* ]] && { step="${part#*:}"; part="${part%%:*}"; }
    if [[ "$part" == *-* ]]; then
      for ((i = ${part%-*}; i <= ${part#*-}; i += step)); do Q["$name $i"]="$state"; done
    elif [[ "$part" =~ ^[0-9]+$ ]]; then
      Q["$name $part"]="$state"
    fi
  done
done < <(squeue -h -u "$USER" -o "%j %K %T" 2> /dev/null | sed 's/\[//; s/\]//')
queued() { echo "${Q["$1 $2"]:-}"; }

declare -a TODO
need() { TODO+=("$1"); }

line() { printf '  %-22s %-13s %s\n' "$1" "$2" "${3:-}"; }

echo "== rice tools   ($R/rice/<tool>)"
TOOLS=(v2.5 v3 v4 hite mitehunter mitetracker mitefinder)
redo_tools=(); redo_eval=()
for i in "${!TOOLS[@]}"; do
  t=${TOOLS[$i]}; d="$R/rice/$t"; q=$(queued tl_rice "$i"); note=""
  if [ -n "$q" ]; then st="$q"
  elif [ -s "$d/library.fa" ]; then
    st=done; note="$(grep -c '^>' "$d/library.fa") seqs"
    case $t in v2.5|v3|v4)        # the comparison is de novo only: a homology module in the output means an old run
      g=$(find "$d" -name 'TIR-Learner_FinalAnn*.gff3' -print 2> /dev/null | sed -n 1p)
      if [ -n "$g" ] && cut -f2 "$g" | grep -E '^Module[12]$' > /dev/null; then
        st=STALE; note="species-mode run (has Module1/2); rerun de novo"; redo_tools+=("$i")
      fi ;;
    esac
  else st="NEEDS SUBMIT"; note=$(tail -n 1 "$d/run.log" 2> /dev/null | cut -c1-60); redo_tools+=("$i")
  fi
  line "$t" "$st" "$note"
done

echo "== rice scoring ($R/rice/<tool>/eval)"
for i in "${!TOOLS[@]}"; do
  t=${TOOLS[$i]}; d="$R/rice/$t"; rep="$d/eval/$t.out.repeatmasker.lib.report"; q=$(queued tl_rice_eval "$i"); note=""
  if [ -n "$q" ]; then st="$q"
  elif [ -s "$rep" ] && [ ! "$d/library.fa" -nt "$rep" ]; then
    st=done; note=$(awk -v t="$t.out.tir.lib.report" '$1 == t {printf "TIR sens %.3f prec %.3f F1 %.3f", $2, $5, $7}' "$rep")
  elif [ -s "$rep" ]; then st=STALE; note="library.fa is newer than the score"; redo_eval+=("$i")
  elif [ -n "$(queued tl_rice "$i")" ] || [[ " ${redo_tools[*]} " == *" $i "* ]]; then
    st="waiting"; note="score after the tool run finishes"
  elif [ -s "$d/library.fa" ]; then st="NEEDS SUBMIT"; note="library ready"; redo_eval+=("$i")
  else st="waiting"; note="no library yet"
  fi
  line "$t" "$st" "$note"
done

# timing_section <title> <genome list> <subdir> <job name> <submit target> <array of redo indices (name)>
timing_section() {
  local -n redo=$6
  echo "== $1 ($R/$3/<genome>/<version>)"
  if [ -s "$2" ]; then
    mapfile -t G < <(grep -v '^\s*\(#\|$\)' "$2" | cut -f1)
    for gi in "${!G[@]}"; do for vi in 0 1; do
      v=$([ $vi = 0 ] && echo v3 || echo v4); idx=$((2 * gi + vi)); d="$R/$3/${G[$gi]}/$v"; q=$(queued "$4" "$idx"); note=""
      if [ -n "$q" ]; then st="$q"
      elif [ -s "$d/stage_timings.tsv" ]; then
        st=done; note=$(awk -F'\t' '$2 == "TOTAL" {printf "%.1f min", $5 / 60}' "$d/stage_timings.tsv")
      elif [ -s "$d/failed.txt" ]; then      # record_failure.sh: the failure is the result
        st=failed; note=$(awk -F= '$1 == "state" {s = $2} $1 == "elapsed_s" {t = $2} $1 == "mem_used" {m = $2}
                                  END {printf "%s after %.1f h, %s (recorded)", s, t / 3600, m}' "$d/failed.txt")
      else st="NEEDS SUBMIT"; note=$(tail -n 1 "$d/run.log" 2> /dev/null | cut -c1-60); redo+=("$idx")
      fi
      line "${G[$gi]} $v" "$st" "$note"
    done; done
  else echo "  no $2 (run $5)"; fi
}
redo_timing=(); redo_shrimp=()
timing_section "timing      " "$GENOMES_TSV" timing tl_timing get_vgp.sh redo_timing
timing_section "shrimp timing" "$SHRIMP_TSV" timing_shrimp tl_shrimp get_shrimp.sh redo_shrimp

echo "== R1.4 counts  ($R/r1p4/<genome>_<code>)"
redo_r1p4=(); k=0
for g in fugu rice; do for c in prefix motif head; do
  d="$R/r1p4/${g}_$c"; q=$(queued tl_r1p4 "$k"); note=""
  if [ -n "$q" ]; then st="$q"
  elif [ -s "$d/superfamily_counts.tsv" ]; then st=done; note=$(awk -F'\t' '$2 == "DTA" {print "hAT " $3}' "$d/superfamily_counts.tsv")
  else st="NEEDS SUBMIT"; redo_r1p4+=("$k")
  fi
  line "${g}_$c" "$st" "$note"; k=$((k + 1))
done; done

join() { local IFS=,; echo "$*"; }
echo
if [ ${#redo_tools[@]} -eq 0 ] && [ ${#redo_eval[@]} -eq 0 ] && [ ${#redo_timing[@]} -eq 0 ] && [ ${#redo_shrimp[@]} -eq 0 ] && [ ${#redo_r1p4[@]} -eq 0 ]; then
  echo "Nothing to submit."
else
  echo "To submit:"
  [ ${#redo_tools[@]} -gt 0 ]  && echo "  ARRAY=$(join "${redo_tools[@]}") $CFG bash submit.sh rice_tools"
  [ ${#redo_eval[@]} -gt 0 ]   && echo "  ARRAY=$(join "${redo_eval[@]}") $CFG bash submit.sh rice_eval"
  [ ${#redo_timing[@]} -gt 0 ] && echo "  ARRAY=$(join "${redo_timing[@]}") $CFG bash submit.sh timing"
  [ ${#redo_shrimp[@]} -gt 0 ] && echo "  ARRAY=$(join "${redo_shrimp[@]}") $CFG bash submit.sh shrimp_timing"
  [ ${#redo_r1p4[@]} -gt 0 ]   && echo "  ARRAY=$(join "${redo_r1p4[@]}") $CFG bash submit.sh r1p4"
fi
