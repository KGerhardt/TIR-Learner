#!/bin/bash
# Record a run whose failure is itself the result (v3 running out of memory), so status.sh stops listing
# it for resubmission and the timing figure footnotes it. Run on a login node after the job has ended:
#   BENCH_CONFIG=config.osc.sh bash record_failure.sh 58149365_8 timing/myotis/v3
# Writes <run dir>/failed.txt: job, state, elapsed_s, mem_used, mem_limit, last_step (from run.log).
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/${BENCH_CONFIG:-config.sh}"
source "$HERE/common.sh"
require BENCH_ROOT
JOB="${1:?SLURM job id, e.g. 58149365_8}"; D="${2:?run directory, e.g. timing/myotis/v3}"
cd "$BENCH_ROOT"; [ -d "$D" ] || { echo "no $BENCH_ROOT/$D"; exit 1; }
IFS='|' read -r state elapsed < <(sacct -n -X -P -j "$JOB" -o State,ElapsedRaw | sed -n 1p)
[ -n "${state:-}" ] || { echo "sacct knows no job $JOB"; exit 1; }
case "$state" in RUNNING|PENDING) echo "$JOB is still $state"; exit 1 ;; esac
eff=$(seff "$JOB" 2> /dev/null || true)
used=$(sed -n 's/^Memory Utilized: //p' <<< "$eff")
limit=$(sed -n 's/^Memory Efficiency: .* of \([0-9.]* [KMGT]*B\).*/\1/p' <<< "$eff")
step=$(grep -E '^Module [0-9]+, Step [0-9]+' "$D/run.log" | tail -n 1 || true)
printf 'job=%s\nstate=%s\nelapsed_s=%s\nmem_used=%s\nmem_limit=%s\nlast_step=%s\n' \
  "$JOB" "$state" "$elapsed" "$used" "$limit" "$step" | tee "$D/failed.txt"
