# Sourced by every script right after the cluster config (config.osc.sh / config.anvil.sh).
# Holds the defaults and helpers, so configs copied from an older config.sh keep working
# after a `git pull`. A value set in the config always wins over the default here.

# --- Defaults --------------------------------------------------------------
# def VAR VALUE: VALUE unless the config set VAR to something other than empty or FILL_ME
# (older config copies have FILL_ME in settings that now have defaults, e.g. FUGU_GENOME).
def() { local v="$1"; if [ -z "${!v:-}" ] || [ "${!v}" = "FILL_ME" ]; then printf -v "$v" "%s" "$2"; fi; export "$v"; }
def THREADS 48
def WALLTIME "48:00:00"
def TIMING_WALLTIME "96:00:00"
def BENCH_LOCAL 0
def EXCLUSIVE 1                                        # 1: --exclusive (whole node); 0: shared partition
def MEM ""                                            # --mem per task; empty = partition default
def TL_REPO "$BENCH_ROOT/TIR-Learner"                 # code under test (setup_envs.sh clones it)
def TOOLS_DIR "$BENCH_ROOT/tools"                     # peer tools + MaskerAide (OSC)
def GENOMES_TSV "$BENCH_ROOT/genomes.tsv"             # VGP timing genomes (get_vgp.sh writes it)
def SHRIMP_TSV "$BENCH_ROOT/data/shrimp/genomes.tsv"   # Fig 2A shrimp sets (get_shrimp.sh writes it)
def RICE_GENOME "$BENCH_ROOT/data/rice/RICE_GENOME_MSU7.fa"                 # get_rice.sh
def RICE_STD_OUT "$BENCH_ROOT/data/rice/Rice_MSU7.fasta.std7.0.1.out.gz"    # curated-library mask (EDTA)
def FUGU_GENOME "$BENCH_ROOT/data/vgp/fugu.fa"        # VGP fTakRub1.2, GCF_901000725.2 (get_vgp.sh)
def V4_BRANCH "fix/tsd-motif-family"
def V3_BRANCH "v3-stage-timers"
def V4_PREFIX_COMMIT "04390b2"                        # v4 before the revision fixes (R1.4 "before")
def V4_MOTIF_COMMIT "190c60f"                         # v4 with only the TSD motif fix (R1.4 "after")
def WFA2PY_WHEEL_URL "https://github.com/KGerhardt/wfa2-py/releases/download/v0.1.0/wfa2_py-0.1.0-cp39-abi3-manylinux2014_x86_64.manylinux_2_17_x86_64.whl"
def MASKERAIDE_BIN "$TOOLS_DIR/maskeraide/bin"        # maskeraide, trf-server
def MASKERAIDE_HOME "$BENCH_ROOT/maskeraide_home"
def EDTA_COMMIT "1863b32"                             # oushujun/EDTA: lib-test.py and the rice standard
def LIBTEST_DIR "$TOOLS_DIR/edta-libtest"
def ENV_V4 tl-v4; def ENV_V3 tl-v3; def ENV_V2 tl-v2.5; def ENV_EVAL tl-eval; def ENV_PEERS tl-peers
# Required settings with no default stay FILL_ME until set; require() checks them.
: "${CONDA_MODULE:=}" "${CONDA_ROOT:=FILL_ME}" "${MASKERAIDE_PACK:=FILL_ME}"
export CONDA_MODULE MASKERAIDE_PACK

# --- Conda -----------------------------------------------------------------
if [ "$CONDA_ROOT" = "FILL_ME" ] || [ ! -f "$CONDA_ROOT/etc/profile.d/conda.sh" ]; then
  if [ -n "$CONDA_MODULE" ] && ! command -v conda > /dev/null; then
    set +u; module load "$CONDA_MODULE" > /dev/null 2>&1; set -u
  fi
  if command -v conda > /dev/null; then CONDA_ROOT="$(conda info --base)"; fi
fi
export CONDA_ROOT

# BENCH_LOCAL=1: envs become prefix envs under $BENCH_ROOT/envs (idempotent), caches move too.
if [ "$BENCH_LOCAL" = "1" ]; then
  for v in ENV_V4 ENV_V3 ENV_V2 ENV_PEERS ENV_EVAL; do
    [[ "${!v}" == /* ]] || export "$v=$BENCH_ROOT/envs/${!v}"
  done
  export CONDA_PKGS_DIRS="$BENCH_ROOT/cache/conda_pkgs" PIP_CACHE_DIR="$BENCH_ROOT/cache/pip" \
         CARGO_HOME="$BENCH_ROOT/cache/cargo" APPTAINER_CACHEDIR="$BENCH_ROOT/cache/apptainer" \
         XDG_CACHE_HOME="$BENCH_ROOT/cache/xdg"
fi

# --- Helpers ---------------------------------------------------------------
# Refuse to run while a setting is still FILL_ME (else paths like ./FILL_ME/data get created).
require() {
  for v in "$@"; do
    [ "${!v:-FILL_ME}" != "FILL_ME" ] || { echo "Set $v in ${BENCH_CONFIG:-config.sh} (copy config.sh to config.osc.sh / config.anvil.sh and edit it)."; exit 1; }
  done
}

# An env is a name (conda's envs dir) or a path (prefix env); these handle both.
# (grep without -q reads all input: with pipefail, grep -q exiting early SIGPIPEs conda -> false "missing")
have_env() { if [[ "$1" == /* ]]; then [ -d "$1/conda-meta" ]; else conda env list | grep "^$1 " > /dev/null; fi; }
env_flag() { if [[ "$1" == /* ]]; then echo "-p $1"; else echo "-n $1"; fi; }

# conda (de)activation runs each env's activate.d/deactivate.d scripts; some (EDTA's env:
# Open MPI, Java, ...) use unset variables or return nonzero, which under `set -eu` ends the
# calling script silently. Relax -e/-u around the call, restore them, and check the result.
_conda_relaxed() {
  local e=0 u=0 rc=0
  [[ $- == *e* ]] && e=1; [[ $- == *u* ]] && u=1
  set +eu
  conda "$@" || rc=$?
  ((e)) && set -e; ((u)) && set -u
  return $rc
}
activate() {
  source "$CONDA_ROOT/etc/profile.d/conda.sh"
  _conda_relaxed activate "$1"
  [ "${CONDA_PREFIX:-}" = "$1" ] || [ "$(basename "${CONDA_PREFIX:-}")" = "$1" ] \
    || { [ "$1" = base ] && [ "${CONDA_PREFIX:-}" = "$CONDA_ROOT" ]; } \
    || { echo "could not activate conda env $1"; exit 1; }
}
deactivate() { _conda_relaxed deactivate; }
