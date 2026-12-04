# Cluster settings for the revision benchmarks. Source this file; every job does.
# Fill in the FILL_ME values once per cluster (Anvil and OSC need different copies,
# e.g. config.anvil.sh / config.osc.sh, selected with BENCH_CONFIG=...).

# --- SLURM ---------------------------------------------------------------
export SLURM_ACCOUNT="FILL_ME"          # Anvil: e.g. bioXXXXXX ; OSC: e.g. PASXXXX
export SLURM_PARTITION="FILL_ME"        # Anvil: wholenode ; OSC: cpu (or the cluster's default)
export THREADS=48                       # thread count used in the manuscript's v3/v4 runs
export WALLTIME="48:00:00"
export TIMING_WALLTIME="96:00:00"       # timing jobs (v3 on 4-5 Gb genomes); Anvil wholenode allows 96 h

# --- Locations -----------------------------------------------------------
export BENCH_ROOT="FILL_ME"             # scratch directory for all outputs, e.g. $SCRATCH/tl_revision
export CONDA_MODULE=""                  # OSC: "miniconda3/25.11.1-py312"; leave empty to use CONDA_ROOT
export CONDA_ROOT="FILL_ME"             # own install, e.g. $HOME/miniforge3; FILL_ME = the conda already on PATH
if [ -z "$CONDA_MODULE" ] && [ "$CONDA_ROOT" = "FILL_ME" ] && command -v conda > /dev/null; then
  CONDA_ROOT="$(conda info --base)"; export CONDA_ROOT    # e.g. Anvil, where conda is loaded by default
elif [ -n "$CONDA_MODULE" ]; then         # site conda: load the module and take its base directory
  set +u; module load "$CONDA_MODULE" > /dev/null 2>&1; set -u
  CONDA_ROOT="$(conda info --base 2>/dev/null)" || { echo "module $CONDA_MODULE gave no conda"; exit 1; }
  export CONDA_ROOT
fi
export TL_REPO="$BENCH_ROOT/TIR-Learner"        # KGerhardt/TIR-Learner checkout (setup_envs.sh clones it)
export TOOLS_DIR="$BENCH_ROOT/tools"            # peer tools built from source (OSC)

# --- Inputs --------------------------------------------------------------
export GENOMES_TSV="$BENCH_ROOT/genomes.tsv"    # Anvil timing: name<TAB>/path/genome.fa<TAB>species(rice|maize|none); get_vgp.sh writes it
export RICE_GENOME="$BENCH_ROOT/data/rice/RICE_GENOME_MSU7.fa"                 # get_rice.sh downloads both
export RICE_STD_OUT="$BENCH_ROOT/data/rice/Rice_MSU7.fasta.std7.0.1.out.gz"     # curated-library mask (EDTA)
export FUGU_GENOME="$BENCH_ROOT/data/vgp/fugu.fa"     # R1.4 counts (Anvil): VGP fTakRub1.2, GCF_901000725.2 (get_vgp.sh)

# --- Versions under test -------------------------------------------------
export V4_BRANCH="fix/tsd-motif-family"
export V3_BRANCH="v3-stage-timers"
export V4_PREFIX_COMMIT="04390b2"       # v4 before the revision fixes (R1.4 "before")
export V4_MOTIF_COMMIT="190c60f"        # v4 with only the TSD motif fix (R1.4 "after")
export WFA2PY_WHEEL_URL="https://github.com/KGerhardt/wfa2-py/releases/download/v0.1.0/wfa2_py-0.1.0-cp39-abi3-manylinux2014_x86_64.manylinux_2_17_x86_64.whl"

# --- Accuracy scoring (OSC) ----------------------------------------------
export MASKERAIDE_PACK="FILL_ME"        # maskeraide-<sha>.tar.gz from MaskerAide's tools/make_pack.sh (scp it over)
export MASKERAIDE_BIN="$TOOLS_DIR/maskeraide/bin"     # maskeraide, trf-server (built by setup_envs.sh)
export MASKERAIDE_HOME="$BENCH_ROOT/maskeraide_home"  # shared data dir, filled once by setup_envs.sh
export EDTA_COMMIT="1863b32"            # oushujun/EDTA revision for lib-test.py (and the rice standard)
export LIBTEST_DIR="$TOOLS_DIR/edta-libtest"          # lib-test.py + bin/TE_Sequence_Ontology.txt

# Conda env names
export ENV_V4="tl-v4"
export ENV_V3="tl-v3"
export ENV_V2="tl-v2.5"                 # EDTA 2.1.0 (bundles TIR-Learner2.5)
export ENV_EVAL="tl-eval"               # MaskerAide build (rust, hdf5) + lib-test.py (pyfastx, bitarray)
export ENV_PEERS="tl-peers"             # MITE-Tracker, MITE-Hunter, miteFinder dependencies

# Self-contained mode: BENCH_LOCAL=1 puts the conda envs (as prefix envs) and every
# download cache (conda packages, pip, cargo, apptainer) under $BENCH_ROOT, nothing in $HOME.
export BENCH_LOCAL="0"
if [ "$BENCH_LOCAL" = "1" ]; then
  for v in ENV_V4 ENV_V3 ENV_V2 ENV_PEERS ENV_EVAL; do export "$v=$BENCH_ROOT/envs/${!v}"; done
  export CONDA_PKGS_DIRS="$BENCH_ROOT/cache/conda_pkgs" PIP_CACHE_DIR="$BENCH_ROOT/cache/pip" \
         CARGO_HOME="$BENCH_ROOT/cache/cargo" APPTAINER_CACHEDIR="$BENCH_ROOT/cache/apptainer" \
         XDG_CACHE_HOME="$BENCH_ROOT/cache/xdg"
fi
# An env is a name (conda's envs dir) or a path (prefix env); these handle both.
have_env() { if [[ "$1" == /* ]]; then [ -d "$1/conda-meta" ]; else conda env list | grep -q "^$1 "; fi; }
env_flag() { if [[ "$1" == /* ]]; then echo "-p $1"; else echo "-n $1"; fi; }

# Refuse to run while a setting is still FILL_ME (else paths like ./FILL_ME/data get created).
require() {
  for v in "$@"; do
    [ "${!v:-FILL_ME}" != "FILL_ME" ] || { echo "Set $v in ${BENCH_CONFIG:-config.sh} (copy config.sh to config.osc.sh / config.anvil.sh and edit it)."; exit 1; }
  done
}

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
    || { echo "could not activate conda env $1"; exit 1; }
}
deactivate() { _conda_relaxed deactivate; }
