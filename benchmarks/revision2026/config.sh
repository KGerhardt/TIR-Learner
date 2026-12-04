# Cluster settings for the revision benchmarks. Source this file; every job does.
# Fill in the FILL_ME values once per cluster (Anvil and OSC need different copies,
# e.g. config.anvil.sh / config.osc.sh, selected with BENCH_CONFIG=...).

# --- SLURM ---------------------------------------------------------------
export SLURM_ACCOUNT="FILL_ME"          # Anvil: e.g. bioXXXXXX ; OSC: e.g. PASXXXX
export SLURM_PARTITION="FILL_ME"        # Anvil: wholenode ; OSC: cpu (or the cluster's default)
export THREADS=48                       # thread count used in the manuscript's v3/v4 runs
export WALLTIME="48:00:00"

# --- Locations -----------------------------------------------------------
export BENCH_ROOT="FILL_ME"             # scratch directory for all outputs, e.g. $SCRATCH/tl_revision
export CONDA_MODULE=""                  # OSC: "miniconda3/25.11.1-py312"; leave empty to use CONDA_ROOT
export CONDA_ROOT="FILL_ME"             # own install, e.g. $HOME/miniforge3 (ignored when CONDA_MODULE is set)
if [ -n "$CONDA_MODULE" ]; then         # site conda: load the module and take its base directory
  set +u; module load "$CONDA_MODULE" > /dev/null 2>&1; set -u
  CONDA_ROOT="$(conda info --base 2>/dev/null)" || { echo "module $CONDA_MODULE gave no conda"; exit 1; }
  export CONDA_ROOT
fi
export TL_REPO="$BENCH_ROOT/TIR-Learner"        # KGerhardt/TIR-Learner checkout (setup_envs.sh clones it)
export TOOLS_DIR="$BENCH_ROOT/tools"            # peer tools built from source (OSC)

# --- Inputs --------------------------------------------------------------
export GENOMES_TSV="$BENCH_ROOT/genomes.tsv"    # Anvil timing: name<TAB>/path/genome.fa<TAB>species(rice|maize|none)
export RICE_GENOME="$BENCH_ROOT/data/rice/RICE_GENOME_MSU7.fa"                 # get_rice.sh downloads both
export RICE_STD_OUT="$BENCH_ROOT/data/rice/Rice_MSU7.fasta.std7.0.1.out.gz"     # curated-library mask (EDTA)
export FUGU_GENOME="FILL_ME"            # R1.4 counts (Anvil)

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

# Refuse to run while a setting is still FILL_ME (else paths like ./FILL_ME/data get created).
require() {
  for v in "$@"; do
    [ "${!v:-FILL_ME}" != "FILL_ME" ] || { echo "Set $v in ${BENCH_CONFIG:-config.sh} (copy config.sh to config.osc.sh / config.anvil.sh and edit it)."; exit 1; }
  done
}

activate() { source "$CONDA_ROOT/etc/profile.d/conda.sh"; conda activate "$1"; }
