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
export CONDA_ROOT="FILL_ME"             # miniforge/mambaforge install, e.g. $HOME/miniforge3
export TL_REPO="$BENCH_ROOT/TIR-Learner"        # KGerhardt/TIR-Learner checkout (setup_envs.sh clones it)
export TOOLS_DIR="$BENCH_ROOT/tools"            # peer tools built from source (OSC)

# --- Inputs --------------------------------------------------------------
export GENOMES_TSV="$BENCH_ROOT/genomes.tsv"    # Anvil timing: name<TAB>/path/genome.fa<TAB>species(rice|maize|none)
export RICE_GENOME="FILL_ME"            # OSC: RICE_GENOME_MSU7.fa
export RICE_STD_OUT="FILL_ME"           # OSC: Rice_MSU7.fasta.std7.0.0.out.txt (RepeatMasker .out of the curated library)
export FUGU_GENOME="FILL_ME"            # R1.4 counts (Anvil)

# --- Versions under test -------------------------------------------------
export V4_BRANCH="fix/tsd-motif-family"
export V3_BRANCH="v3-stage-timers"
export V4_PREFIX_COMMIT="04390b2"       # v4 before the revision fixes (R1.4 "before")
export V4_MOTIF_COMMIT="190c60f"        # v4 with only the TSD motif fix (R1.4 "after")
export WFA2PY_WHEEL_URL="https://github.com/KGerhardt/wfa2-py/releases/download/v0.1.0/wfa2_py-0.1.0-cp39-abi3-manylinux2014_x86_64.manylinux_2_17_x86_64.whl"

# Conda env names
export ENV_V4="tl-v4"
export ENV_V3="tl-v3"
export ENV_V2="tl-v2.5"                 # EDTA 2.1.0 (bundles TIR-Learner2.5, RepeatMasker)
export ENV_PEERS="tl-peers"             # MITE-Tracker, MITE-Hunter, miteFinder dependencies

activate() { source "$CONDA_ROOT/etc/profile.d/conda.sh"; conda activate "$1"; }
