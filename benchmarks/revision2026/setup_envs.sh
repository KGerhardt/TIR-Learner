#!/bin/bash
# One-time setup on a cluster. Run on a login node (or in a short job):
#   BENCH_CONFIG=config.anvil.sh bash setup_envs.sh anvil
#   BENCH_CONFIG=config.osc.sh   bash setup_envs.sh osc
# anvil: TIR-Learner checkout + v4 and v3 envs
# osc:   the same, plus v2.5 (EDTA 2.1.0) and the peer tools
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/${BENCH_CONFIG:-config.sh}"
CLUSTER="${1:?usage: setup_envs.sh anvil|osc}"
mkdir -p "$BENCH_ROOT" "$TOOLS_DIR"
source "$CONDA_ROOT/etc/profile.d/conda.sh"
MAMBA="$CONDA_ROOT/bin/mamba"

# --- TIR-Learner checkout with both branches ------------------------------
if [ ! -d "$TL_REPO/.git" ]; then
  git clone https://github.com/KGerhardt/TIR-Learner.git "$TL_REPO"
fi
git -C "$TL_REPO" fetch origin
git -C "$TL_REPO" checkout -q "$V4_BRANCH" && git -C "$TL_REPO" pull -q --ff-only
[ -d "$BENCH_ROOT/TIR-Learner-v3" ] || git -C "$TL_REPO" worktree add "$BENCH_ROOT/TIR-Learner-v3" "origin/$V3_BRANCH"

# --- v4 env: environment.yml minus wfa2-py (bioconda recipe may not be merged yet) ---
if ! conda env list | grep -q "^$ENV_V4 "; then
  grep -v "wfa2-py" "$TL_REPO/environment.yml" > "$BENCH_ROOT/v4_env.yml"
  "$MAMBA" env create -y -n "$ENV_V4" -f "$BENCH_ROOT/v4_env.yml"
fi
conda activate "$ENV_V4"
if ! python -c "import wfa2py" 2>/dev/null; then
  # Prebuilt manylinux wheel from the GitHub release; fall back to building from source.
  pip install --no-deps "$WFA2PY_WHEEL_URL" || {
    "$MAMBA" install -y -n "$ENV_V4" -c conda-forge rust maturin c-compiler
    pip install --no-deps "git+https://github.com/KGerhardt/wfa2-py.git@v0.1.0"
  }
fi
python -c "import wfa2py; print('v4 env OK, wfa2py', wfa2py.__version__)"
command -v tirvish_rs grf_rs blastn > /dev/null && echo "v4 tools OK"
conda deactivate

# --- v3 env (pinned file from the v3 branch) ------------------------------
if ! conda env list | grep -q "^$ENV_V3 "; then
  "$MAMBA" env create -y -n "$ENV_V3" -f "$BENCH_ROOT/TIR-Learner-v3/environment.yml"
fi
conda activate "$ENV_V3"; python -c "import torch, pandas; print('v3 env OK')"; command -v grf-main gt > /dev/null && echo "v3 tools OK"; conda deactivate

# --- R1.4 code checkouts (created once here, so parallel array tasks never race) ---
mkdir -p "$BENCH_ROOT/r1p4"
for pair in "prefix:$V4_PREFIX_COMMIT" "motif:$V4_MOTIF_COMMIT" "head:origin/$V4_BRANCH"; do
  name=${pair%%:*}; ref=${pair#*:}; code="$BENCH_ROOT/r1p4/code_$name"
  [ -d "$code" ] || git -C "$TL_REPO" worktree add --detach "$code" "$ref"
  # Older commits import pywfa; wfa2py gives identical alignments, so switch the import.
  sed -i 's/^from pywfa import WavefrontAligner$/from wfa2py import WavefrontAligner/' "$code/TIR-Learner4/app/new_tir_tsd.py"
  echo "r1p4 $name: $(git -C "$code" rev-parse --short HEAD)"
done

[ "$CLUSTER" = "osc" ] || { echo "Anvil setup done."; exit 0; }

# --- v2.5: EDTA 2.1.0 bundles TIR-Learner2.5 and RepeatMasker -------------
if ! conda env list | grep -q "^$ENV_V2 "; then
  "$MAMBA" create -y -n "$ENV_V2" -c conda-forge -c bioconda edta=2.1.0
fi
conda activate "$ENV_V2"
TL25=$(find "$CONDA_PREFIX" -name TIR-Learner2.5.sh -print -quit)
[ -n "$TL25" ] && echo "TIR-Learner2.5: $TL25" | tee "$BENCH_ROOT/tl25_path.txt" || { echo "TIR-Learner2.5.sh not found in EDTA 2.1.0 env"; exit 1; }
command -v RepeatMasker > /dev/null && echo "RepeatMasker OK: $(RepeatMasker -v 2>&1 | head -1)"
conda deactivate

# --- Peer tools -----------------------------------------------------------
if ! conda env list | grep -q "^$ENV_PEERS "; then
  # MITE-Tracker: python3, biopython, pandas, BLAST+, vsearch, cd-hit
  # MITE-Hunter (original Han & Wessler code): perl, legacy BLAST (blastall/formatdb), muscle 3.8
  "$MAMBA" create -y -n "$ENV_PEERS" -c conda-forge -c bioconda \
      python=3.10 biopython pandas blast vsearch cd-hit blast-legacy "muscle=3.8" perl make cxx-compiler
fi
cd "$TOOLS_DIR"
[ -d MITE-Tracker ] || git clone https://github.com/INTABiotechMJ/MITE-Tracker.git
[ -d mitehunter ]   || git clone https://github.com/robsyme/mitehunter.git
if [ ! -x miteFinder/bin/miteFinder ]; then
  [ -d miteFinder ] || git clone --branch v3.0 --depth 1 https://github.com/screamer/miteFinder.git
  (conda activate "$ENV_PEERS" && cd miteFinder && make)
fi
for d in MITE-Tracker mitehunter miteFinder; do echo "$d: $(git -C $d rev-parse --short HEAD)"; done | tee "$BENCH_ROOT/peer_tool_commits.txt"

# HiTE: the authors' container
command -v apptainer > /dev/null || command -v singularity > /dev/null || { echo "apptainer/singularity not found"; exit 1; }
[ -f "$TOOLS_DIR/HiTE_3.3.3.sif" ] || $(command -v apptainer || command -v singularity) pull "$TOOLS_DIR/HiTE_3.3.3.sif" docker://kanghu/hite:3.3.3
echo "OSC setup done."
