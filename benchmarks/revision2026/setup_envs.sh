#!/bin/bash
# One-time setup on a cluster. Run on a login node (or in a short job):
#   BENCH_CONFIG=config.anvil.sh bash setup_envs.sh anvil
#   BENCH_CONFIG=config.osc.sh   bash setup_envs.sh osc
# anvil: TIR-Learner checkout + v4 and v3 envs
# osc:   the same, plus v2.5 (EDTA 2.1.0) and the peer tools
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/${BENCH_CONFIG:-config.sh}"
source "$HERE/common.sh"
require BENCH_ROOT CONDA_ROOT
CLUSTER="${1:?usage: setup_envs.sh anvil|osc}"
mkdir -p "$BENCH_ROOT" "$TOOLS_DIR"
source "$CONDA_ROOT/etc/profile.d/conda.sh"
# mamba if the install has it, otherwise conda (recent conda uses the same libmamba solver)
if [ -x "$CONDA_ROOT/bin/mamba" ]; then MAMBA="$CONDA_ROOT/bin/mamba"; else MAMBA=conda; fi

# --- TIR-Learner checkout with both branches ------------------------------
if [ ! -d "$TL_REPO/.git" ]; then
  git clone https://github.com/KGerhardt/TIR-Learner.git "$TL_REPO"
fi
git -C "$TL_REPO" fetch origin
git -C "$TL_REPO" checkout -q "$V4_BRANCH" && git -C "$TL_REPO" pull -q --ff-only
[ -d "$BENCH_ROOT/TIR-Learner-v3" ] || git -C "$TL_REPO" worktree add "$BENCH_ROOT/TIR-Learner-v3" "origin/$V3_BRANCH"

# --- v4 env: environment.yml minus wfa2-py (bioconda recipe may not be merged yet) ---
if ! have_env "$ENV_V4"; then
  grep -v "wfa2-py" "$TL_REPO/environment.yml" > "$BENCH_ROOT/v4_env.yml"
  "$MAMBA" env create $(env_flag "$ENV_V4") -f "$BENCH_ROOT/v4_env.yml"
fi
activate "$ENV_V4"
if ! python -c "import wfa2py" 2>/dev/null; then
  # Prebuilt manylinux wheel from the GitHub release; fall back to building from source.
  pip install --no-deps "$WFA2PY_WHEEL_URL" || {
    "$MAMBA" install -y $(env_flag "$ENV_V4") -c conda-forge rust maturin c-compiler
    pip install --no-deps "git+https://github.com/KGerhardt/wfa2-py.git@v0.1.0"
  }
fi
python -c "import wfa2py; print('v4 env OK, wfa2py', wfa2py.__version__)"
command -v tirvish_rs grf_rs blastn > /dev/null && echo "v4 tools OK"
deactivate

# --- v3 env (pinned file from the v3 branch) ------------------------------
if ! have_env "$ENV_V3"; then
  "$MAMBA" env create $(env_flag "$ENV_V3") -f "$BENCH_ROOT/TIR-Learner-v3/environment.yml"
fi
activate "$ENV_V3"; python -c "import torch, pandas; print('v3 env OK')"; command -v grf-main gt > /dev/null && echo "v3 tools OK"; deactivate

# --- R1.4 code checkouts (created once here, so parallel array tasks never race) ---
mkdir -p "$BENCH_ROOT/r1p4"
for pair in "prefix:$V4_PREFIX_COMMIT" "motif:$V4_MOTIF_COMMIT" "head:origin/$V4_BRANCH"; do
  name=${pair%%:*}; ref=${pair#*:}; code="$BENCH_ROOT/r1p4/code_$name"
  [ -d "$code" ] || git -C "$TL_REPO" worktree add --detach "$code" "$ref"
  # Older commits import pywfa; wfa2py gives identical alignments, so switch the import.
  sed -i 's/^from pywfa import WavefrontAligner$/from wfa2py import WavefrontAligner/' "$code/TIR-Learner4/app/new_tir_tsd.py"
  echo "r1p4 $name: $(git -C "$code" rev-parse --short HEAD)"
done

# --- Rice genome + curated standard (r1p4 on Anvil, accuracy on OSC) -----
bash "$HERE/get_rice.sh"

if [ "$CLUSTER" = "anvil" ]; then
  bash "$HERE/get_vgp.sh"        # timing genomes + fugu, writes $GENOMES_TSV
  echo "Anvil setup done."; exit 0
fi
require MASKERAIDE_PACK

# --- v2.5: EDTA 2.1.0 bundles TIR-Learner2.5 ------------------------------
if ! have_env "$ENV_V2"; then
  "$MAMBA" create -y $(env_flag "$ENV_V2") -c conda-forge -c bioconda edta=2.1.0
fi
activate "$ENV_V2"
# TIR-Learner 2.5's CNN step imports TensorFlow 1.14 on Python 3.6; the solver can pull an absl-py
# too new for 3.6 ("metaclass conflict" in absl.flags), which empties Module 3. Pin a 3.6-compatible one.
if ! python -c "import tensorflow" > /dev/null 2>&1; then
  deactivate
  "$MAMBA" install -y $(env_flag "$ENV_V2") -c conda-forge "absl-py=0.15.0"
  activate "$ENV_V2"
fi
python -c "import tensorflow as tf, keras; print('v2.5 env OK: tensorflow', tf.__version__)" 2>&1 | grep -v Warning | tail -n 1
python -c "import tensorflow" > /dev/null 2>&1 || { echo "TensorFlow does not import in $ENV_V2"; exit 1; }
TL25=$(find "$CONDA_PREFIX" -name TIR-Learner2.5.sh -print -quit)
[ -n "$TL25" ] && echo "TIR-Learner2.5: $TL25" | tee "$BENCH_ROOT/tl25_path.txt" || { echo "TIR-Learner2.5.sh not found in EDTA 2.1.0 env"; exit 1; }
deactivate

# --- Peer tools -----------------------------------------------------------
if ! have_env "$ENV_PEERS"; then
  # MITE-Tracker: python3, biopython, pandas, BLAST+, vsearch, cd-hit
  # MITE-Hunter (original Han & Wessler code): perl, legacy BLAST (blastall/formatdb), muscle 3.8
  "$MAMBA" create -y $(env_flag "$ENV_PEERS") -c conda-forge -c bioconda \
      python=3.10 "biopython=1.79" pandas blast vsearch cd-hit blast-legacy "muscle=3.8" mdust perl make cxx-compiler
fi
# Envs made before these pins: MITE-Tracker imports Bio.SeqUtils.GC (removed in Biopython 1.80);
# MITE-Hunter's installer needs mdust.
activate "$ENV_PEERS"
command -v mm2plus > /dev/null || "$MAMBA" install -y $(env_flag "$ENV_PEERS") -c conda-forge -c bioconda mm2plus   # hite_filter
if ! python -c "import Bio, sys; sys.exit(Bio.__version__ != '1.79')" 2>/dev/null || ! command -v mdust > /dev/null; then
  deactivate
  "$MAMBA" install -y $(env_flag "$ENV_PEERS") -c conda-forge -c bioconda "biopython=1.79" mdust
  activate "$ENV_PEERS"
fi
cd "$TOOLS_DIR"
[ -d MITE-Tracker ] || git clone https://github.com/INTABiotechMJ/MITE-Tracker.git
# MITE-Tracker runs ./vsearch-2.7.1/bin/vsearch from its own folder (its readme installs 2.7.1 there); official 2.7.1 build
if [ ! -x MITE-Tracker/vsearch-2.7.1/bin/vsearch ]; then
  curl -fsSL -o vsearch-2.7.1.tgz https://github.com/torognes/vsearch/releases/download/v2.7.1/vsearch-2.7.1-linux-x86_64.tar.gz
  echo "7b766fa2d40d708f6e89f53e680123bb9c68551edc856951befea66c9b05a4df  vsearch-2.7.1.tgz" | sha256sum -c --quiet
  tar -xzf vsearch-2.7.1.tgz && rm -rf MITE-Tracker/vsearch-2.7.1 && mv vsearch-2.7.1-linux-x86_64 MITE-Tracker/vsearch-2.7.1 && rm vsearch-2.7.1.tgz
fi
MITE-Tracker/vsearch-2.7.1/bin/vsearch --version 2>&1 | sed -n 1p
[ -d mitehunter ]   || git clone https://github.com/robsyme/mitehunter.git
# MITE-Hunter ships *.npl templates; its installer writes the runnable *.pl with tool paths filled in.
if [ ! -s mitehunter/MITE_Hunter_manager.pl ]; then
  (cd mitehunter && perl MITE_Hunter_Installer.pl -d "$TOOLS_DIR/mitehunter/" -f "$(command -v formatdb)" \
      -b "$(command -v blastall)" -m "$(command -v mdust)" -M "$(command -v muscle)" > installer.log 2>&1)
  [ -s mitehunter/MITE_Hunter_manager.pl ] || { echo "MITE-Hunter install failed; see $TOOLS_DIR/mitehunter/installer.log"; exit 1; }
fi
# This fork (robsyme 0d071bb) wraps worker3's calls in systemsafe(), which dies on any non-zero exit, where
# the original MITE-Hunter used system() and moved on. Two calls fail by design in step 6:
#  - identify_TE_from_mutialign.pl die()s to reject a candidate (flanks too alike to be a TE boundary);
#  - blastall exits non-zero on a low-complexity query ("Could not calculate ungapped Karlin-Altschul
#    parameters") but still writes temp_blast.out, and a query without hits is skipped.
# Call both with plain system(). Idempotent.
W=mitehunter/MITE_Hunter_worker3.pl
sed -i -e 's/systemsafe(\("perl [^"]*identify_TE_from_mutialign\.pl \)/system(\1/' \
       -e 's/systemsafe(\("[^"]*blastall \)/system(\1/' "$W"
grep -q 'system("perl [^"]*identify_TE_from_mutialign' "$W" && ! grep -q 'systemsafe("[^"]*blastall ' "$W" \
  || { echo "MITE-Hunter worker3 patch did not apply"; exit 1; }
deactivate
if [ ! -x miteFinder/bin/miteFinder ]; then
  [ -d miteFinder ] || git clone --branch v3.0 --depth 1 https://github.com/screamer/miteFinder.git
  (activate "$ENV_PEERS" && cd miteFinder && make)
fi
for d in MITE-Tracker mitehunter miteFinder; do echo "$d: $(git -C $d rev-parse --short HEAD)"; done | tee "$BENCH_ROOT/peer_tool_commits.txt"

# HiTE: the authors' container
command -v apptainer > /dev/null || command -v singularity > /dev/null || { echo "apptainer/singularity not found"; exit 1; }
[ -f "$TOOLS_DIR/HiTE_3.3.3.sif" ] || $(command -v apptainer || command -v singularity) pull "$TOOLS_DIR/HiTE_3.3.3.sif" docker://kanghu/hite:3.3.3

# --- Accuracy scoring: MaskerAide (from a source pack) + EDTA lib-test.py ----
if ! have_env "$ENV_EVAL"; then
  "$MAMBA" create -y $(env_flag "$ENV_EVAL") -c conda-forge -c bioconda \
      "rust>=1.85" c-compiler hdf5 pkg-config python=3.12 pyfastx bitarray
fi
activate "$ENV_EVAL"
# Rebuild if there is no build, or it is not a recorded GCC build (e.g. an earlier icc build).
if [ ! -x "$MASKERAIDE_BIN/maskeraide" ] || ! grep -qi "gcc" "$TOOLS_DIR/maskeraide/COMPILER" 2>/dev/null; then
  [ -s "$MASKERAIDE_PACK" ] || { echo "MASKERAIDE_PACK ($MASKERAIDE_PACK) not found"; exit 1; }
  mkdir -p "$TOOLS_DIR/maskeraide"; tar -xzf "$MASKERAIDE_PACK" -C "$TOOLS_DIR/maskeraide"
  src=$(basename "$MASKERAIDE_PACK" .tar.gz)        # make_pack.sh: maskeraide-<sha>.tar.gz holds maskeraide-<sha>/
  # GCC from the eval env, never a site compiler from modules (OSC: CC=icc). MaskerAide's
  # RepeatMasker-identical output relies on TRF/BLAST built with GCC's default floating point;
  # icc's default fast math can change scores and so the masks.
  CC="$(command -v x86_64-conda-linux-gnu-gcc || command -v gcc)"
  CXX="$(command -v x86_64-conda-linux-gnu-g++ || command -v g++)"
  echo "MaskerAide build compiler: $("$CC" --version 2>&1 | sed -n 1p)" | tee "$TOOLS_DIR/maskeraide/COMPILER"
  rm -rf "$TOOLS_DIR/maskeraide/target"                # no objects from an earlier (other-compiler) build
  CC="$CC" CXX="$CXX" CFLAGS="" CXXFLAGS="" HDF5_DIR="$CONDA_PREFIX" CARGO_TARGET_DIR="$TOOLS_DIR/maskeraide/target" \
      "$TOOLS_DIR/maskeraide/$src/build_pack.sh" "$MASKERAIDE_BIN"
fi
mkdir -p "$LIBTEST_DIR/bin"
EDTA_RAW="https://raw.githubusercontent.com/oushujun/EDTA/$EDTA_COMMIT"
[ -s "$LIBTEST_DIR/lib-test.py" ] || curl -fsSL -o "$LIBTEST_DIR/lib-test.py" "$EDTA_RAW/lib-test.py"
[ -s "$LIBTEST_DIR/bin/TE_Sequence_Ontology.txt" ] || \
  curl -fsSL -o "$LIBTEST_DIR/bin/TE_Sequence_Ontology.txt" "$EDTA_RAW/bin/TE_Sequence_Ontology.txt"
# Warm-up and smoke test: maskeraide fills MASKERAIDE_HOME (matrices, Dfam root) once here, so the
# eval array tasks don't all download it; lib-test.py then scores the slice.
export MASKERAIDE_HOME; W="$BENCH_ROOT/eval_smoke"; rm -rf "$W"; mkdir -p "$W"; cd "$W"
python -c "import pyfastx; s = pyfastx.Fasta('$RICE_GENOME', build_index=False); n, q = next(iter(s)); print('>' + n); print(q[:200000])" > slice.fa
"$MASKERAIDE_BIN/maskeraide" -pa 2 -q -no_is -norna -nolow -div 40 -cutoff 225 \
    -lib "$BENCH_ROOT/data/rice/rice7.0.1.liban.TIR" slice.fa > maskeraide.log 2>&1
zcat "$RICE_STD_OUT" | awk 'NR <= 3 || ($5 == "Chr1" && $7 <= 200000)' > std_slice.out
python -I "$LIBTEST_DIR/lib-test.py" --genome slice.fa --test slice.fa.out --reference std_slice.out > libtest.log 2>&1
grep "^slice.fa.out.tir.lib.report" slice.fa.out.repeatmasker.lib.report \
  && echo "MaskerAide + lib-test.py OK (curated TIR library on 200 kb of Chr1: precision should be ~0.95)"
deactivate
echo "OSC setup done."
