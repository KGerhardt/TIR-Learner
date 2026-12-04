# Cluster settings for the revision benchmarks: copy to config.osc.sh / config.anvil.sh,
# edit, and select with BENCH_CONFIG=... Only settings live here; every script then
# sources common.sh (tracked in git), so `git pull` updates the logic without touching
# your copy. Anything not set here gets its default from common.sh.

# --- SLURM ---------------------------------------------------------------
export SLURM_ACCOUNT="FILL_ME"          # your allocation / project code
export SLURM_PARTITION="FILL_ME"        # Anvil: wholenode ; OSC: cpu-exp (48-core Xeon 8268; "cpu" mixes 40-core nodes)
export THREADS=48                       # thread count used in the manuscript's v3/v4 runs
export WALLTIME="48:00:00"
export TIMING_WALLTIME="96:00:00"       # timing jobs (v3 on 4-5 Gb genomes); Anvil wholenode allows 96 h
export EXCLUSIVE="1"                    # 1: whole node per task (--exclusive); 0: shared partition (Anvil: shared)
export MEM=""                           # --mem per task, e.g. "180G"; empty = partition default

# --- Locations -----------------------------------------------------------
export BENCH_ROOT="FILL_ME"             # everything is written under here, e.g. a scratch directory
export CONDA_MODULE=""                  # OSC: "miniconda3/25.11.1-py312"; empty = no module
export CONDA_ROOT="FILL_ME"             # own install, e.g. $HOME/miniforge3; FILL_ME = the conda on PATH / from the module
export BENCH_LOCAL="0"                  # 1: conda envs as prefix envs + all caches under $BENCH_ROOT (nothing in $HOME)

# --- Accuracy scoring (OSC only) -----------------------------------------
export SHRIMP_SRC=""                     # folder holding the Fig 2A shrimp FASTAs (get_shrimp.sh); OSC: your scratch dir
export MASKERAIDE_PACK="FILL_ME"        # maskeraide-<sha>.tar.gz from MaskerAide's tools/make_pack.sh (scp it over)
