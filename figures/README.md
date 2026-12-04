# Figures (TIR-Learner v4 revision)

One folder per figure. Each holds the script, the exact inputs it was drawn from, and its outputs, so
any figure can be redrawn from this folder alone:

```
figures/<figure>/
  plot_*.py        script (needs only Python 3 + matplotlib)
  inputs/          files copied from the benchmark runs, unchanged
  output/          the rendered figure (PDF for the paper, PNG for viewing)
  test/            optional: a test rendering on stand-in data, with its own inputs/
```

## Getting inputs from the cluster

The benchmark runs (`benchmarks/revision2026/`) write to `$BENCH_ROOT` on OSC. On OSC:

```
cd <tl-scripts>/benchmarks/revision2026
BENCH_CONFIG=config.osc.sh bash bundle_figure_inputs.sh      # prints the archive path
```

Copy the archive here and unpack it into the figure's `inputs/` (for example
`tar -xzf figure_inputs_<date>.tar.gz -C timing_sankey/inputs`). The archive holds, per run:
`stage_timings.tsv`, `run_info.txt` (host, CPU model, threads, commit, start/end), `time_v.txt`
(GNU time: wall, CPU, peak RAM), plus `genome_sizes.tsv` and `genomes_MANIFEST.tsv` (download URL,
bytes and sha256 of each genome), and the rice accuracy reports and R1.4 counts when present.

Plotting environment: `conda create -n tl-plot -c conda-forge python=3.12 matplotlib`.

## timing_sankey

v3's de novo steps (left) linked to the v4 stages that now do that work (right). Each step has a
wall-time panel (log axis shared by both sides) and a core-use panel, with every genome plotted against
genome size. Not drawn: whole-run times (shown by the paper's speedup figures) and checkpoint I/O
(v3 ~1-3 s, v4 0 s). Runs: OSC Pitzer `cpu-exp`, whole 48-core node
(Xeon Platinum 8268) per run, v3 `-s others`, v4 without `-s`.

```
cd timing_sankey
python -I plot_timing_sankey.py inputs/timing --sizes inputs/genome_sizes.tsv --threads 48 \
    --out output/timing_sankey.pdf
```

Runs that failed as a result (v3 out of memory on a whole node; recorded on the cluster with
`benchmarks/revision2026/record_failure.sh`, which writes `failed.txt`) have no step times; the figure
lists them in a footnote with the failure, memory, step reached and time to failure.

`test/provisional_inputs/` + `test/timing_stages_provisional.*`: the timing_stages layout drawn from the first
four OSC genomes as pasted from the terminal (CPU rebuilt from rounded core-use %, sizes from
timing_genomes.tsv, v4 OUTPUT times invented), stamped PROVISIONAL. Layout work on the timing figures happens
in `test/`:
```
cd timing_stages
python -I plot_timing_stages.py ../timing_sankey/test/provisional_inputs/timing \
    --sizes ../timing_sankey/test/provisional_inputs/genome_sizes.tsv --threads 48 \
    --out ../timing_sankey/test/timing_stages_provisional.pdf --note PROVISIONAL
```

`test/` is also the same figure on local rice Chr1 slices (1.25-10 Mb, 16 threads), used to check the
layout before the VGP runs finished; its rendering is stamped TEST DATA.

## timing_stages

Stage timing in v4's units (v4 is the reference): one row per v4 stage, v3's steps summed into the v4 stage
that now does their work, wall time (log) and core use against genome size; v3 orange, v4 blue, each row
labelled with v4's speedup for that stage. The three v3 steps that feed several v4 stages (merge,
TIR/TSD check, post-processing) are split equally. Same inputs as timing_sankey (bundle_figure_inputs.sh);
recorded failures (failed.txt) are footnoted. Replaces the sankey as the figure; timing_sankey is kept.

```
cd timing_stages
python -I plot_timing_stages.py inputs/timing --sizes inputs/genome_sizes.tsv --threads 48 \
    --out output/timing_stages.pdf
```

## repeat_runtime

Reviewer question on repeat content vs runtime, over the paper's 578 VGP v4 runs (Anvil, `-k 2`).
Model: log(wall) = b0 + b1 log(size) + b2 log(candidates) (least squares): wall ~ size^0.51 x
candidates^0.38, R^2 0.88 vs 0.84 for size alone (equivalently size^0.89 x density^0.38).
A: observed vs predicted wall time. B: added-variable plot for candidates (runtime and candidate count
each relative to genomes of the same size; slope 0.38, Spearman 0.52). Runtime vs size alone is
already a paper figure, so it is not repeated here.

```
cd repeat_runtime
python -I plot_repeat_runtime.py --out output/repeat_runtime.pdf    # also writes .png, .tsv (joined table), .stats.txt
```

Inputs: `vgp_all_genomes_timing.csv` and `genome_stats.tsv` (copied from the VGP run folder,
`tirlearner/TIR-Learner/tirlearner_run/`), `vgp_phase1_freeze.tsv` (species names), and
`vgp_candidates.tsv` = the 25 per-archive tables in `counts.zip` / `counts_raw/`, made on Anvil by
`benchmarks/revision2026/count_candidates.py` streaming
`/anvil/projects/<allocation>/tirlearner_result_store/full_tirlearner_vgp/tirlearner_vgp.part{1..25}.tar.gz`.
Candidates are what GRF and TIRvish reported that passed v4's per-chunk filters (the CNN's input);
raw search hits are not recorded.
