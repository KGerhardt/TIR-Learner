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

v3's de novo steps (left) linked to the v4 stages that now do that work (right). One pair of panels per v4
stage on the right: wall time (log) and core use against genome size, v4 in blue and the v3 steps linked to
that stage summed in orange (a v3 step linked to several stages is split equally), with v4's speedup for the
stage above each wall panel (from genomes where both versions finished). Every finished run is plotted; a run
recorded as failed (`failed.txt`, from `benchmarks/revision2026/record_failure.sh`) is drawn as an X at its
elapsed time at failure, in the panel of the v4 stage holding the step it failed in, and footnoted with the
failure, memory, step reached and time to failure. Not drawn: whole-run times (the paper's speedup figures show them) and
checkpoint I/O (v3 ~1-3 s, v4 0 s). Runs: OSC Pitzer `cpu-exp`, whole 48-core node (Xeon Platinum 8268)
per run, v3 `-s others`, v4 without `-s`.

```
cd timing_sankey
python -I plot_timing_sankey.py inputs/timing --sizes inputs/genome_sizes.tsv --threads 48 \
    --out output/timing_sankey.pdf
```

Layout work happens in `test/`:
- `test/provisional_inputs/` + `test/timing_sankey_provisional.*`: the first four OSC genomes as pasted from
  the terminal (CPU rebuilt from rounded core-use %, sizes from timing_genomes.tsv, v4 OUTPUT times invented),
  stamped PROVISIONAL:
  `python -I plot_timing_sankey.py test/provisional_inputs/timing --sizes test/provisional_inputs/genome_sizes.tsv --threads 48 --out test/timing_sankey_provisional.pdf --note PROVISIONAL`
- `test/inputs/` + `test/timing_sankey_test.*`: local rice Chr1 slices (1.25-10 Mb, 16 threads), stamped TEST DATA.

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
