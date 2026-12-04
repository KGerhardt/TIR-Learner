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
genome size; a whole-run row sits at the bottom. Checkpoint I/O is not drawn as a step (v3 ~1-3 s,
v4 0 s) but is included in the whole-run times. Runs: OSC Pitzer `cpu-exp`, whole 48-core node
(Xeon Platinum 8268) per run, v3 `-s others`, v4 without `-s`.

```
cd timing_sankey
python -I plot_timing_sankey.py inputs/timing --sizes inputs/genome_sizes.tsv --threads 48 \
    --out output/timing_sankey.pdf
```

`test/` is the same figure on local rice Chr1 slices (1.25-10 Mb, 16 threads), used to check the
layout before the VGP runs finished; its rendering is stamped TEST DATA.
