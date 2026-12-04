"""Repeat content vs runtime, TIR-Learner v4 on the VGP genomes (reviewer question on repeats).

    python -I plot_repeat_runtime.py --out output/repeat_runtime.pdf

Inputs (inputs/):
  vgp_all_genomes_timing.csv  per-genome GNU time of the paper's v4 runs (Anvil, cnn_ratio 2 rows used)
  genome_stats.tsv            genome size (bp) per genome file
  vgp_candidates.tsv          per-genome candidates reaching the CNN (GRF + TIRvish JSONs), from
                              benchmarks/revision2026/count_candidates.py over the run archives
Model: log(wall) = b0 + b1 log(size) + b2 log(candidates), least squares (size-only fit reported for comparison).
A. observed vs predicted wall time from that model.
B. added-variable plot for candidates: runtime and candidate count each relative to what genome size predicts;
   the slope is the candidate effect at fixed size (b2).
Writes the joined table and the statistics beside the figure (<out>.tsv, <out>.stats.txt).
"""
import argparse
import csv
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

BLUE, INK, INK2, GRID = "#257de0", "#191919", "#666666", "#e6e6e6"


def gid(path):
    return os.path.basename(path).rsplit(".fa", 1)[0]


def spearman(x, y):
    rk = lambda v: np.argsort(np.argsort(v)).astype(float)
    return float(np.corrcoef(rk(x), rk(y))[0, 1])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--inputs", default="inputs")
    ap.add_argument("--out", default="output/repeat_runtime.pdf")
    a = ap.parse_args()
    I = lambda f: os.path.join(a.inputs, f)

    size = {gid(r["genome_file_path"]): int(r["genome_size_bp"])
            for r in csv.DictReader(open(I("genome_stats.tsv")), delimiter="\t")}
    wall = {gid(r["genome"]): float(r["wall_s"])
            for r in csv.DictReader(open(I("vgp_all_genomes_timing.csv"))) if r["cnn_ratio"] == "2"}
    cand = {r["genome"]: r for r in csv.DictReader(open(I("vgp_candidates.tsv")), delimiter="\t")}
    g = sorted(k for k in wall if k in cand and size.get(k, 0) > 0)

    S = np.array([size[k] for k in g], float) / 1e9                       # Gb
    W = np.array([wall[k] for k in g])                                    # s
    N = np.array([int(cand[k]["grf_candidates"]) + int(cand[k]["tirvish_candidates"]) for k in g], float)
    D = N / (S * 1e3)                                                     # candidates per Mb

    # log(wall) = b0 + b1 log(size) + b2 log(count): size and repeat load together
    ls, ln, lw = np.log(S), np.log(N), np.log(W)
    def ols(cols, y):
        X = np.column_stack([np.ones_like(y)] + cols)
        beta = np.linalg.lstsq(X, y, rcond=None)[0]
        pred = X @ beta
        return beta, 1 - ((y - pred) ** 2).sum() / ((y - y.mean()) ** 2).sum(), pred
    b_size, r2_size, _ = ols([ls], lw)
    b_both, r2_both, pred = ols([ls, ln], lw)
    # added-variable plot for count: what size leaves unexplained in runtime vs in count
    rw = lw - ols([ls], lw)[2]
    rn = ln - ols([ls], ln)[2]
    err = np.exp(np.abs(lw - pred)) - 1
    stats = [f"genomes: {len(g)}",
             f"size only:    log W = {b_size[0]:.3f} + {b_size[1]:.3f} log S      R2 = {r2_size:.3f}",
             f"size + count: log W = {b_both[0]:.3f} + {b_both[1]:.3f} log S + {b_both[2]:.3f} log N   R2 = {r2_both:.3f}",
             f"  equivalently W ~ S^{b_both[1] + b_both[2]:.2f} x (N/S)^{b_both[2]:.2f}  (N/S = candidate density)",
             f"corr(log S, log N) = {np.corrcoef(ls, ln)[0, 1]:.3f}",
             f"size + count: median |error| {np.median(err) * 100:.1f}%, within 2x {(err <= 1).mean() * 100:.1f}%",
             f"Spearman(count | size, runtime | size) = {spearman(rn, rw):.3f}",
             f"candidates/Mb median {np.median(D):.0f}, 5-95% {np.percentile(D, 5):.0f}-{np.percentile(D, 95):.0f}"]

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7, "axes.linewidth": 0.5,
                         "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.minor.width": 0.4,
                         "ytick.minor.width": 0.4, "axes.labelcolor": INK2, "xtick.color": INK2,
                         "ytick.color": INK2, "text.color": INK})
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.2, 3.2), gridspec_kw={"wspace": 0.32})
    for ax in (ax1, ax2):
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(True, which="major", color=GRID, lw=0.5, zorder=0)
    dot = dict(s=9, color=BLUE, alpha=0.55, lw=0, zorder=2)
    fmt = FuncFormatter(lambda v, _: f"{v:g}")

    # A: observed vs predicted from size + count
    P = np.exp(pred) / 60
    ax1.set_xscale("log"); ax1.set_yscale("log")
    ax1.scatter(P, W / 60, **dot)
    lim = [min(P.min(), (W / 60).min()) * 0.8, max(P.max(), (W / 60).max()) * 1.25]
    ax1.plot(lim, lim, color=INK, lw=1, zorder=3)
    ax1.set_xlim(lim); ax1.set_ylim(lim)
    ax1.set_xlabel("predicted wall time (min), size + candidates")
    ax1.set_ylabel("observed wall time (min)")
    ax1.xaxis.set_major_formatter(fmt); ax1.yaxis.set_major_formatter(fmt)
    ax1.text(0.03, 0.97, f"n = {len(g)}\nR\u00b2 = {r2_both:.2f}  (size only {r2_size:.2f})\n"
             f"wall \u221d size$^{{{b_both[1]:.2f}}}$ \u00d7 candidates$^{{{b_both[2]:.2f}}}$",
             transform=ax1.transAxes, ha="left", va="top")
    ax1.set_title("A", loc="left", fontweight="bold")

    # B: added-variable plot for candidate count (log scale, centred; ticks as fold change)
    ax2.axhline(0, color=INK2, lw=0.6, zorder=1); ax2.axvline(0, color=INK2, lw=0.6, zorder=1)
    ax2.scatter(rn, rw, **dot)
    xr = np.array([rn.min(), rn.max()])
    ax2.plot(xr, b_both[2] * xr, color=INK, lw=1, zorder=3)
    fold = FuncFormatter(lambda v, _: f"{np.exp(v):.2g}x")
    ticks = np.log([0.25, 0.5, 1, 2, 4, 8, 16])
    lo, hi = ax2.get_ylim(); ax2.set_ylim(min(lo, np.log(0.5) - 0.08), hi)      # show at least 0.5x-2x
    for ax_, (lo, hi) in ((ax2.xaxis, ax2.get_xlim()), (ax2.yaxis, ax2.get_ylim())):
        ax_.set_major_locator(matplotlib.ticker.FixedLocator([t for t in ticks if lo <= t <= hi]))
        ax_.set_major_formatter(fold)
    ax2.set_xlabel("candidates relative to genomes of the same size")
    ax2.set_ylabel("wall time relative to genomes of the same size")
    ax2.text(0.03, 0.97, f"slope {b_both[2]:.2f}\nSpearman \u03c1 = {spearman(rn, rw):.2f}",
             transform=ax2.transAxes, ha="left", va="top")
    ax2.set_title("B", loc="left", fontweight="bold")

    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    fig.savefig(a.out, dpi=300, bbox_inches="tight")
    base = os.path.splitext(a.out)[0]
    fig.savefig(base + ".png", dpi=200, bbox_inches="tight")
    with open(base + ".tsv", "w") as o:
        o.write("genome\tsize_gb\twall_s\tcandidates\tcandidates_per_mb\tpredicted_s\n")
        for k, s_, w, n, d, p_ in zip(g, S, W, N, D, np.exp(pred)):
            o.write(f"{k}\t{s_:.4f}\t{w:.2f}\t{int(n)}\t{d:.1f}\t{p_:.2f}\n")
    open(base + ".stats.txt", "w").write("\n".join(stats) + "\n")
    print("\n".join(stats))


if __name__ == "__main__":
    main()
