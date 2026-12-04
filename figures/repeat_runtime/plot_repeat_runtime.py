"""Repeat content vs runtime, TIR-Learner v4 on the VGP genomes (reviewer question on repeats).

    python -I plot_repeat_runtime.py --out output/repeat_runtime.pdf

Inputs (inputs/):
  vgp_all_genomes_timing.csv  per-genome GNU time of the paper's v4 runs (Anvil, cnn_ratio 2 rows used)
  genome_stats.tsv            genome size (bp) per genome file
  vgp_candidates.tsv          per-genome candidates reaching the CNN (GRF + TIRvish JSONs), from
                              benchmarks/revision2026/count_candidates.py over the run archives
A. wall time vs genome size, with a Theil-Sen fit wall = a + b * size.
B. each genome's wall time relative to that fit vs TIR candidate density (candidates per Mb).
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

    i, j = np.triu_indices(len(S), 1)
    ok = S[j] != S[i]
    b = float(np.median((W[j] - W[i])[ok] / (S[j] - S[i])[ok]))          # Theil-Sen slope, s per Gb
    a0 = float(np.median(W - b * S))                                      # intercept, s
    R = W / (a0 + b * S)                                                  # ratio to the fit
    slope, icpt = np.polyfit(np.log(D), np.log(R), 1)
    rho = spearman(D, R)
    stats = [f"genomes: {len(g)}", f"fit: wall = {a0:.1f} s + {b:.1f} s/Gb (Theil-Sen)",
             f"Spearman(ratio to fit, candidates/Mb) = {rho:.3f}",
             f"Spearman(ratio to fit, genome size) = {spearman(S, R):.3f}",
             f"log-log trend: ratio ~ density^{slope:.3f}",
             f"within 2x of fit: {(R <= 2).mean() * 100:.1f}% ({(R > 2).sum()} above 2x)",
             f"candidates/Mb median {np.median(D):.0f}, 5-95% {np.percentile(D, 5):.0f}-{np.percentile(D, 95):.0f}"]

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7, "axes.linewidth": 0.5,
                         "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.minor.width": 0.4,
                         "ytick.minor.width": 0.4, "axes.labelcolor": INK2, "xtick.color": INK2,
                         "ytick.color": INK2, "text.color": INK})
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.2, 3.2), gridspec_kw={"wspace": 0.32})
    for ax in (ax1, ax2):
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(True, which="major", color=GRID, lw=0.5, zorder=0)
    dot = dict(s=9, color=BLUE, alpha=0.55, lw=0, zorder=2)

    # A: wall time vs size
    ax1.scatter(S, W / 60, **dot)
    xs = np.geomspace(S.min() * 0.9, S.max() * 1.1, 200)
    ax1.plot(xs, (a0 + b * xs) / 60, color=INK, lw=1, zorder=3)
    ax1.set_xlabel("genome size (Gb)"); ax1.set_ylabel("wall time (min)")
    ax1.text(0.03, 0.97, f"{a0:.0f} s + {b:.0f} s per Gb", transform=ax1.transAxes, ha="left", va="top")
    fmt = FuncFormatter(lambda v, _: f"{v:g}")
    ax1.xaxis.set_major_formatter(fmt); ax1.yaxis.set_major_formatter(fmt)
    ax1.set_title("A", loc="left", fontweight="bold")

    # B: ratio to fit vs candidate density
    ax2.axhline(1, color=INK2, lw=0.6, zorder=1)
    ax2.axhline(2, color=INK2, lw=0.6, ls=(0, (3, 2)), zorder=1)
    ax2.scatter(D, R, **dot)
    xd = np.geomspace(D.min(), D.max(), 100)
    ax2.plot(xd, np.exp(icpt) * xd ** slope, color=INK, lw=1, zorder=3)
    ax2.set_xlabel("TIR candidates per Mb (GRF + TIRvish)")
    ax2.set_ylabel("wall time / fit in A")
    ax2.xaxis.set_major_formatter(fmt); ax2.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}x"))
    ax2.text(0.03, 0.97, f"n = {len(g)}\nSpearman ρ = {rho:.2f}", transform=ax2.transAxes, ha="left", va="top")
    ax2.text(D.max(), 2, "2x", ha="right", va="bottom", color=INK2, fontsize=6)
    ax2.set_title("B", loc="left", fontweight="bold")

    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    fig.savefig(a.out, dpi=300, bbox_inches="tight")
    base = os.path.splitext(a.out)[0]
    fig.savefig(base + ".png", dpi=200, bbox_inches="tight")
    with open(base + ".tsv", "w") as o:
        o.write("genome\tsize_gb\twall_s\tcandidates\tcandidates_per_mb\tratio_to_fit\n")
        for k, s, w, n, d, r in zip(g, S, W, N, D, R):
            o.write(f"{k}\t{s:.4f}\t{w:.2f}\t{int(n)}\t{d:.1f}\t{r:.3f}\n")
    open(base + ".stats.txt", "w").write("\n".join(stats) + "\n")
    print("\n".join(stats))


if __name__ == "__main__":
    main()
