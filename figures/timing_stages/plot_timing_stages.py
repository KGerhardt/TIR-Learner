"""Stage timing in v4's units: each v4 stage against the v3 steps that did the same work, summed.

    python -I plot_timing_stages.py inputs/timing --sizes inputs/genome_sizes.tsv --threads 48 \
        --out output/timing_stages.pdf

One row per v4 stage (v4 is the reference). Left: wall time (log axis shared by all rows); right: core use
(CPU seconds / (wall seconds x threads)). Every genome plotted against genome size; v3 orange, v4 blue.
Each wall panel states v4's speedup over v3 for that stage (range over genomes).

v3 steps go to the v4 stage that now does their work (V3_TO_V4). Three v3 steps feed more than one v4 stage
(merge, TIR/TSD check, post-processing); their wall and CPU time is split equally across those stages.
Checkpoint I/O (v3 ~1-3 s, v4 none) and whole-run totals are not drawn. Runs recorded as failed
(failed.txt, from benchmarks/revision2026/record_failure.sh) are footnoted.
Reads <timing_dir>/<genome>/<v3|v4>/stage_timings.tsv.
"""
import argparse
import csv
import os
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter, MaxNLocator

V3_COLOR, V4_COLOR = "#f47230", "#257de0"     # categorical slots 2 and 1 (validated pair)
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"

V4_STAGES = [("PRE", "scan + split genome"), ("TIRVISH", "TIRvish + filters"), ("GRF", "GRF + filters"),
             ("CNN", "CNN + TIR/TSD checks + overlap removal"), ("OUTPUT", "write outputs")]
V3_TO_V4 = {"PRE": ["PRE"], "M4.S1": ["TIRVISH"], "M4.S2": ["TIRVISH"], "M4.S3": ["GRF"], "M4.S4": ["GRF"],
            "M4.S5": ["TIRVISH", "GRF"],             # merge: v4 dereplicates within each tool's chunks
            "M4.S6": ["CNN"], "M4.S7": ["CNN"], "M4.S8": ["CNN"],
            "M4.S9": ["TIRVISH", "GRF", "CNN"],      # generic TIR/TSD check now per chunk; family checks in CNN
            "M4.S10": ["OUTPUT"], "POST": ["CNN", "OUTPUT"]}   # overlap removal now in the CNN stage
TICKS = [(0.01, "10 ms"), (0.1, "0.1 s"), (1, "1 s"), (10, "10 s"), (60, "1 min"), (600, "10 min"),
         (3600, "1 h"), (36000, "10 h"), (86400, "1 d")]


def read_stages(path):
    return {r["stage_id"]: (float(r["wall_s"]), float(r["cpu_total_s"]))
            for r in csv.DictReader(open(path), delimiter="\t")}


def to_v4_units(rows, version):
    """{v4 stage: (wall_s, cpu_s)}; v3 steps summed into v4 stages per V3_TO_V4."""
    if version == "v4":
        return {k: rows[k] for k, _ in V4_STAGES if k in rows}
    out = {}
    for step, (w, c) in rows.items():
        homes = V3_TO_V4.get(step)
        if not homes:
            continue                                   # CKPT, TOTAL
        for h in homes:
            ow, oc = out.get(h, (0.0, 0.0))
            out[h] = (ow + w / len(homes), oc + c / len(homes))
    return out


def load(timing_dir, sizes):
    """{version: {stage: [(genome, size_bp, wall_s, cpu_s)]}}, only genomes with both versions finished."""
    data = {"v3": {}, "v4": {}}
    for g in sorted(os.listdir(timing_dir)):
        paths = {v: os.path.join(timing_dir, g, v, "stage_timings.tsv") for v in ("v3", "v4")}
        if g not in sizes or not all(os.path.exists(p) for p in paths.values()):
            continue
        for v, p in paths.items():
            for k, (w, c) in to_v4_units(read_stages(p), v).items():
                data[v].setdefault(k, []).append((g, sizes[g], w, c))
    for v in data:
        for k in data[v]:
            data[v][k].sort(key=lambda t: t[1])
    return data


def failures(timing_dir, sizes, unit, scale):
    out = []
    for g in sorted(os.listdir(timing_dir)):
        for v in ("v3", "v4"):
            d = os.path.join(timing_dir, g, v)
            if os.path.exists(os.path.join(d, "failed.txt")) and not os.path.exists(os.path.join(d, "stage_timings.tsv")):
                kv = dict(l.rstrip("\n").split("=", 1) for l in open(os.path.join(d, "failed.txt")) if "=" in l)
                state = {"OUT_OF_MEMORY": "out of memory", "TIMEOUT": "time limit"}.get(kv.get("state", ""),
                                                                                       kv.get("state", "failed").lower())
                m = re.match(r"Module (\d+), Step (\d+)", kv.get("last_step", ""))
                where = f" in M{m.group(1)}.S{m.group(2)}" if m else ""
                mem = f" ({kv['mem_used']} of {kv['mem_limit']})" if kv.get("mem_used") and kv.get("mem_limit") else ""
                sz = f" ({sizes[g] / scale:.2f} {unit})" if g in sizes else ""
                hours = float(kv.get("elapsed_s", 0) or 0) / 3600
                out.append(f"{v} on {g}{sz}: {state}{mem}{where} after {hours:.1f} h")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("timing_dir")
    ap.add_argument("--sizes", required=True, help="genome_sizes.tsv: name<TAB>size in bp")
    ap.add_argument("--threads", type=int, required=True)
    ap.add_argument("--out", default="output/timing_stages.pdf")
    ap.add_argument("--note", default="", help="line printed above the figure (e.g. PROVISIONAL)")
    a = ap.parse_args()

    sizes = {r[0]: int(r[1]) for r in csv.reader(open(a.sizes), delimiter="\t") if r and not r[0].startswith("#")}
    data = load(a.timing_dir, sizes)
    unit, scale = ("Gb", 1e9) if max(sizes.values()) >= 1e8 else ("Mb", 1e6)
    shown = [s for v in data for k in data[v] for _, s, _, _ in data[v][k]]
    xmax = max(shown) / scale * 1.08
    walls = [w for v in data for k in data[v] for _, _, w, _ in data[v][k] if w > 0]
    ylo = max(0.01, min(walls) / 1.5)
    yhi = max(walls) * 2

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7, "axes.linewidth": 0.5,
                         "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.major.size": 2,
                         "ytick.major.size": 2, "text.color": INK, "axes.labelcolor": INK2,
                         "xtick.color": INK2, "ytick.color": INK2})
    n = len(V4_STAGES)
    fig, axes = plt.subplots(n, 2, figsize=(7.0, 1.35 * n + 0.7), sharex=True,
                             gridspec_kw={"width_ratios": [3, 1], "wspace": 0.22, "hspace": 0.34})
    line = dict(lw=1.2, marker="o", ms=3.5, mew=0)
    for i, (k, name) in enumerate(V4_STAGES):
        aw, au = axes[i]
        for ax in (aw, au):
            ax.spines[["top", "right"]].set_visible(False)
            ax.grid(True, axis="y", color=GRID, lw=0.5, zorder=0)
            ax.set_xlim(0, xmax)
        for v, col in (("v3", V3_COLOR), ("v4", V4_COLOR)):
            pts = [(s / scale, w, c) for _, s, w, c in data[v].get(k, []) if w > 0]
            if not pts:
                continue
            xs, ws, cs = zip(*pts)
            aw.plot(xs, ws, color=col, zorder=3, **line)
            au.plot(xs, [100 * c / (w * a.threads) for _, w, c in pts], color=col, zorder=3, **line)
        aw.set_yscale("log"); aw.set_ylim(ylo, yhi)
        aw.yaxis.set_major_locator(FixedLocator([t for t, _ in TICKS if ylo <= t <= yhi]))
        aw.yaxis.set_major_formatter(FuncFormatter(lambda y, _: dict(TICKS).get(y, "")))
        aw.yaxis.set_minor_locator(FixedLocator([]))
        au.set_ylim(0, 100); au.set_yticks([0, 50, 100])
        aw.set_title(name, loc="left", fontsize=7, fontweight="bold", pad=3)
        r = {g: w for g, _, w, _ in data["v3"].get(k, [])}
        sp = [r[g] / w for g, _, w, _ in data["v4"].get(k, []) if g in r and w > 0.05 and r[g] > 0.05]
        if sp:
            lo, hi = min(sp), max(sp)
            txt = f"v4 {lo:.0f}× faster" if round(lo) == round(hi) else f"v4 {lo:.0f}–{hi:.0f}× faster"
            aw.text(1.0, 1.02, txt, transform=aw.transAxes, ha="right", va="bottom", fontsize=6.5, color=INK2)
        if i == 0:
            au.set_title("core use (%)", loc="left", fontsize=7, color=INK2, pad=3)
            # direct labels left of the first point in the first wall panel
            for v, col in (("v3", V3_COLOR), ("v4", V4_COLOR)):
                pts = [(s / scale, w) for _, s, w, _ in data[v].get(k, []) if w > 0]
                if pts:
                    aw.annotate(v, pts[0], xytext=(-5, 0), textcoords="offset points",
                                ha="right", va="center", fontsize=6.5, color=INK)
    axes[-1][0].xaxis.set_major_locator(MaxNLocator(nbins=5, integer=xmax > 3))   # x is shared by all panels
    axes[-1][0].set_xlabel(f"genome size ({unit})"); axes[-1][1].set_xlabel(f"genome size ({unit})")
    fig.text(0.015, 0.5, "wall time", rotation=90, va="center", ha="left", color=INK2)
    handles = [plt.Line2D([], [], color=c, **line) for c in (V3_COLOR, V4_COLOR)]
    fig.legend(handles, ["TIR-Learner v3 (steps summed into v4 stages)", "TIR-Learner v4"],
               loc="upper left", bbox_to_anchor=(0.06, 1.0), ncol=2, frameon=False, fontsize=7)
    failed = failures(a.timing_dir, sizes, unit, scale)
    foot = [f"{a.threads} threads, whole node per run. v3 steps shared by several v4 stages are split equally."]
    if failed:
        foot.append("Not finished (no step times): " + "; ".join(failed) + ".")
    fig.text(0.06, 0.005, "\n".join(foot), ha="left", va="bottom", fontsize=6, color=INK2)
    if a.note:
        fig.text(0.98, 1.0, a.note, ha="right", va="top", fontsize=7, color="#c00000", weight="bold")
    fig.subplots_adjust(left=0.1, right=0.97, top=0.92, bottom=0.11 + 0.012 * len(foot))
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    fig.savefig(a.out, dpi=300)
    if a.out.endswith(".pdf"):
        fig.savefig(os.path.splitext(a.out)[0] + ".png", dpi=200)
    print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
