"""Stage-timing figure: v3 steps (left) linked to the v4 stages that now do that work (right), with one
pair of panels per v4 stage on the right (wall time, core use), every genome plotted against genome size.
Each v4 stage's panels show v4 (blue) and the v3 steps linked to it, summed (orange); a v3 step linked to
several v4 stages is split equally among them. Each wall panel states v4's speedup for that stage.
Whole-run times are not drawn (the paper's other figures show them); checkpoint I/O is not drawn either.

    python plot_timing_sankey.py inputs/timing --sizes inputs/genome_sizes.tsv --threads 48 --out output/timing_sankey.pdf

Reads <timing_dir>/<genome>/<v3|v4>/stage_timings.tsv (de novo runs: v3 Module 4, v4 without -s). Every finished
run is plotted; the speedup ranges use genomes where both versions finished. A run recorded as failed
(failed.txt, record_failure.sh) is drawn as an X at its elapsed time at failure, in the panel of the v4 stage
holding the step it failed in, and footnoted.
Genome sizes (bp) come from --sizes (name<TAB>bp), or are summed from the FASTA files listed in
--genomes (genomes.tsv) and written to <out>.sizes.tsv.
Wall panels share one log axis; core use = CPU seconds / (wall seconds x threads).
"""
import argparse
import re
import csv
import math
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.path import Path

V3_COLOR, V4_COLOR = "#f47230", "#257de0"     # categorical slots 2 and 1 (validated pair)
INK, INK2, GRID, RIBBON = "#191919", "#666666", "#e6e6e6", "#b8b8b8"

# Conceptual steps, pipeline order. Names are what each step does, not module numbers.
V3_STEPS = [("PRE", "scan genome"), ("M4.S1", "run TIRvish"), ("M4.S2", "parse TIRvish hits"),
            ("M4.S3", "run GRF"), ("M4.S4", "parse GRF hits"), ("M4.S5", "merge TIRvish + GRF"),
            ("M4.S6", "encode for CNN"), ("M4.S7", "CNN predict"), ("M4.S8", "fetch sequences"),
            ("M4.S9", "check TIR + TSD"), ("M4.S10", "save module result"),
            ("POST", "remove overlaps, write")]
V4_STAGES = [("PRE", "scan + split genome"), ("TIRVISH", "TIRvish + filters"), ("GRF", "GRF + filters"),
             ("CNN", "CNN + TIR/TSD checks\n+ overlap removal"), ("OUTPUT", "write outputs")]
# Checkpoint I/O is not drawn (v3 ~1-3 s, v4 0 s).
# Where each v3 step's work happens in v4. Ribbons that rise (M4.S9, POST) are work v4 does earlier.
EDGES = {"PRE": ["PRE"], "M4.S1": ["TIRVISH"], "M4.S2": ["TIRVISH"], "M4.S3": ["GRF"], "M4.S4": ["GRF"],
         "M4.S5": ["TIRVISH", "GRF"],            # v4 dereplicates within each tool's chunks
         "M4.S6": ["CNN"], "M4.S7": ["CNN"], "M4.S8": ["CNN"],
         "M4.S9": ["TIRVISH", "GRF", "CNN"],     # generic TIR check now per chunk; family checks in CNN
         "M4.S10": ["OUTPUT"], "POST": ["CNN", "OUTPUT"]}


def fasta_size(path):
    n = 0
    with open(path, "rb") as f:
        for line in f:
            if not line.startswith(b">"):
                n += len(line.rstrip())
    return n


def genome_sizes(genomes_tsv, cache):
    sizes = {}
    if os.path.exists(cache):
        sizes = {r[0]: int(r[1]) for r in csv.reader(open(cache), delimiter="\t")}
    for row in csv.reader(open(genomes_tsv), delimiter="\t"):
        if not row or row[0].startswith("#") or row[0] in sizes:
            continue
        sizes[row[0]] = fasta_size(row[1])
    with open(cache, "w") as o:
        for k, v in sizes.items():
            o.write(f"{k}\t{v}\n")
    return sizes


def load(timing_dir, sizes, threads):
    """{version: {v4 stage: [(genome, size_bp, wall_s, core_use or None), ...]}}; v3 steps summed into
    the v4 stages EDGES links them to (split equally when linked to several). Every finished run."""
    data = {"v3": {}, "v4": {}}
    for g in sorted(os.listdir(timing_dir)):
        files = {v: os.path.join(timing_dir, g, v, "stage_timings.tsv") for v in ("v3", "v4")}
        if g not in sizes:
            continue
        for v, f in files.items():
            if not os.path.exists(f):
                continue
            acc = {}
            for r in csv.DictReader(open(f), delimiter="\t"):
                homes = [r["stage_id"]] if v == "v4" else EDGES.get(r["stage_id"], [])
                for h in homes:
                    w, c = acc.get(h, (0.0, 0.0))
                    acc[h] = (w + float(r["wall_s"]) / len(homes), c + float(r["cpu_total_s"]) / len(homes))
            for k, _ in V4_STAGES:
                if k in acc:
                    w, c = acc[k]
                    use = c / (w * threads) if w > 0.05 else None    # too short to mean anything
                    data[v].setdefault(k, []).append((g, sizes[g], w, use))
    for v in data:
        for k in data[v]:
            data[v][k].sort(key=lambda t: t[1])
    return data


def failures(timing_dir, sizes):
    """Runs recorded as failed (failed.txt from record_failure.sh): [(version, genome, size_bp, fields)]."""
    out = []
    for g in sorted(os.listdir(timing_dir)):
        for v in ("v3", "v4"):
            f = os.path.join(timing_dir, g, v, "failed.txt")
            if os.path.exists(f) and not os.path.exists(os.path.join(timing_dir, g, v, "stage_timings.tsv")):
                kv = dict(l.rstrip("\n").split("=", 1) for l in open(f) if "=" in l)
                out.append((v, g, sizes.get(g), kv))
    return out


def failure_marks(failed):
    """{v4 stage: [(version, size_bp, elapsed_s)]}: where to draw each failed run's X."""
    marks = {}
    for v, g, size, kv in failed:
        m = re.match(r"Module (\d+), Step (\d+)", kv.get("last_step", ""))
        homes = EDGES.get(f"M{m.group(1)}.S{m.group(2)}", []) if m else []
        if homes and size and kv.get("elapsed_s"):
            marks.setdefault(homes[-1], []).append((v, size, float(kv["elapsed_s"])))
    return marks


def failure_text(failed, unit, scale):
    """One footnote sentence per (version, failure state), e.g. 'v3 ran out of memory (178 GB node), so no
    step times: myotis (2.0 Gb) after 4.1 h in M4.S8; macaque (...) ...'."""
    groups = {}
    for v, g, size, kv in failed:
        groups.setdefault((v, kv.get("state", "FAILED")), []).append((g, size, kv))
    out = []
    for (v, state), runs in groups.items():
        what = {"OUT_OF_MEMORY": "ran out of memory", "TIMEOUT": "hit the time limit"}.get(state, state.lower())
        limits = {kv.get("mem_limit") for _, _, kv in runs if kv.get("mem_limit")}
        node = f" ({limits.pop()} node)" if state == "OUT_OF_MEMORY" and len(limits) == 1 else ""
        items = []
        for g, size, kv in sorted(runs, key=lambda r: r[1] or 0):
            m = re.match(r"Module (\d+), Step (\d+)", kv.get("last_step", ""))
            where = f" in M{m.group(1)}.S{m.group(2)}" if m else ""
            sz = f" ({size / scale:.1f} {unit})" if size else ""
            hours = float(kv.get("elapsed_s", 0) or 0) / 3600
            items.append(f"{g}{sz} after {hours:.1f} h{where}")
        out.append(f"{v} {what}{node}, so no step times: " + "; ".join(items) + ".")
    return " ".join(out)


def ribbon(ax, x0, y0a, y0b, x1, y1a, y1b, **kw):
    """Band from (x0, y0a..y0b) to (x1, y1a..y1b), horizontal tangents at both ends."""
    xm = (x0 + x1) / 2
    verts = [(x0, y0a), (xm, y0a), (xm, y1a), (x1, y1a), (x1, y1b), (xm, y1b), (xm, y0b), (x0, y0b), (x0, y0a)]
    codes = [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4, Path.LINETO,
             Path.CURVE4, Path.CURVE4, Path.CURVE4, Path.CLOSEPOLY]
    ax.add_patch(PathPatch(Path(verts, codes), lw=0, **kw))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("timing_dir")
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--sizes", help="genome_sizes.tsv: name<TAB>size in bp")
    src.add_argument("--genomes", help="genomes.tsv (name, fasta, species): sizes summed from the FASTA files")
    ap.add_argument("--threads", type=int, required=True)
    ap.add_argument("--out", default="timing_sankey.pdf")
    ap.add_argument("--note", default="", help="caption line printed above the figure (e.g. TEST DATA ...)")
    a = ap.parse_args()

    if a.sizes:
        sizes = {r[0]: int(r[1]) for r in csv.reader(open(a.sizes), delimiter="\t") if r and not r[0].startswith("#")}
    else:
        sizes = genome_sizes(a.genomes, os.path.splitext(a.out)[0] + ".sizes.tsv")
    data = load(a.timing_dir, sizes, a.threads)
    gb = max(sizes.values()) >= 1e8
    unit, scale = ("Gb", 1e9) if gb else ("Mb", 1e6)
    xmax = max(sizes.values()) / scale * 1.05

    failed = failures(a.timing_dir, sizes)
    marks = failure_marks(failed)
    walls = [w for v in data for k in data[v] for _, _, w, _ in data[v][k] if w > 0] + \
            [e for k in marks for _, _, e in marks[k]]
    ylo = 10 ** math.floor(math.log10(min(walls)))
    yhi = 10 ** math.ceil(math.log10(max(walls)))

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 6, "axes.linewidth": 0.5,
                         "xtick.major.width": 0.5, "ytick.major.width": 0.5,
                         "xtick.major.size": 2, "ytick.major.size": 2, "text.color": INK,
                         "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2})
    fig = plt.figure(figsize=(7.2, 8.6))
    # columns (figure fractions): sankey | v4-stage wall | v4-stage core use
    COL = {"sk": (0.02, 0.56), "w4": (0.575, 0.80), "u4": (0.855, 0.945)}
    TOP, BOT = 0.935, 0.045     # band the step rows fill

    def rows(n):
        h = (TOP - BOT) / n
        return [(TOP - (i + 1) * h, h) for i in range(n)]

    ylabels = {0.01: "10 ms", 1: "1 s", 60: "1 min", 3600: "1 h", 86400: "1 d"}
    yticks = [t for t in ylabels if ylo <= t <= yhi]

    def panel(col, y, h, series, kind, bottom=False):
        """series: [(pts, color)], pts = [(genome, size_bp, wall_s, core_use)]."""
        x0, x1 = COL[col]
        ax = fig.add_axes([x0, y + 0.14 * h, x1 - x0, 0.66 * h])
        if kind == "wall":
            ax.set_yscale("log"); ax.set_ylim(ylo, yhi)
            ax.set_yticks(yticks); ax.set_yticklabels([ylabels[t] for t in yticks])
            ax.minorticks_off()
            for t in yticks:
                ax.axhline(t, color=GRID, lw=0.5, zorder=0)
        else:
            ax.set_ylim(0, 105); ax.set_yticks([0, 50, 100])
            ax.axhline(50, color=GRID, lw=0.5, zorder=0)
        for pts, color in series:
            if kind == "wall":
                keep = [(s / scale, max(w, ylo), w <= ylo) for _, s, w, _ in pts]
            else:
                keep = [(s / scale, 100 * u, False) for _, s, _, u in pts if u is not None]
            if keep:
                ax.plot([k[0] for k in keep], [k[1] for k in keep], color=color, lw=1, zorder=2)
                for x, yv, f in keep:
                    ax.plot(x, yv, "o", ms=2.6, mfc="white" if f else color, mec=color, mew=0.7, zorder=3)
        ax.set_xlim(0, xmax)
        for sp in ("top", "left"):
            ax.spines[sp].set_visible(False)
        ax.yaxis.tick_right()
        ax.tick_params(labelsize=5, pad=1)
        if not bottom:
            ax.set_xticklabels([])
        return ax

    # step rows; flanking panels on the v4 side only, x tick labels and titles on the bottom row
    r3, r4 = rows(len(V3_STEPS)), rows(len(V4_STAGES))
    for i, ((sid, _), (y, h)) in enumerate(zip(V4_STAGES, r4)):
        last = i == len(V4_STAGES) - 1
        series = [(data["v3"].get(sid, []), V3_COLOR), (data["v4"].get(sid, []), V4_COLOR)]
        aw = panel("w4", y, h, series, "wall", bottom=last)
        for v, size, e in marks.get(sid, []):
            aw.plot(size / scale, e, "x", ms=4, mew=1, color=V3_COLOR if v == "v3" else V4_COLOR, zorder=4)
        au = panel("u4", y, h, series, "use", bottom=last)
        v3w = {g: w for g, _, w, _ in data["v3"].get(sid, [])}
        sp = [v3w[g] / w for g, _, w, _ in data["v4"].get(sid, []) if g in v3w and w > 0.05 and v3w[g] > 0.05]
        if sp:
            lo, hi = min(sp), max(sp)
            txt = f"v4 {lo:.0f}\u00d7 faster" if round(lo) == round(hi) else f"v4 {lo:.0f}\u2013{hi:.0f}\u00d7 faster"
            aw.text(0.0, 1.03, txt, transform=aw.transAxes, ha="left", va="bottom", fontsize=5.5, color=INK2)
        if last:
            aw.set_xlabel(f"genome size ({unit})", labelpad=1)
            au.set_xlabel(f"({unit})", labelpad=1)

    # sankey
    sx0, sx1 = COL["sk"]
    sk = fig.add_axes([sx0, 0, sx1 - sx0, 1]); sk.set_xlim(0, 1); sk.set_ylim(0, 1); sk.axis("off")
    NODE_W = 0.018
    c3 = {sid: y + h / 2 for (sid, _), (y, h) in zip(V3_STEPS, r3)}
    c4 = {sid: y + h / 2 for (sid, _), (y, h) in zip(V4_STAGES, r4)}
    h3, h4 = r3[0][1], r4[0][1]
    band = 0.16 * h3          # uniform ribbon width (structure, not time)
    out_slots = {sid: [] for sid in c3}
    in_slots = {sid: [] for sid in c4}
    for s, targets in EDGES.items():
        for t in targets:
            if s in c3 and t in c4:
                out_slots[s].append(t); in_slots[t].append(s)
    for s in out_slots:
        out_slots[s].sort(key=lambda t: -c4[t])
    for t in in_slots:
        in_slots[t].sort(key=lambda s: -c3[s])

    def slot(center, k, n):
        top = center + band * n / 2
        return top - (k + 1) * band, top - k * band

    for s, targets in out_slots.items():
        for t in targets:
            a0, a1 = slot(c3[s], out_slots[s].index(t), len(out_slots[s]))
            b0, b1 = slot(c4[t], in_slots[t].index(s), len(in_slots[t]))
            ribbon(sk, NODE_W, a0, a1, 1 - NODE_W, b0, b1, color=RIBBON, alpha=0.55, zorder=1)
    LBL_BOX = dict(boxstyle="square,pad=0.15", fc="white", ec="none", alpha=0.9)   # labels stay legible over ribbons
    for (sid, name), (y, h) in zip(V3_STEPS, r3):
        n = max(1, len(out_slots[sid]))
        sk.add_patch(Rectangle((0, c3[sid] - band * n / 2), NODE_W, band * n, color=V3_COLOR, lw=0, zorder=2))
        sk.text(NODE_W + 0.012, c3[sid] + band * n / 2 + 0.002, name, ha="left", va="bottom", fontsize=6, zorder=3,
                bbox=LBL_BOX)
    for (sid, name), (y, h) in zip(V4_STAGES, r4):
        n = max(1, len(in_slots[sid]))
        sk.add_patch(Rectangle((1 - NODE_W, c4[sid] - band * n / 2), NODE_W, band * n, color=V4_COLOR, lw=0, zorder=2))
        sk.text(1 - NODE_W - 0.012, c4[sid] + band * n / 2 + 0.002, name, ha="right", va="bottom", fontsize=6,
                zorder=3, multialignment="right", bbox=LBL_BOX)

    # headers
    hy = TOP + 0.012
    for col, txt in (("w4", "wall time"), ("u4", "core use (%)")):
        x0, x1 = COL[col]
        fig.text((x0 + x1) / 2, hy, txt, ha="center", va="bottom", fontsize=6, color=INK2)
    # key for the panels: same colours as the step / stage columns
    lx = COL["w4"][0]
    for k, (txt, col) in enumerate((("v3 (linked steps summed)", V3_COLOR), ("v4", V4_COLOR))):
        yy = hy + 0.028 - k * 0.0
        xx = lx + k * 0.19
        fig.add_artist(plt.Line2D([xx, xx + 0.02], [yy + 0.004, yy + 0.004], color=col, lw=1, transform=fig.transFigure))
        fig.text(xx + 0.024, yy, txt, ha="left", va="bottom", fontsize=6, color=INK)
    if marks:
        yy = hy + 0.012
        fig.add_artist(plt.Line2D([lx + 0.01], [yy + 0.004], marker="x", ms=4, mew=1, color=V3_COLOR,
                                  transform=fig.transFigure))
        fig.text(lx + 0.024, yy, "v3 out of memory: elapsed time at failure", ha="left", va="bottom",
                 fontsize=6, color=INK)
    fig.text(sx0 + 0.005, hy, "TIR-Learner v3 steps", ha="left", va="bottom", fontsize=7, weight="bold", color=V3_COLOR)
    fig.text(sx1 - 0.005, hy, "TIR-Learner v4 stages", ha="right", va="bottom", fontsize=7, weight="bold", color=V4_COLOR)
    if failed:
        fig.text(0.5, 0.004, "Not finished: " + failure_text(failed, unit, scale), ha="center", va="bottom",
                 fontsize=6, color=INK2, wrap=True)
    if a.note:
        fig.text(0.5, 0.985, a.note, ha="center", va="top", fontsize=7, color="#c00000", weight="bold")
    fig.savefig(a.out, dpi=300)
    if a.out.endswith(".pdf"):
        fig.savefig(os.path.splitext(a.out)[0] + ".png", dpi=200)
    print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
