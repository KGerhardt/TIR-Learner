"""Collect stage_timings.tsv files from the Anvil timing runs into three tables.

Usage: python collect_timings.py $BENCH_ROOT/timing --threads 48 --out timing_summary
Writes:
  <out>_stages.tsv   every stage row from every run (genome, version, stage, wall, CPU ...)
  <out>_grouped.tsv  v3 steps summed into v4's stages, side by side per genome
  <out>_overall.tsv  per genome: wall/CPU totals, peak RAM, speedup and its split into
                     CPU reduction x utilisation gain, where
                     utilisation = total CPU seconds / (wall seconds x threads)
                     speedup = (v3 wall / v4 wall) = (v3 CPU / v4 CPU) x (v4 util / v3 util)
"""
import argparse
import csv
import os
import re
from collections import defaultdict

GROUP_ORDER = ["PRE", "TIRVISH", "GRF", "BLAST.GENOME", "BLAST.DENOVO", "CNN", "OUTPUT"]


def v3_group(stage_id):
    """Which v4 stage a v3 step belongs to (mapping documented in the change log)."""
    if stage_id == "PRE":
        return "PRE"
    if stage_id in ("POST", "CKPT"):
        return "OUTPUT"
    m = re.match(r"M(\d)\.S(\d+)$", stage_id)
    if not m:
        return None
    mod, step = int(m.group(1)), int(m.group(2))
    if mod == 1:
        return "BLAST.GENOME"
    if mod == 3:
        return "CNN"
    if mod in (2, 4) and step in (1, 2):
        return "TIRVISH"
    if mod in (2, 4) and step in (3, 4):
        return "GRF"
    if mod == 2:
        return "BLAST.DENOVO"          # M2 S5-S10
    return "CNN"                       # M4 S5-S10


def peak_rss_gb(time_v):
    if not os.path.exists(time_v):
        return None
    for line in open(time_v):
        if "Maximum resident set size" in line:
            return int(line.split(":")[1]) / 1024 / 1024
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("timing_dir")
    ap.add_argument("--threads", type=int, required=True)
    ap.add_argument("--out", default="timing_summary")
    a = ap.parse_args()

    rows, grouped, overall = [], defaultdict(lambda: defaultdict(float)), {}
    for genome in sorted(os.listdir(a.timing_dir)):
        for version in ("v3", "v4"):
            d = os.path.join(a.timing_dir, genome, version)
            tsv = os.path.join(d, "stage_timings.tsv")
            if not os.path.exists(tsv):
                print(f"missing: {tsv}")
                continue
            for r in csv.DictReader(open(tsv), delimiter="\t"):
                r["genome"] = genome
                rows.append(r)
                sid = r["stage_id"]
                if sid == "TOTAL":
                    overall[(genome, version)] = {
                        "wall": float(r["wall_s"]), "cpu": float(r["cpu_total_s"]),
                        "rss": peak_rss_gb(os.path.join(d, "time_v.txt"))}
                    continue
                grp = v3_group(sid) if version == "v3" else sid
                if grp:
                    grouped[(genome, grp)][f"{version}_wall"] += float(r["wall_s"])
                    grouped[(genome, grp)][f"{version}_cpu"] += float(r["cpu_total_s"])

    with open(f"{a.out}_stages.tsv", "w") as f:
        cols = ["genome", "version", "stage_id", "stage", "v3_steps", "wall_s", "cpu_main_s",
                "cpu_children_s", "cpu_total_s"]
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(str(r[c]) for c in cols) + "\n")

    with open(f"{a.out}_grouped.tsv", "w") as f:
        f.write("genome\tstage\tv3_wall_s\tv4_wall_s\tv3_cpu_s\tv4_cpu_s\tcpu_ratio_v3_over_v4\n")
        for genome in sorted({g for g, _ in grouped}):
            for grp in GROUP_ORDER:
                x = grouped.get((genome, grp))
                if not x:
                    continue
                ratio = x["v3_cpu"] / x["v4_cpu"] if x["v4_cpu"] > 0 else float("nan")
                f.write(f"{genome}\t{grp}\t{x['v3_wall']:.1f}\t{x['v4_wall']:.1f}\t"
                        f"{x['v3_cpu']:.1f}\t{x['v4_cpu']:.1f}\t{ratio:.2f}\n")

    with open(f"{a.out}_overall.tsv", "w") as f:
        f.write("genome\tv3_wall_s\tv4_wall_s\tv3_cpu_s\tv4_cpu_s\tv3_peak_gb\tv4_peak_gb\t"
                "v3_util\tv4_util\tspeedup\tcpu_reduction\tutil_gain\n")
        for genome in sorted({g for g, _ in overall}):
            v3, v4 = overall.get((genome, "v3")), overall.get((genome, "v4"))
            if not (v3 and v4):
                continue
            u3 = v3["cpu"] / (v3["wall"] * a.threads)
            u4 = v4["cpu"] / (v4["wall"] * a.threads)
            fmt = lambda x: "NA" if x is None else f"{x:.2f}"
            f.write(f"{genome}\t{v3['wall']:.1f}\t{v4['wall']:.1f}\t{v3['cpu']:.1f}\t{v4['cpu']:.1f}\t"
                    f"{fmt(v3['rss'])}\t{fmt(v4['rss'])}\t{u3:.3f}\t{u4:.3f}\t"
                    f"{v3['wall'] / v4['wall']:.2f}\t{v3['cpu'] / v4['cpu']:.2f}\t{u4 / u3:.2f}\n")
    print(f"wrote {a.out}_stages.tsv, {a.out}_grouped.tsv, {a.out}_overall.tsv")


if __name__ == "__main__":
    main()
