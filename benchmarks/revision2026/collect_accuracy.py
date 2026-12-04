"""Collect the rice accuracy reports (rice_eval) into one table.

Usage: python collect_accuracy.py $BENCH_ROOT/rice --out rice_accuracy.tsv [--category tir]
Per tool: lib-test.py's metrics for the category (default tir; MITE hits count as TIR),
plus the tool's runtime and peak RAM from rice_tools (time_v.txt) and its library size.
"""
import argparse
import os
import re

TOOLS = ["v2.5", "v3", "v4", "hite", "mitehunter", "mitetracker", "mitefinder"]
METRICS = ["sens", "spec", "accu", "prec", "FDR", "F1", "TP", "TN", "FP", "FN"]


def time_v(path):
    out = {"wall_h": None, "peak_gb": None}
    if not os.path.exists(path):
        return out
    for line in open(path):
        if "Elapsed (wall clock) time" in line:
            t = [float(x) for x in line.rsplit(" ", 1)[1].split(":")]
            out["wall_h"] = (t[0] * 3600 + t[1] * 60 + t[2] if len(t) == 3 else t[0] * 60 + t[1]) / 3600
        elif "Maximum resident set size" in line:
            out["peak_gb"] = int(line.split(":")[1]) / 1024 / 1024
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("rice_dir")
    ap.add_argument("--out", default="rice_accuracy.tsv")
    ap.add_argument("--category", default="tir")
    a = ap.parse_args()
    with open(a.out, "w") as f:
        f.write("\t".join(["tool", "library_seqs"] + METRICS + ["tool_wall_h", "tool_peak_gb"]) + "\n")
        for tool in TOOLS:
            d = os.path.join(a.rice_dir, tool)
            report = os.path.join(d, "eval", f"{tool}.out.repeatmasker.lib.report")
            if not os.path.exists(report):
                print(f"missing: {report}")
                continue
            row = None
            for line in open(report):
                if re.match(rf"{re.escape(tool)}\.out\.{a.category}\.lib\.report\t", line):
                    row = line.rstrip("\n").split("\t")[1:]
            lib = os.path.join(d, "library.fa")
            n = sum(1 for l in open(lib) if l.startswith(">")) if os.path.exists(lib) else "NA"
            tv = time_v(os.path.join(d, "time_v.txt"))
            fmt = lambda x: "NA" if x is None else f"{x:.2f}"
            f.write("\t".join([tool, str(n)] + (row or ["NA"] * len(METRICS))
                              + [fmt(tv["wall_h"]), fmt(tv["peak_gb"])]) + "\n")
    print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
