"""Count TIR-Learner calls per superfamily in a FinalAnn GFF3 (column 3 = DTA, DTC, ...).
Usage: python tally_superfamilies.py TIR-Learner_FinalAnn.gff3 --label fugu_head
Prints TSV: label, superfamily, count, total_bp
"""
import argparse
from collections import defaultdict

ap = argparse.ArgumentParser()
ap.add_argument("gff3")
ap.add_argument("--label", required=True)
a = ap.parse_args()

count, bp = defaultdict(int), defaultdict(int)
with open(a.gff3) as f:
    for line in f:
        if line.startswith("#") or not line.strip():
            continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 5:
            continue
        fam = cols[2]
        count[fam] += 1
        bp[fam] += int(cols[4]) - int(cols[3]) + 1
print("label\tsuperfamily\tcount\ttotal_bp")
for fam in sorted(count):
    print(f"{a.label}\t{fam}\t{count[fam]}\t{bp[fam]}")
print(f"{a.label}\tALL\t{sum(count.values())}\t{sum(bp.values())}")
