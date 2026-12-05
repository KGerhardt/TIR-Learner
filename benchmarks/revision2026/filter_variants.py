"""Filtered TIR-Learner v4 rice libraries, to test whether repeat evidence restores precision (exploratory).

    python3 -I filter_variants.py $BENCH_ROOT/rice

Reads, under the rice directory:
  v4/**/TIR-Learner_FinalAnn_filter.fa   the elements behind v4's scored library (library.fa is the same
                                         sequences in the same order, relabelled v4_<n>#DNA/<superfamily>)
  hite/hite_out/longest_repeats_0.fa     HiTE's FMEA repeats; headers are <chr>:<start>-<end>
  v4/eval/v4.out                         v4's own masking run: genome hits per library entry
Writes, per variant, <rice>/<variant>/library.fa (a subset of v4's library.fa, labels unchanged) and
  <rice>/variants.txt          the variant names, for  EVAL_TOOLS=... submit.sh rice_variants
  <rice>/variants_summary.tsv  per variant: elements kept, bp kept, and the rule
Variants:
  fmea_any / fmea50 / fmea80 / fmea100   element covered by merged FMEA regions: >0, >=50 %, >=80 %, 100 %
  cn2 / cn3 / cn5 / cn10                 HiTE-free baseline: the entry masks >= k loci in v4's own run
                                         (its own locus included; RepeatMasker fragments count separately)
"""
import collections
import glob
import os
import re
import sys

TL = re.compile(r"^TIR-Learner_(.+)_(\d+)_(\d+)_(?:DT[A-Z]|NonTIR)_")
FMEA = re.compile(r"^(.+):(\d+)-(\d+)$")


def fasta(path):
    name, seq = None, []
    for line in open(path):
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(seq)
            name, seq = line[1:].strip(), []
        else:
            seq.append(line.strip())
    if name is not None:
        yield name, "".join(seq)


def merged_regions(path):
    raw = collections.defaultdict(list)
    for line in open(path):
        if line.startswith(">"):
            m = FMEA.match(line[1:].split()[0])
            if m:
                a, b = int(m.group(2)), int(m.group(3))
                raw[m.group(1)].append((min(a, b), max(a, b)))
    out = {}
    for chrom, iv in raw.items():
        iv.sort()
        merged = [list(iv[0])]
        for a, b in iv[1:]:
            if a <= merged[-1][1] + 1:
                merged[-1][1] = max(merged[-1][1], b)
            else:
                merged.append([a, b])
        out[chrom] = merged
    return out


def covered(regions, chrom, a, b):
    """bp of [a, b] inside the merged regions of chrom (linear scan from a bisect start)."""
    import bisect
    iv = regions.get(chrom, [])
    i = max(bisect.bisect_right(iv, [a, float("inf")]) - 1, 0)
    bp = 0
    while i < len(iv) and iv[i][0] <= b:
        lo, hi = max(a, iv[i][0]), min(b, iv[i][1])
        if hi >= lo:
            bp += hi - lo + 1
        i += 1
    return bp


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    rice = sys.argv[1]
    src = sorted(glob.glob(os.path.join(rice, "v4", "**", "TIR-Learner_FinalAnn_filter.fa"), recursive=True))
    if not src:
        sys.exit(f"no TIR-Learner_FinalAnn_filter.fa under {rice}/v4")
    lib = list(fasta(os.path.join(rice, "v4", "library.fa")))
    elems = list(fasta(src[0]))
    if len(lib) != len(elems) or any(len(s1) != len(s2) for (_, s1), (_, s2) in zip(lib, elems)):
        sys.exit(f"{src[0]} and v4/library.fa do not line up ({len(elems)} vs {len(lib)} sequences)")
    regions = merged_regions(os.path.join(rice, "hite", "hite_out", "longest_repeats_0.fa"))

    hits = collections.Counter()
    for line in open(os.path.join(rice, "v4", "eval", "v4.out")):
        f = line.split()
        if len(f) > 9 and f[0].isdigit():
            hits[f[9]] += 1

    frac, copies = [], []
    for (lname, _), (ename, seq) in zip(lib, elems):
        m = TL.match(ename)
        if not m:
            sys.exit(f"cannot read coordinates from {ename[:80]}")
        chrom, a, b = m.group(1), int(m.group(2)), int(m.group(3))
        frac.append(covered(regions, chrom, a, b) / (b - a + 1))
        copies.append(hits.get(lname.split("#")[0], 0))

    rules = {
        "fmea_any": ("FMEA coverage > 0", lambda i: frac[i] > 0),
        "fmea50": ("FMEA coverage >= 50%", lambda i: frac[i] >= 0.5),
        "fmea80": ("FMEA coverage >= 80%", lambda i: frac[i] >= 0.8),
        "fmea100": ("FMEA coverage = 100%", lambda i: frac[i] >= 1.0),
        "cn2": ("masks >= 2 loci", lambda i: copies[i] >= 2),
        "cn3": ("masks >= 3 loci", lambda i: copies[i] >= 3),
        "cn5": ("masks >= 5 loci", lambda i: copies[i] >= 5),
        "cn10": ("masks >= 10 loci", lambda i: copies[i] >= 10),
    }
    total_bp = sum(len(s) for _, s in lib)
    with open(os.path.join(rice, "variants_summary.tsv"), "w") as summ:
        summ.write("variant\trule\telements\telements_frac\tlibrary_bp\tlibrary_bp_frac\n")
        summ.write(f"v4\tunfiltered\t{len(lib)}\t1.000\t{total_bp}\t1.000\n")
        for name, (rule, keep) in rules.items():
            kept = [i for i in range(len(lib)) if keep(i)]
            d = os.path.join(rice, name)
            os.makedirs(d, exist_ok=True)
            with open(os.path.join(d, "library.fa"), "w") as out:
                for i in kept:
                    out.write(f">{lib[i][0]}\n{lib[i][1]}\n")
            bp = sum(len(lib[i][1]) for i in kept)
            summ.write(f"{name}\t{rule}\t{len(kept)}\t{len(kept) / len(lib):.3f}\t{bp}\t{bp / total_bp:.3f}\n")
    vf = os.path.join(rice, "variants.txt")              # keep variants other scripts added (hite_exclusion.py)
    have = open(vf).read().split() if os.path.exists(vf) else []
    open(vf, "w").write(" ".join(list(rules) + [v for v in have if v not in rules]) + "\n")
    print(open(os.path.join(rice, "variants_summary.tsv")).read(), end="")
    print(f"FMEA: {sum(len(v) for v in regions.values())} merged regions, "
          f"{sum(b - a + 1 for v in regions.values() for a, b in v) / 1e6:.1f} Mbp")


if __name__ == "__main__":
    main()
