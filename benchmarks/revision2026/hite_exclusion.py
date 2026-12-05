"""HiTE's non-TIR repeats as an exclusion canvas for TIR-Learner v4's rice library (exploratory).

  0. ARRAY=7 BENCH_CONFIG=config.osc.sh bash submit.sh rice_tools   (HiTE with --te_type all; the benchmark's
       HiTE run is TIR-only and finds no other classes)
  1. python3 -I hite_exclusion.py prep $BENCH_ROOT/rice
       rice/hite_nontir/library.fa = HiTE's consensi (hite_all/hite_out/confident_TE.cons.fa) whose class is LTR,
       non-LTR or Helitron by lib-test.py's category patterns. Mask rice with it:
       EVAL_TOOLS=hite_nontir BENCH_CONFIG=config.osc.sh bash submit.sh rice_variants
  2. python3 -I hite_exclusion.py filter $BENCH_ROOT/rice <curated .out[.gz]>
       Per v4 library entry, the fraction of the bp it masks (v4/eval/v4.out) inside HiTE's non-TIR mask
       (hite_nontir/eval/hite_nontir.out); entries above the threshold are dropped:
         ex20 / ex50 / ex80   drop if >= 20 / 50 / 80 % of the entry's masked bp is HiTE non-TIR
       Writes rice/<variant>/library.fa, appends the variants to rice/variants.txt, and prints a diagnosis of
       v4's false-positive bp: the curated class under them (uses the reference, so diagnosis only) and how
       much of each the HiTE non-TIR mask covers (the most exclusion can remove).
"""
import bisect
import collections
import gzip
import os
import re
import sys

I = re.IGNORECASE
CAT = {  # lib-test.py's category_labels (EDTA), in its precedence for a single label
    "tir": re.compile("(?<!non)TIR|hAT|MULE|MLE|MuDR|Tourist|CACT|PILE|POLE|Stowaway|PIF|Harbinger|Tc1|En-Spm|EnSpm|"
                      "PiggyBac|Mirage|P-element|Transib|DTA|DTH|DTT|DTM|DTC|DTX|DTR|DTE|Merlin|DTP|DTB|polinton|MITE", I),
    "helitron": re.compile("Helitron|DHH|DHX", I),
    "ltr": re.compile("RLG|RLC|RLB|RLR|RLE|(?<!non)LTR|RLX|Gypsy|Copia", I),
    "nonltr": re.compile("SINE|LINE|Penelope|RIT|RIL|RST|RIX|RSX|nonLTR|YR", I),
}


def category(label):
    for c, rx in CAT.items():
        if rx.search(label):
            return c
    return "other"


def rm_hits(path):
    """(chrom, start, end, repeat name, class) per RepeatMasker .out line."""
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as f:
        for line in f:
            x = line.split()
            if len(x) > 10 and x[0].isdigit():
                yield x[4], int(x[5]), int(x[6]), x[9], x[10]


def merge(ivs):
    out = {}
    for chrom, iv in ivs.items():
        iv.sort()
        m = [list(iv[0])]
        for a, b in iv[1:]:
            if a <= m[-1][1] + 1:
                m[-1][1] = max(m[-1][1], b)
            else:
                m.append([a, b])
        out[chrom] = m
    return out


def overlap(regions, chrom, a, b):
    iv = regions.get(chrom, [])
    i = max(bisect.bisect_right(iv, [a, float("inf")]) - 1, 0)
    bp = 0
    while i < len(iv) and iv[i][0] <= b:
        lo, hi = max(a, iv[i][0]), min(b, iv[i][1])
        if hi >= lo:
            bp += hi - lo + 1
        i += 1
    return bp


def subtract(a_regions, b_regions):
    """a minus b, both merged."""
    out = {}
    for chrom, iv in a_regions.items():
        cuts = b_regions.get(chrom, [])
        res, j = [], 0
        for lo, hi in iv:
            while j < len(cuts) and cuts[j][1] < lo:
                j += 1
            k, cur = j, lo
            while k < len(cuts) and cuts[k][0] <= hi:
                if cuts[k][0] > cur:
                    res.append([cur, cuts[k][0] - 1])
                cur = max(cur, cuts[k][1] + 1)
                k += 1
            if cur <= hi:
                res.append([cur, hi])
        if res:
            out[chrom] = res
    return out


def size(regions):
    return sum(b - a + 1 for iv in regions.values() for a, b in iv)


def intersect_size(a_regions, b_regions):
    return sum(overlap(b_regions, c, a, b) for c, iv in a_regions.items() for a, b in iv)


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


def prep(rice):
    src = os.path.join(rice, "hite_all", "hite_out", "confident_TE.cons.fa")   # rice_tools ARRAY=7 (--te_type all)
    d = os.path.join(rice, "hite_nontir")
    os.makedirs(d, exist_ok=True)
    n = collections.Counter()
    with open(os.path.join(d, "library.fa"), "w") as out:
        for name, seq in fasta(src):
            cls = name.split("#", 1)[1] if "#" in name else ""
            c = category(cls)
            n[c] += 1
            if c in ("ltr", "nonltr", "helitron"):
                out.write(f">{name.split()[0]}\n{seq}\n")
    print(f"{src}: " + ", ".join(f"{k} {v}" for k, v in sorted(n.items())))
    print(f"wrote {d}/library.fa (ltr + nonltr + helitron: {n['ltr'] + n['nonltr'] + n['helitron']})")


def filt(rice, std_out):
    v4_out = os.path.join(rice, "v4", "eval", "v4.out")
    hn_out = os.path.join(rice, "hite_nontir", "eval", "hite_nontir.out")
    for p in (v4_out, hn_out, std_out):
        if not os.path.exists(p):
            sys.exit(f"missing {p}")

    hn = merge(_group((c, a, b) for c, a, b, _, _ in rm_hits(hn_out)))
    std = collections.defaultdict(lambda: collections.defaultdict(list))
    for c, a, b, _, cls in rm_hits(std_out):
        std[category(cls)][c].append((a, b))
    std = {k: merge(v) for k, v in std.items()}
    std_any = merge(_group((c, a, b) for k in std for c, iv in std[k].items() for a, b in iv))

    per_entry = collections.defaultdict(lambda: [0, 0])     # name -> [masked bp, bp in HiTE non-TIR]
    v4_iv = collections.defaultdict(list)
    for c, a, b, name, _ in rm_hits(v4_out):
        per_entry[name][0] += b - a + 1
        per_entry[name][1] += overlap(hn, c, a, b)
        v4_iv[c].append((a, b))
    v4m = merge(v4_iv)

    # diagnosis: v4's masked bp outside the curated TIR mask, by the curated class under it
    tir = std.get("tir", {})
    fp = subtract(v4m, tir)
    print(f"v4 masked {size(v4m) / 1e6:.1f} Mbp; in curated TIR {intersect_size(v4m, tir) / 1e6:.1f}; "
          f"outside (false positive) {size(fp) / 1e6:.1f}")
    print(f"HiTE non-TIR mask {size(hn) / 1e6:.1f} Mbp; it covers {intersect_size(v4m, hn) / 1e6:.1f} Mbp of v4's "
          f"mask, of which {intersect_size(subtract(v4m, fp), hn) / 1e6:.1f} Mbp is curated TIR (would be lost)")
    print("false-positive bp by curated class   Mbp   share  covered by HiTE non-TIR")
    rest = fp
    for k in ("ltr", "nonltr", "helitron", "other"):
        if k not in std:
            continue
        part = subtract(fp, subtract(fp, std[k]))         # fp inside class k
        rest = subtract(rest, std[k])
        print(f"  {k:33s} {size(part) / 1e6:6.1f}  {size(part) / max(size(fp), 1):5.1%}  "
              f"{intersect_size(part, hn) / max(size(part), 1):5.1%}")
    unann = subtract(rest, std_any)
    print(f"  {'not in the curated annotation':33s} {size(unann) / 1e6:6.1f}  {size(unann) / max(size(fp), 1):5.1%}  "
          f"{intersect_size(unann, hn) / max(size(unann), 1):5.1%}")

    lib = list(fasta(os.path.join(rice, "v4", "library.fa")))
    rules = {"ex20": 0.2, "ex50": 0.5, "ex80": 0.8}
    total_bp = sum(len(s) for _, s in lib)
    summ = open(os.path.join(rice, "variants_summary.tsv"), "a")
    for v, t in rules.items():
        kept = []
        for name, seq in lib:
            m, h = per_entry.get(name.split("#")[0], (0, 0))
            if not (m and h / m >= t):
                kept.append((name, seq))
        d = os.path.join(rice, v)
        os.makedirs(d, exist_ok=True)
        with open(os.path.join(d, "library.fa"), "w") as out:
            out.writelines(f">{n}\n{s}\n" for n, s in kept)
        bp = sum(len(s) for _, s in kept)
        summ.write(f"{v}\tdrop if >= {t:.0%} of masked bp is HiTE non-TIR\t{len(kept)}\t{len(kept) / len(lib):.3f}"
                   f"\t{bp}\t{bp / total_bp:.3f}\n")
        print(f"{v}: keeps {len(kept)} of {len(lib)} entries, {bp / total_bp:.1%} of library bp")
    summ.close()
    vf = os.path.join(rice, "variants.txt")
    have = open(vf).read().split() if os.path.exists(vf) else []
    open(vf, "w").write(" ".join(have + [v for v in rules if v not in have]) + "\n")
    print(f"score with: EVAL_TOOLS=\"{' '.join(rules)}\" BENCH_CONFIG=config.osc.sh bash submit.sh rice_variants")


def _group(triples):
    g = collections.defaultdict(list)
    for c, a, b in triples:
        g[c].append((a, b))
    return g


def main():
    if len(sys.argv) >= 3 and sys.argv[1] == "prep":
        prep(sys.argv[2])
    elif len(sys.argv) >= 4 and sys.argv[1] == "filter":
        filt(sys.argv[2], sys.argv[3])
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
