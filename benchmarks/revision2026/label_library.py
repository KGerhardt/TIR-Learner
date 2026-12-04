"""Relabel a tool's output FASTA so RepeatMasker records a TIR class for each hit.

RepeatMasker/MaskerAide take the class/family for the .out file from the text after '#' in
library headers, and EDTA's lib-test.py counts as TIR the hits whose class matches
DTA/DTC/DTH/DTM/DTT/..., TIR or MITE. Formats:
  tirlearner    superfamily code from the TIR-Learner header (_DTM_ etc.) -> #DNA/DTM
  mite          tools that do not classify (MITE-Hunter, MITE-Tracker, miteFinder) -> #MITE
  keep_or_mite  keep an existing '#class' (HiTE), otherwise #MITE
Usage: python label_library.py in.fa out.fa --format FMT --prefix TOOL
"""
import argparse
import re

TL_FAMILY = re.compile(r"(?:^|[_|#/])(DT[ACHMTEXRPB]|NonTIR)(?:[_|]|$)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("infile")
    ap.add_argument("outfile")
    ap.add_argument("--format", required=True, choices=["tirlearner", "mite", "keep_or_mite"])
    ap.add_argument("--prefix", required=True)
    a = ap.parse_args()

    n, counts = 0, {}
    with open(a.infile) as f, open(a.outfile, "w") as out:
        for line in f:
            if not line.startswith(">"):
                out.write(line.upper() if not line.isspace() else line)
                continue
            n += 1
            header = line[1:].strip().split()[0]
            if a.format == "tirlearner":
                m = TL_FAMILY.search(header)
                fam = m.group(1) if m else "DTX"
                cls = "Unknown" if fam == "NonTIR" else f"DNA/{fam}"
            elif a.format == "keep_or_mite" and "#" in header:
                cls = header.split("#", 1)[1]
            else:
                cls = "MITE"
            counts[cls] = counts.get(cls, 0) + 1
            out.write(f">{a.prefix}_{n}#{cls}\n")
    print(f"{a.outfile}: {n} sequences; classes: " +
          ", ".join(f"{k}={v}" for k, v in sorted(counts.items())))


if __name__ == "__main__":
    main()
