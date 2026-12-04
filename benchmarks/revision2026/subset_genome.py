"""Seeded random subset of whole sequences from a FASTA, up to a target size (shrimp timing sets, Fig 2A).

    python -I subset_genome.py genome.fa 312000000 2026 > subset.fa

Sequences are drawn without replacement in a random order fixed by the seed and added until the
total reaches the target (so it overshoots by at most one sequence). They are written in their
original order, unchanged. The chosen IDs and the total go to stderr.
"""
import random
import sys


def records(path):
    name, chunks = None, []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    yield name, chunks
                name, chunks = line, []
            else:
                chunks.append(line)
    if name is not None:
        yield name, chunks


def main():
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    path, target, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    lengths = [(h.split()[0][1:], sum(len(c.strip()) for c in ch)) for h, ch in records(path)]
    order = list(range(len(lengths)))
    random.Random(seed).shuffle(order)
    keep, total = set(), 0
    for i in order:
        if total >= target:
            break
        keep.add(i); total += lengths[i][1]
    out = sys.stdout
    for i, (h, ch) in enumerate(records(path)):
        if i in keep:
            out.write(h); out.writelines(ch)
    print(f"{len(keep)} of {len(lengths)} sequences, {total} bp (target {target}, seed {seed})", file=sys.stderr)


if __name__ == "__main__":
    main()
