"""Count TIR candidates per genome in TIR-Learner v4 output archives (repeat content vs runtime, R1).

Streams tar archives (nothing is unpacked to disk) and reads, per genome, from TIR-Learner-Result/:
  GRF_json.txt.gz, TIRVish_json.txt.gz            candidates that reached the CNN
                                                   (search hits passing v4's per-chunk filters)
  post_CNN_GRF_json.txt.gz, post_CNN_TIRVish_json.txt.gz   CNN passers, and those kept after overlaps

    python -I count_candidates.py tirlearner_vgp.tar.gz > vgp_candidates.tsv
    cat tirlearner_vgp.tar.gz.part? | pigz -dc | python -I count_candidates.py - > vgp_candidates.tsv
('-' reads an uncompressed tar stream from stdin; use it for split archives and for pigz speed.)

Output, one row per genome directory: genome, run_dir, then for grf and tirvish: candidates,
candidate_bp, cnn_pass, kept (after overlap removal). Candidate bp = sum of element spans incl. TSDs.
"""
import gzip
import io
import json
import sys
import tarfile

FILES = {"GRF_json.txt.gz": ("grf", "pre"), "TIRVish_json.txt.gz": ("tirvish", "pre"),
         "post_CNN_GRF_json.txt.gz": ("grf", "post"), "post_CNN_TIRVish_json.txt.gz": ("tirvish", "post")}
COLS = ["grf_candidates", "grf_candidate_bp", "grf_cnn_pass", "grf_kept",
        "tirvish_candidates", "tirvish_candidate_bp", "tirvish_cnn_pass", "tirvish_kept"]


def count(blob, stage):
    d = json.load(io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(blob)), encoding="ascii"))
    n = bp = kept = 0
    for seqids in d.values():
        for b in seqids.values():
            starts, stops = b["seq_start_incl_tsd"], b["seq_stop_incl_tsd"]
            n += len(starts)
            if stage == "pre":
                bp += sum(e - s + 1 for s, e in zip(starts, stops))
            else:
                kept += sum(b.get("sequence_kept_after_overlaps", []))
    return n, bp, kept


def scan(tf, rows):
    for m in tf:
        if not m.isfile():
            continue
        parts = m.name.strip("./").split("/")
        if len(parts) < 3 or parts[-2] != "TIR-Learner-Result" or parts[-1] not in FILES:
            continue
        tool, stage = FILES[parts[-1]]
        genome, run_dir = parts[-3], "/".join(parts[:-3])
        n, bp, kept = count(tf.extractfile(m).read(), stage)
        r = rows.setdefault((genome, run_dir), {})
        if stage == "pre":
            r[f"{tool}_candidates"], r[f"{tool}_candidate_bp"] = n, bp
        else:
            r[f"{tool}_cnn_pass"], r[f"{tool}_kept"] = n, kept
        print(f"{genome}\t{parts[-1]}\t{n}", file=sys.stderr, flush=True)


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    rows = {}
    for a in sys.argv[1:]:
        if a == "-":
            with tarfile.open(fileobj=sys.stdin.buffer, mode="r|") as tf:
                scan(tf, rows)
        else:
            with tarfile.open(a, mode="r|gz") as tf:
                scan(tf, rows)
    print("\t".join(["genome", "run_dir"] + COLS))
    for (genome, run_dir), r in sorted(rows.items()):
        print("\t".join([genome, run_dir] + [str(r.get(c, "NA")) for c in COLS]))


if __name__ == "__main__":
    main()
