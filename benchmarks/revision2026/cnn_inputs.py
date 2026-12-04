"""How much work reaches the CNN in v3 vs v4, per timing genome (explains the CNN-stage speedup).

    python3 -I cnn_inputs.py $BENCH_ROOT/timing [more timing dirs ...] > cnn_inputs.tsv

Per genome with both runs finished (<timing dir>/<genome>/{v3,v4}/):
  v3  CNN input: Keras' progress line in run.log ("<steps>/<steps> ... <s>s <ms>ms/step") gives the
      number of predict batches; v3 calls model.predict with Keras' default batch of 32, so candidates
      = 32 x (steps - 1) + 1 .. 32 x steps (printed as the upper bound, the range is under 32).
      The same line gives the model's own predict time; the rest of M4.S7 is encoding and
      post-processing (row-wise pandas apply).
  v4  CNN input: records in result/TIR-Learner-Result/{GRF,TIRVish}_json.txt.gz (what passed the
      per-chunk filters) and CNN passers in post_CNN_{GRF,TIRVish}_json.txt.gz.
  Times from stage_timings.tsv: v3 M4.S7 (CNN prediction) and v4 CNN (whole stage).
"""
import csv
import gzip
import json
import os
import re
import sys

V3_BATCH = 32
STEPS = re.compile(r"\b(\d+)/(\d+)\b")
TIME = re.compile(r"(\d+)s\s+(\d+)(ms|us)/step")      # Keras 2 and 3: "... 119s 2ms/step"


def keras_line(log):
    """Last completed Keras progress line in a v3 run.log -> (steps, predict_s) or (None, None)."""
    if not os.path.exists(log):
        return None, None
    text = open(log, errors="replace").read().replace("\r", "\n")
    best = (None, None)
    for line in text.split("\n"):
        if "/step" not in line:
            continue
        m, t = STEPS.search(line), TIME.search(line)
        if m and m.group(1) == m.group(2):
            best = (int(m.group(2)), int(t.group(1)) if t else None)
    return best


def v4_records(path):
    if not os.path.exists(path):
        return None
    d = json.load(gzip.open(path, "rt"))
    return sum(len(b["seq_start_incl_tsd"]) for seqids in d.values() for b in seqids.values())


def stage_wall(path, stage):
    if not os.path.exists(path):
        return None
    for r in csv.DictReader(open(path), delimiter="\t"):
        if r["stage_id"] == stage:
            return float(r["wall_s"])
    return None


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    cols = ["genome", "v3_cnn_input_max", "v4_cnn_input", "v3_over_v4", "v4_cnn_pass",
            "v3_S7_wall_s", "v3_keras_predict_s", "v4_CNN_wall_s", "S7_speedup", "speedup_per_candidate"]
    print("\t".join(cols))
    for tdir in sys.argv[1:]:
        for g in sorted(os.listdir(tdir)):
            v3, v4 = os.path.join(tdir, g, "v3"), os.path.join(tdir, g, "v4")
            if not (os.path.exists(os.path.join(v3, "stage_timings.tsv")) and os.path.exists(os.path.join(v4, "stage_timings.tsv"))):
                continue
            steps, predict_s = keras_line(os.path.join(v3, "run.log"))
            n3 = steps * V3_BATCH if steps else None
            res = os.path.join(v4, "result", "TIR-Learner-Result")
            pre = [v4_records(os.path.join(res, f)) for f in ("GRF_json.txt.gz", "TIRVish_json.txt.gz")]
            post = [v4_records(os.path.join(res, f)) for f in ("post_CNN_GRF_json.txt.gz", "post_CNN_TIRVish_json.txt.gz")]
            n4 = sum(pre) if None not in pre else None
            p4 = sum(post) if None not in post else None
            s7 = stage_wall(os.path.join(v3, "stage_timings.tsv"), "M4.S7")
            c4 = stage_wall(os.path.join(v4, "stage_timings.tsv"), "CNN")
            ratio = n3 / n4 if n3 and n4 else None
            sp = s7 / c4 if s7 and c4 else None
            row = [g, n3, n4, ratio, p4, s7, predict_s, c4, sp, sp / ratio if sp and ratio else None]
            print("\t".join("NA" if x is None else (f"{x:.2f}" if isinstance(x, float) else str(x)) for x in row))


if __name__ == "__main__":
    main()
