"""Stage-wise timing for TIR-Learner v3 and v4 (manuscript revision benchmarking).

Records, for each pipeline step:
  wall_s          elapsed wall-clock seconds
  cpu_main_s      CPU seconds (user + system) used by the main process itself
                  (includes in-process threads, e.g. TensorFlow during CNN prediction)
  cpu_children_s  CPU seconds used by child processes that finished and were waited
                  for during the step: multiprocessing pool workers, GRF, TIRvish and
                  BLAST subprocesses, and anything those launched themselves
  cpu_total_s     cpu_main_s + cpu_children_s

Results go to stage_timings.tsv in the output directory. Checkpoint saving
between steps is timed separately as "checkpoint I/O", so step times hold only
the step's own work.
"""
import os
import resource
import time

STEP_LABELS = {
    (1, 1): "M1 homology: BLAST reference library against genome",
    (1, 2): "M1 homology: select 100% coverage hits",
    (1, 3): "M1 homology: get candidate FASTA sequences",
    (1, 4): "M1 homology: check TIR and TSD",
    (1, 5): "M1 homology: save module result",
    (2, 1): "M2 de novo+homology: run TIRvish",
    (2, 2): "M2 de novo+homology: process TIRvish results",
    (2, 3): "M2 de novo+homology: run GRF",
    (2, 4): "M2 de novo+homology: process GRF results",
    (2, 5): "M2 de novo+homology: combine TIRvish and GRF results",
    (2, 6): "M2 de novo+homology: BLAST candidates against reference library",
    (2, 7): "M2 de novo+homology: select 80% similar hits",
    (2, 8): "M2 de novo+homology: get FASTA sequences",
    (2, 9): "M2 de novo+homology: check TIR and TSD",
    (2, 10): "M2 de novo+homology: save module result",
    (3, 1): "M3 CNN: prepare data",
    (3, 2): "M3 CNN: CNN prediction",
    (3, 3): "M3 CNN: get FASTA sequences",
    (3, 4): "M3 CNN: check TIR and TSD",
    (3, 5): "M3 CNN: save module result",
    (4, 1): "M4 de novo: run TIRvish",
    (4, 2): "M4 de novo: process TIRvish results",
    (4, 3): "M4 de novo: run GRF",
    (4, 4): "M4 de novo: process GRF results",
    (4, 5): "M4 de novo: combine TIRvish and GRF results",
    (4, 6): "M4 de novo: prepare data",
    (4, 7): "M4 de novo: CNN prediction",
    (4, 8): "M4 de novo: get FASTA sequences",
    (4, 9): "M4 de novo: check TIR and TSD",
    (4, 10): "M4 de novo: save module result",
}

COLUMNS = ["stage_id", "stage", "v3_steps", "wall_s", "cpu_main_s", "cpu_children_s", "cpu_total_s"]


def _snapshot():
    me = resource.getrusage(resource.RUSAGE_SELF)
    kids = resource.getrusage(resource.RUSAGE_CHILDREN)
    return (time.perf_counter(), me.ru_utime + me.ru_stime, kids.ru_utime + kids.ru_stime)


class StageTimer:
    """enabled=False makes every method a no-op, so production runs pay nothing."""
    def __init__(self, enabled=True):
        self.enabled = enabled
        self.rows = []
        self._open = None       # (stage_id, label, snapshot)
        self._checkpoint = [0.0, 0.0, 0.0]
        self._run_start = _snapshot()

    def start(self, stage_id, label, v3_steps=None):
        """v3_steps: which v3 steps this stage covers (defaults to stage_id, i.e. itself)."""
        if not self.enabled:
            return
        self.stop()             # close anything still open
        self._open = (stage_id, label, v3_steps or stage_id, _snapshot())

    def stop(self, stage_id=None):
        if self._open is None or (stage_id is not None and self._open[0] != stage_id):
            return
        sid, label, v3_steps, (w0, m0, c0) = self._open
        w1, m1, c1 = _snapshot()
        self.rows.append([sid, label, v3_steps, w1 - w0, m1 - m0, c1 - c0, (m1 - m0) + (c1 - c0)])
        self._open = None

    def start_step(self, progress):
        key = tuple(progress)
        self.start(f"M{key[0]}.S{key[1]}", STEP_LABELS.get(key, f"Module {key[0]}, Step {key[1]}"))

    def stop_step(self, progress):
        key = tuple(progress)
        self.stop(f"M{key[0]}.S{key[1]}")

    def time_checkpoint(self, func, *args, **kwargs):
        if not self.enabled:
            return func(*args, **kwargs)
        w0, m0, c0 = _snapshot()
        try:
            return func(*args, **kwargs)
        finally:
            w1, m1, c1 = _snapshot()
            self._checkpoint[0] += w1 - w0
            self._checkpoint[1] += m1 - m0
            self._checkpoint[2] += c1 - c0

    def write(self, output_dir, version="v3"):
        if not self.enabled:
            return None
        self.stop()
        w0, m0, c0 = self._run_start
        w1, m1, c1 = _snapshot()
        rows = list(self.rows)
        cw, cm, cc = self._checkpoint
        rows.append(["CKPT", "checkpoint I/O (all steps)", "CKPT", cw, cm, cc, cm + cc])
        rows.append(["TOTAL", "whole run (from timer start)", "TOTAL", w1 - w0, m1 - m0, c1 - c0,
                     (m1 - m0) + (c1 - c0)])
        path = os.path.join(output_dir, "stage_timings.tsv")
        with open(path, "w") as f:
            f.write("version\t" + "\t".join(COLUMNS) + "\n")
            for r in rows:
                f.write("\t".join([version, r[0], r[1], r[2]] + [f"{x:.3f}" for x in r[3:]]) + "\n")
        print(f"Stage timings written to {path}")
        return path
