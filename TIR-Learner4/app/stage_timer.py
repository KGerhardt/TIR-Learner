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
