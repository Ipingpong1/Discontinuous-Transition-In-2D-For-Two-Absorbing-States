"""Bulk lifetimes of the active phase inside q_s < q < q* at p = alpha = 1/2.

Local workstation driver (2026-11-13).  Random density-1/2 starts, same flags as
the E13_bulk05 survey (--every 500 --ppd 20 --stop-absorbed), dnsim v1.3.

A run is stopped early once its recorded interface density has fallen below
RHO_STOP at t >= 1000: by then the half-density event (rho < 0.145) used in the
paper has been recorded, and the slow coarsening that follows is not needed.
Every early stop is written to status.tsv, so it can be told apart from a run
that reached T.

Usage:  python3 run_window.py [--jobs 16] [--dry] [--resume]

--resume continues an interrupted series: tasks already listed in status.tsv
are skipped, simulator processes still running are adopted and monitored, and
any other task is run again from the start (same seed, identical trajectory).
"""
import argparse
import os
import signal
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DNSIM = HERE.parents[1] / "dnsim"
OUT = HERE / "out"
RHO_STOP = 0.10
T_MIN = 1000
SEED_ROOT = 2026111301          # numpy SeedSequence entropy for this series
QS = ["0.04560", "0.04570", "0.04578", "0.04586"]
PLAN = [(1024, 2_000_000, 8), (512, 2_000_000, 8)]   # (L, T, runs per q)


def tasks():
    seeds = np.random.SeedSequence(SEED_ROOT).generate_state(len(PLAN) * len(QS) * 64, dtype=np.uint64)
    k = 0
    out = []
    for L, T, n in PLAN:
        for q in QS:
            for s in range(1, n + 1):
                seed = int(seeds[k] % (10 ** 12)) + 10 ** 11
                k += 1
                name = f"p0.5_a0.5_j2_q{q}_L{L}_s{s}"
                args = ["--rule", "B3678/S34678", "--alpha", "0.5", "--voter", "0.5",
                        "--jflip", f"2:{q}", "--L", str(L), "--T", str(T), "--every", "500",
                        "--ppd", "20", "--stop-absorbed", "--seed", str(seed),
                        "--out", str(OUT / f"{name}.txt")]
                out.append(dict(name=name, L=L, q=q, T=T, seed=seed, args=args))
    return out


def last_record(path):
    try:
        with open(path, "rb") as f:
            f.seek(0, os.SEEK_END)
            size = f.tell()
            f.seek(max(0, size - 400))
            lines = [x for x in f.read().decode(errors="ignore").splitlines() if x and not x.startswith("#")]
        if not lines:
            return None
        cols = lines[-1].split()
        return float(cols[0]), float(cols[2])
    except (OSError, ValueError, IndexError):
        return None


class Adopted:
    """A simulator process started by an earlier driver, followed by pid."""

    def __init__(self, pid):
        self.pid = pid

    def poll(self):
        try:
            os.kill(self.pid, 0)
            return None
        except OSError:
            return 0

    def send_signal(self, sig):
        os.kill(self.pid, sig)

    def wait(self):
        while self.poll() is None:
            time.sleep(0.2)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=16)
    ap.add_argument("--dry", action="store_true")
    ap.add_argument("--resume", action="store_true")
    a = ap.parse_args()
    todo = tasks()
    OUT.mkdir(exist_ok=True)
    with open(HERE / "manifest.tsv", "w") as f:
        f.write("name\tL\tq\tT\tseed\targs\n")
        for t in todo:
            f.write(f"{t['name']}\t{t['L']}\t{t['q']}\t{t['T']}\t{t['seed']}\t{' '.join(t['args'])}\n")
    if a.dry:
        print(len(todo), "tasks")
        return
    env = dict(os.environ, OMP_NUM_THREADS="1")
    running, start = {}, time.time()
    queue = list(todo)
    if a.resume and (HERE / "status.tsv").exists():
        finished = {line.split("\t")[0] for line in open(HERE / "status.tsv")}
        queue = [t for t in queue if t["name"] not in finished]
        for t in list(queue):
            found = subprocess.run(["pgrep", "-f", f"{t['name']}.txt"], capture_output=True, text=True).stdout.split()
            if found:
                running[t["name"]] = (Adopted(int(found[0])), t, time.time())
                queue.remove(t)
        status = open(HERE / "status.tsv", "a")
    else:
        status = open(HERE / "status.tsv", "w")
        status.write("name\toutcome\tt_last\trho_last\twall_s\n")
    while queue or running:
        while queue and len(running) < a.jobs:
            t = queue.pop(0)
            proc = subprocess.Popen(["nice", "-n", "10", str(DNSIM)] + t["args"], env=env,
                                    stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            running[t["name"]] = (proc, t, time.time())
        time.sleep(10)
        for name in list(running):
            proc, t, t0 = running[name]
            rec = last_record(OUT / f"{name}.txt")
            code = proc.poll()
            outcome = None
            if code is not None:
                outcome = "finished" if code == 0 else f"exit{code}"
            elif rec and rec[0] >= T_MIN and rec[1] < RHO_STOP:
                proc.send_signal(signal.SIGTERM)
                proc.wait()
                outcome = "stopped_after_decay"
            if outcome:
                rec = last_record(OUT / f"{name}.txt") or (float("nan"), float("nan"))
                status.write(f"{name}\t{outcome}\t{rec[0]:.0f}\t{rec[1]:.6f}\t{time.time() - t0:.0f}\n")
                status.flush()
                del running[name]
                print(f"[{time.time() - start:7.0f}s] {name}: {outcome} at t={rec[0]:.0f} rho={rec[1]:.4f} "
                      f"({len(queue)} queued, {len(running)} running)", flush=True)
    status.close()
    print(f"ALL DONE in {time.time() - start:.0f} s", flush=True)


if __name__ == "__main__":
    sys.exit(main())
