#!/usr/bin/env python3
"""Workstation queue of the seeded-droplet and quench runs (one GPU run at a time).

    python3 run_drop.py TASKS.tsv --stop-at HH:MM [--binary ../local/build/dnsim_gpu] [--rate 3e11]

TASKS.tsv (written by make_drop_tasks.py): name, q, L, src (checkpoint in ckpt/), T, snap_every,
seed, discs ("x,y,R,state;..." or "-" for none: a quench without seeded droplets).

For each task that is not complete:
  1. the discs are carved into the source checkpoint (carve.py) -> out/NAME.init.ckpt, time 0;
  2. dnsim_gpu runs from it at the task's q with its own seed (flip table of gpu/make_manifest.py),
     writing the time series, a checkpoint every 250000 steps and a snapshot every snap_every steps;
  3. the snapshots are reduced to block maps (blockmap.py, in the background) and deleted.
A task is complete when its time series ends in "# done" and NAME.blk.npz exists.  An interrupted
task resumes from its checkpoint.  No task is started that would end after --stop-at (estimated
from --rate site updates per second), and a running one is stopped at that time.
"""
import argparse
import datetime as dt
import os
import signal
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import carve  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("tasks", type=Path)
ap.add_argument("--stop-at", required=True, help="HH:MM today")
ap.add_argument("--binary", type=Path, default=HERE.parent / "local" / "build" / "dnsim_gpu")
ap.add_argument("--rate", type=float, default=2.9e11)
ap.add_argument("--block", type=int, default=16)
a = ap.parse_args()

hh, mm = (int(x) for x in a.stop_at.split(":"))
stop = dt.datetime.now().replace(hour=hh, minute=mm, second=0, microsecond=0)
out = HERE / "out"
out.mkdir(exist_ok=True)
child = None


def log(*x):
    print(time.strftime("%F %T"), *x, flush=True)


def on_signal(signum, frame):
    if child and child.poll() is None:
        child.terminate()
    log("stopped by signal")
    sys.exit(1)


signal.signal(signal.SIGTERM, on_signal)
signal.signal(signal.SIGINT, on_signal)


def ftab(q):
    R = {3, 6, 7, 8}
    w = [0.25 * (j in R) + 0.5 * j / 8 + (q if j == 2 else 0.0) for j in range(9)]
    return ",".join(f"{x:.9g}" for x in w) + ";" + ",".join(f"{x:.9g}" for x in reversed(w))


def is_done(name):
    p = out / f"{name}.txt"
    if not p.exists():
        return False
    with open(p, "rb") as f:
        f.seek(0, os.SEEK_END)
        f.seek(max(0, f.tell() - 400))
        return b"\n# done" in f.read()


def t_ckpt(name):
    p = out / f"{name}.ckpt"
    if not p.exists():
        return 0
    with open(p, "rb") as f:
        f.read(24)
        return int.from_bytes(f.read(8), "little")


reducers = []


def reap(wait=False):
    for name, p in list(reducers):
        if wait:
            p.wait()
        if p.poll() is not None:
            text = p.stdout.read().strip()
            log("reduce", text.splitlines()[-1] if text else name, f"rc={p.returncode}")
            if p.returncode == 0:
                (out / f"{name}.init.ckpt").unlink(missing_ok=True)
            reducers.remove((name, p))


tasks = []
with open(a.tasks) as f:
    next(f)
    for line in f:
        if line.strip() and not line.startswith("#"):
            tasks.append(line.rstrip("\n").split("\t"))
log(f"{len(tasks)} tasks, stop at {stop:%H:%M}, binary {a.binary}")

for name, q, L, src, T, snap_every, seed, discs in tasks:
    L, T, snap_every = int(L), int(T), int(snap_every)
    reap()
    blk = out / f"{name}.blk.npz"
    if is_done(name) and blk.exists():
        continue
    if not is_done(name):
        left = (T - t_ckpt(name)) * L * L / a.rate + 20
        if dt.datetime.now() + dt.timedelta(seconds=left) > stop:
            log(f"skip {name}: needs {left:.0f} s, would end after {stop:%H:%M}")
            continue
        init = out / f"{name}.init.ckpt"
        if not (out / f"{name}.ckpt").exists():
            magic, g, _ = carve.read(HERE / "ckpt" / src)
            if discs != "-":
                carve.carve(g, carve.parse_discs(discs))
            carve.write(init, magic, g, 0)
            del g
            (out / f"{name}.snap").unlink(missing_ok=True)
        cmd = [str(a.binary), "--rule", "B3678/S34678", "--ftab", ftab(float(q)), "--L", str(L), "--T", str(T),
               "--every", "5000", "--ppd", "5", "--seed", seed, "--out", f"{name}.txt",
               "--snap", f"{name}.snap", "--snap-every", str(snap_every),
               "--load", f"{name}.init.ckpt", "--ckpt", f"{name}.ckpt", "--ckpt-every", "250000", "--resume"]
        log("start", name)
        with open(out / f"{name}.log", "a") as lg:
            child = subprocess.Popen(cmd, cwd=out, stdout=lg, stderr=subprocess.STDOUT,
                                     env=dict(os.environ, OMP_NUM_THREADS="2"))
            while child.poll() is None:
                time.sleep(2)
                reap()
                if dt.datetime.now() > stop:
                    child.terminate()
                    child.wait()
                    log(f"stopped {name} at the time limit (checkpoint at t = {t_ckpt(name)})")
                    reap(wait=True)
                    sys.exit(0)
        if child.returncode != 0 or not is_done(name):
            log(f"FAILED {name} rc={child.returncode}")
            continue
        log("end", name)
    if not blk.exists() and (out / f"{name}.snap").exists():
        while len(reducers) >= 3:
            time.sleep(1)
            reap()
        cmd = [sys.executable, str(HERE / "blockmap.py"), f"{name}.snap", "--L", str(L), "--block", str(a.block),
               "--init", f"{name}.init.ckpt", "--delete"]
        reducers.append((name, subprocess.Popen(cmd, cwd=out, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)))
reap(wait=True)
log("QUEUE_DONE")
