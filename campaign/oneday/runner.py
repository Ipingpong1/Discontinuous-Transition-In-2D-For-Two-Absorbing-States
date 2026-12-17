#!/usr/bin/env python3
"""Worker for one family of manifest.tsv: runs its tasks one after another (or --slots at a time).

    python3 runner.py --manifest manifest.tsv --family r025_L8192 --binary BUILD/dnsim_gpu \
                      --root RUNROOT [--slots 1] [--budget-s SECONDS] [--keep-snap]

Each task runs in RUNROOT/out with the arguments of the manifest (which end in --resume, so that a
task continues from its checkpoint).  A task is complete when its time series ends in "# done" and
its snapshots have been reduced (reduce_snap.py, <name>.corr.npz); complete tasks are skipped.
Several workers may serve one family: a task is claimed by creating RUNROOT/claims/<name>.
When the budget is used up or on SIGUSR1/SIGTERM the simulators are stopped and the claims
released; the next worker resumes from the last checkpoint.
"""
import argparse
import os
import signal
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ap = argparse.ArgumentParser()
ap.add_argument("--manifest", type=Path, default=HERE / "manifest.tsv")
ap.add_argument("--family", required=True)
ap.add_argument("--binary", type=Path, required=True)
ap.add_argument("--root", type=Path, required=True)
ap.add_argument("--slots", type=int, default=1)
ap.add_argument("--budget-s", type=float, default=0, help="stop this many seconds after the start (0: no limit)")
ap.add_argument("--keep-snap", action="store_true")
a = ap.parse_args()

out, claims = a.root / "out", a.root / "claims"
out.mkdir(parents=True, exist_ok=True)
claims.mkdir(parents=True, exist_ok=True)
job = os.environ.get("SLURM_JOB_ID", f"local{os.getpid()}")
t_start = time.time()
stopping = False


def log(*x):
    print(time.strftime("%F %T"), *x, flush=True)


def on_signal(signum, frame):
    global stopping
    stopping = True


signal.signal(signal.SIGUSR1, on_signal)
signal.signal(signal.SIGTERM, on_signal)


def is_done(name):
    p = out / f"{name}.txt"
    if not p.exists():
        return False
    with open(p, "rb") as f:
        f.seek(0, os.SEEK_END)
        f.seek(max(0, f.tell() - 400))
        return b"\n# done" in f.read()


def reduced(name):
    return (out / f"{name}.corr.npz").exists()


reducers = {}  # name -> Popen of reduce_snap.py; the claim is kept until it ends


def reduce(name):
    """Start the snapshot reduction of a finished task in the background (the GPU goes on)."""
    if reduced(name) or not (out / f"{name}.snap").exists():
        return False
    cmd = [sys.executable, str(HERE / "reduce_chain.py"), name] + ([] if a.keep_snap else ["--delete"])
    reducers[name] = subprocess.Popen(cmd, cwd=out, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    return True


def reap_reducers(wait=False):
    for name in list(reducers):
        p = reducers[name]
        if wait:
            p.wait()
        if p.poll() is None:
            continue
        text = p.stdout.read().strip()
        log("reduce", text.splitlines()[-1] if text else name, f"rc={p.returncode}")
        del reducers[name]
        release(name)


tasks = []
with open(a.manifest) as f:
    next(f)
    for line in f:
        fam, name, args = line.rstrip("\n").split("\t")
        if fam == a.family:
            tasks.append((name, args.split()))
if not tasks:
    sys.exit(f"no tasks of family {a.family} in {a.manifest}")
log(f"job {job} family {a.family}: {len(tasks)} tasks, slots {a.slots}, binary {a.binary}")

running = {}   # name -> (Popen, log file)
queue = list(tasks)


def release(name):
    try:
        (claims / name / "job").unlink()
        (claims / name).rmdir()
    except OSError:
        pass


def start_next():
    while queue and len(running) < a.slots:
        name, args = queue.pop(0)
        if (out / f"{name}.skip").exists():      # prep_init.py: the source state was absorbed
            continue
        need_reduce = is_done(name) and not reduced(name) and (out / f"{name}.snap").exists()
        if is_done(name) and not need_reduce:
            continue
        try:
            (claims / name).mkdir()
        except FileExistsError:
            continue           # another worker has it
        (claims / name / "job").write_text(job + "\n")
        if need_reduce:        # finished by an earlier worker that was stopped before the reduction
            reduce(name)
            continue
        lf = open(out / f"{name}.log", "a")
        p = subprocess.Popen([str(a.binary)] + args, cwd=out, stdout=lf, stderr=subprocess.STDOUT)
        running[name] = (p, lf)
        log("start", name)


while True:
    if not stopping:
        start_next()
    reap_reducers()
    if not running and not reducers:
        break
    time.sleep(1.0)
    if a.budget_s and time.time() - t_start > a.budget_s:
        stopping = True
    for name in list(running):
        p, lf = running[name]
        if stopping and p.poll() is None:
            p.terminate()
            try:
                p.wait(timeout=30)
            except subprocess.TimeoutExpired:
                p.kill()
                p.wait()
        rc = p.poll()
        if rc is None:
            continue
        lf.close()
        del running[name]
        if rc == 0 and is_done(name):
            tail = [x for x in open(out / f"{name}.txt") if x.startswith("# done")][-1].strip()
            log("end", name, tail[2:])
            if not reduce(name):
                release(name)
        else:
            log("stopped" if stopping else "FAILED", name, f"rc={rc}")
            release(name)

left = [n for n, _ in tasks if not (out / f'{n}.skip').exists() and not (is_done(n) and (reduced(n) or not (out / f'{n}.snap').exists()))]
log(f"WORKER_DONE family {a.family}: {len(tasks) - len(left)} of {len(tasks)} complete, {len(left)} left"
    + (" (stopped at the time budget or by a signal)" if stopping else ""))
