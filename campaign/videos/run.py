#!/usr/bin/env python3
"""Runs for the videos: one GPU run at a time, snapshots reduced in the background.

    python3 run.py TASKS.tsv

TASKS.tsv: name, q, src (checkpoint in ../firstorder/drop/ckpt), T, snap_every, seed, discs
(carve.py syntax, "-" for none).  Rule: Eq. (1) of the paper at p = alpha = 1/2 (flip table as in
../firstorder/drop/run_drop.py), CUDA backend ../firstorder/local/build/dnsim_gpu, L = 8192.
"""
import os, subprocess, sys, time
from pathlib import Path

HERE = Path(__file__).resolve().parent
FO = HERE.parent / "firstorder"
sys.path.insert(0, str(FO / "drop"))
import carve  # noqa: E402

BIN = FO / "local" / "build" / "dnsim_gpu"
out = HERE / "out"
L = 8192


def ftab(q):
    R = {3, 6, 7, 8}
    w = [0.25 * (j in R) + 0.5 * j / 8 + (q if j == 2 else 0.0) for j in range(9)]
    return ",".join(f"{x:.9g}" for x in w) + ";" + ",".join(f"{x:.9g}" for x in reversed(w))


def log(*x):
    print(time.strftime("%F %T"), *x, flush=True)


red = []
for line in open(sys.argv[1]):
    if not line.strip() or line.startswith(("#", "name")):
        continue
    name, q, src, T, se, seed, discs = line.rstrip("\n").split("\t")
    if (out / f"{name}.blk.npz").exists():
        continue
    init = out / f"{name}.init.ckpt"
    magic, g, _ = carve.read(FO / "drop" / "ckpt" / src)
    if discs != "-":
        carve.carve(g, carve.parse_discs(discs))
    carve.write(init, magic, g, 0)
    del g
    for ext in ("snap", "txt"):
        (out / f"{name}.{ext}").unlink(missing_ok=True)
    cmd = [str(BIN), "--rule", "B3678/S34678", "--ftab", ftab(float(q)), "--L", str(L), "--T", T,
           "--every", "5000", "--ppd", "5", "--seed", seed, "--out", f"{name}.txt",
           "--snap", f"{name}.snap", "--snap-every", se, "--load", f"{name}.init.ckpt"]
    log("start", name)
    with open(out / f"{name}.log", "w") as lg:
        rc = subprocess.run(cmd, cwd=out, stdout=lg, stderr=subprocess.STDOUT,
                            env=dict(os.environ, OMP_NUM_THREADS="2")).returncode
    log("end", name, "rc", rc)
    if rc == 0:
        red.append(subprocess.Popen([sys.executable, str(HERE / "reduce.py"), f"{name}.snap", "--L", str(L),
                                     "--block", "8", "--init", f"{name}.init.ckpt", "--delete"], cwd=out))
for p in red:
    p.wait()
log("QUEUE_DONE")
