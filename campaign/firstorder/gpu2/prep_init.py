#!/usr/bin/env python3
"""Initial states of one family: a stationary state with time 0, with or without seeded discs.

    python3 prep_init.py --inits inits.tsv --family FAMILY --src DIR --out RUNROOT/out

inits.tsv (make_manifest.py): family, name, source checkpoint, discs ("x,y,R,state;..." or "-").
Writes RUNROOT/out/NAME.init.ckpt (atomically) unless it, the run's checkpoint or its reduced
result already exists.  Several workers may do this at the same time.
"""
import argparse
import os
from pathlib import Path

import carve

ap = argparse.ArgumentParser()
ap.add_argument("--inits", type=Path, required=True)
ap.add_argument("--family", required=True)
ap.add_argument("--src", type=Path, required=True)
ap.add_argument("--out", type=Path, required=True)
a = ap.parse_args()
n = 0
with open(a.inits) as f:
    next(f)
    for line in f:
        fam, name, src, discs = line.rstrip("\n").split("\t")
        if fam != a.family:
            continue
        init = a.out / f"{name}.init.ckpt"
        if init.exists() or (a.out / f"{name}.ckpt").exists() or (a.out / f"{name}.corr.npz").exists():
            continue
        magic, g, _ = carve.read(a.src / src)
        if discs != "-":
            carve.carve(g, carve.parse_discs(discs))
        tmp = a.out / f"{name}.init.{os.getpid()}.tmp"
        carve.write(tmp, magic, g, 0)
        os.replace(tmp, init)
        n += 1
print(f"prep_init: {n} initial states written for family {a.family}")
