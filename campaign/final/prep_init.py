#!/usr/bin/env python3
"""Initial states of one family: a final state of an earlier run with time 0, with or without seeded
discs, bands or active patches (carve.py).

    python3 prep_init.py --inits inits.tsv --family FAMILY --src DIR --out RUNROOT/out

inits.tsv (make_manifest.py): family, name, source, discs ("x,y,R,state;...", "band,y,W,state" or "-").
A source "fo:FILE" is DIR/FILE (states of the series of 2026-11-20); any other source is the final
checkpoint RUNROOT/out/FILE of a run of this campaign, which must be complete (its time series ends
in "# done").  Writes RUNROOT/out/NAME.init.ckpt (atomically) unless it, the run's checkpoint or its
reduced result already exists.  A task whose source run ended in an absorbing state gets the marker
NAME.skip instead and is left out by runner.py.  An incomplete or missing source stops the job.
"""
import argparse
import os
import sys
from pathlib import Path

import carve

ap = argparse.ArgumentParser()
ap.add_argument("--inits", type=Path, required=True)
ap.add_argument("--family", required=True)
ap.add_argument("--src", type=Path, required=True)
ap.add_argument("--out", type=Path, required=True)
a = ap.parse_args()


def done(txt):
    if not txt.exists():
        return False
    with open(txt, "rb") as f:
        f.seek(0, os.SEEK_END)
        f.seek(max(0, f.tell() - 400))
        return b"\n# done" in f.read()


n = skipped = 0
bad = []
with open(a.inits) as f:
    next(f)
    for line in f:
        fam, name, src, discs = line.rstrip("\n").split("\t")
        if fam != a.family:
            continue
        init = a.out / f"{name}.init.ckpt"
        if (init.exists() or (a.out / f"{name}.ckpt").exists() or (a.out / f"{name}.corr.npz").exists()
                or (a.out / f"{name}.skip").exists()):
            continue
        if src.startswith("fo:"):
            path = a.src / src[3:]
        else:
            path = a.out / src
            if not done(a.out / (src[:-len(".ckpt")] + ".txt")):
                bad.append(f"{name}: source run {src} is not complete")
                continue
        if not path.exists():
            bad.append(f"{name}: no source state {path}")
            continue
        magic, g, _ = carve.read(path)
        m = g.mean()
        if m == 0.0 or m == 1.0:              # the source run was absorbed: nothing to seed
            (a.out / f"{name}.skip").write_text(f"source {src} is absorbed\n")
            skipped += 1
            continue
        if discs != "-":
            carve.carve(g, carve.parse_discs(discs))
        tmp = a.out / f"{name}.init.{os.getpid()}.tmp"
        carve.write(tmp, magic, g, 0)
        os.replace(tmp, init)
        n += 1
print(f"prep_init: {n} initial states written for family {a.family}, {skipped} skipped (absorbed source)")
if bad:
    print("\n".join(bad[:20]))
    sys.exit(f"prep_init: {len(bad)} tasks of family {a.family} have no usable source")
