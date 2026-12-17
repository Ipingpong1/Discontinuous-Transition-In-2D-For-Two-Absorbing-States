"""Reduce dnsim snapshots to block maps for the videos.

    python3 reduce.py NAME.snap --L 8192 --block 8 [--init NAME.init.ckpt] [--delete]

Per record and per block of b x b sites: number of unlike nearest-neighbour pairs (east and south,
periodic; uint8 for b <= 8, else uint16) and number of sites in state 1.  Output NAME.blk.npz.
"""
import argparse, os
from pathlib import Path
import numpy as np


def maps(g, b):
    Ly, Lx = g.shape
    unlike = (g != np.roll(g, -1, axis=1)).astype(np.uint8) + (g != np.roll(g, -1, axis=0))
    dt = np.uint8 if b <= 8 else np.uint16
    bond = unlike.reshape(Ly // b, b, Lx // b, b).sum(axis=(1, 3), dtype=np.uint32).astype(dt)
    ones = g.reshape(Ly // b, b, Lx // b, b).sum(axis=(1, 3), dtype=np.uint32).astype(dt)
    return bond, ones


ap = argparse.ArgumentParser()
ap.add_argument("snap", type=Path)
ap.add_argument("--L", type=int, required=True)
ap.add_argument("--Ly", type=int)
ap.add_argument("--block", type=int, default=8)
ap.add_argument("--init", type=Path)
ap.add_argument("--delete", action="store_true")
a = ap.parse_args()
Lx, Ly, b = a.L, a.Ly or a.L, a.block
nbytes = Lx * Ly // 8
ts, bonds, ones, rho, mag = [], [], [], [], []


def add(t, raw):
    g = np.unpackbits(np.frombuffer(raw, dtype=np.uint8), bitorder="little").reshape(Ly, Lx)
    bo, on = maps(g, b)
    ts.append(t); bonds.append(bo); ones.append(on)


if a.init and a.init.exists():
    with open(a.init, "rb") as f:
        f.read(8)
        hx, hy, t = (int(x) for x in np.frombuffer(f.read(24), dtype="<u8"))
        assert (hx, hy) == (Lx, Ly)
        add(t, f.read(nbytes))
n = os.path.getsize(a.snap) // (8 + nbytes)
with open(a.snap, "rb") as f:
    for _ in range(n):
        t = int(np.frombuffer(f.read(8), dtype="<u8")[0])
        raw = f.read(nbytes)
        if ts and t <= ts[-1]:
            continue
        add(t, raw)
out = a.snap.with_suffix(".blk.npz")
tmp = out.with_suffix(".tmp.npz")
np.savez_compressed(tmp, t=np.array(ts, dtype=np.int64), bond=np.array(bonds), ones=np.array(ones), block=b, Lx=Lx, Ly=Ly)
os.replace(tmp, out)
print(f"{a.snap.name}: {len(ts)} records -> {out.name}")
if a.delete:
    a.snap.unlink()
    if a.init:
        a.init.unlink(missing_ok=True)
