"""Reduce the lattice snapshots of one run to block maps.

    python3 blockmap.py NAME.snap --L 8192 [--block 16] [--init FIRST.ckpt] [--delete]

Snapshot file (dnsim --snap): records of u64 t followed by Ly rows of Lx / 64 words.  For each
record the lattice is cut into blocks of --block x --block sites and two counts are kept per block:
the number of unlike nearest-neighbour pairs (to the east and to the south, periodic) and the
number of sites in state 1.  Output NAME.blk.npz: t (n), bond (n, L/b, L/b) uint16, ones (same),
block.  --init prepends the state of a checkpoint (the seeded initial state) as the first record.
--delete removes the snapshot file after the output has been written.
"""
import argparse
import os
from pathlib import Path

import numpy as np


def maps(g, b):
    Ly, Lx = g.shape
    unlike = (g != np.roll(g, -1, axis=1)).astype(np.uint8) + (g != np.roll(g, -1, axis=0))
    bond = unlike.reshape(Ly // b, b, Lx // b, b).sum(axis=(1, 3), dtype=np.uint32).astype(np.uint16)
    ones = g.reshape(Ly // b, b, Lx // b, b).sum(axis=(1, 3), dtype=np.uint32).astype(np.uint16)
    return bond, ones


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("snap", type=Path)
    ap.add_argument("--L", type=int, required=True)
    ap.add_argument("--block", type=int, default=16)
    ap.add_argument("--init", type=Path)
    ap.add_argument("--delete", action="store_true")
    a = ap.parse_args()
    L, b = a.L, a.block
    nbytes = L * L // 8
    ts, bonds, ones = [], [], []
    if a.init and a.init.exists():
        with open(a.init, "rb") as f:
            f.read(8)
            Lx, Ly, t = (int(x) for x in np.frombuffer(f.read(24), dtype="<u8"))
            assert Lx == L and Ly == L
            g = np.unpackbits(np.frombuffer(f.read(nbytes), dtype=np.uint8), bitorder="little").reshape(L, L)
        bo, on = maps(g, b)
        ts.append(t); bonds.append(bo); ones.append(on)
    size = os.path.getsize(a.snap)
    rec = 8 + nbytes
    n = size // rec
    with open(a.snap, "rb") as f:
        for _ in range(n):
            t = int(np.frombuffer(f.read(8), dtype="<u8")[0])
            g = np.unpackbits(np.frombuffer(f.read(nbytes), dtype=np.uint8), bitorder="little").reshape(L, L)
            bo, on = maps(g, b)
            if ts and t <= ts[-1]:
                continue
            ts.append(t); bonds.append(bo); ones.append(on)
    out = a.snap.with_suffix(".blk.npz")
    tmp = out.with_suffix(".tmp.npz")
    np.savez_compressed(tmp, t=np.array(ts, dtype=np.int64), bond=np.array(bonds), ones=np.array(ones), block=b, L=L)
    os.replace(tmp, out)
    print(f"{a.snap.name}: {len(ts)} records reduced to {out.name}")
    if a.delete:
        a.snap.unlink()


if __name__ == "__main__":
    main()
