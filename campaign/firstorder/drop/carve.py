"""Seed absorbing droplets in a lattice state: set discs of a checkpoint to one state.

    python3 carve.py SRC.ckpt DST.ckpt --disc X,Y,R,STATE [--disc ...] [--keep-time]
    python3 carve.py SRC.ckpt DST.ckpt --disc band,Y,W,STATE

Every site within the distance R of (X, Y) (periodic) is set to STATE (0 or 1); "band,Y,W,STATE"
sets the rows within W / 2 of row Y instead (a band with two flat fronts).  A STATE of 2 or 3 marks
an active droplet instead: the lattice is kept inside the discs with such a state and set to the
absorbing state STATE - 2 everywhere else (active droplets in the absorbing phase).  The result is
written as a checkpoint with time 0 (or the time of SRC with --keep-time), to be started with
dnsim --load.  Checkpoint layout (dnsim save_grid): 8 bytes magic, u64 Lx, Ly, t, then Ly rows of
Lx / 64 words, bit j of word w = site x = 64 w + j.
"""
import argparse

import numpy as np


def read(path):
    with open(path, "rb") as f:
        magic = f.read(8)
        Lx, Ly, t = (int(x) for x in np.frombuffer(f.read(24), dtype="<u8"))
        bits = np.unpackbits(np.frombuffer(f.read(Lx * Ly // 8), dtype=np.uint8), bitorder="little")
    return magic, bits.reshape(Ly, Lx).copy(), t


def write(path, magic, g, t):
    Ly, Lx = g.shape
    with open(path, "wb") as f:
        f.write(magic)
        f.write(np.array([Lx, Ly, t], dtype="<u8").tobytes())
        f.write(np.packbits(g.ravel(), bitorder="little").tobytes())


def carve(g, discs):
    Ly, Lx = g.shape
    if any(s >= 2 for *_, s in discs):          # active droplets: keep the discs, absorb the rest
        keep = np.zeros((Ly, Lx), bool)
        for x0, y0, R, s in discs:
            dx = np.abs(np.arange(Lx) - x0)
            dx = np.minimum(dx, Lx - dx).astype(np.float64)
            dy = np.abs(np.arange(Ly) - y0)
            dy = np.minimum(dy, Ly - dy).astype(np.float64)
            for y in np.nonzero(dy <= R)[0]:
                keep[y, dx * dx + dy[y] * dy[y] <= R * R] = True
        g[~keep] = discs[0][3] - 2
        return g
    for x0, y0, R, s in discs:
        if x0 == "band":
            dy = np.abs(np.arange(Ly) - y0)
            g[np.minimum(dy, Ly - dy) <= R / 2.0, :] = s
            continue
        dx = np.abs(np.arange(Lx) - x0)
        dx = np.minimum(dx, Lx - dx).astype(np.float64)
        dy = np.abs(np.arange(Ly) - y0)
        dy = np.minimum(dy, Ly - dy).astype(np.float64)
        for y in np.nonzero(dy <= R)[0]:
            g[y, dx * dx + dy[y] * dy[y] <= R * R] = s
    return g


def parse_discs(text):
    out = []
    for d in text.split(";"):
        x, y, R, s = d.split(",")
        out.append(("band" if x == "band" else float(x), float(y), float(R), int(s)))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("src")
    ap.add_argument("dst")
    ap.add_argument("--disc", action="append", required=True, help="X,Y,R,STATE")
    ap.add_argument("--keep-time", action="store_true")
    a = ap.parse_args()
    magic, g, t = read(a.src)
    carve(g, [d for spec in a.disc for d in parse_discs(spec)])
    write(a.dst, magic, g, t if a.keep_time else 0)


if __name__ == "__main__":
    main()
