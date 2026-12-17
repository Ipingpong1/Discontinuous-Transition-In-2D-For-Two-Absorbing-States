"""Absorbing droplets in a final lattice state (checkpoint of a GPU run).

    python3 droplets.py [--block 32] [--min-blocks 16] [--png maps.png] FILE.ckpt ...

Checkpoint layout (dnsim save_grid): 8 bytes magic, u64 Lx, Ly, t, then Ly rows of Lx / 64 words,
bit j of word w = site x = 64 w + j.

The lattice is cut into blocks of --block x --block sites.  For each block: the bond density
(fraction of unlike nearest-neighbour pairs to the east and south, periodic) and the fraction of
state 1.  A block is "absorbed" if it holds no unlike bond at all.  Connected sets (4-neighbour,
periodic) of at least --min-blocks absorbed blocks are listed as droplets with their area,
equivalent radius sqrt(area / pi), extent along x and y, and state.  The bond density outside the
droplets is the density of the remaining active phase.
"""
import argparse
import math
from pathlib import Path

import numpy as np
from scipy import ndimage


def load(path):
    with open(path, "rb") as f:
        f.read(8)
        Lx, Ly, t = (int(x) for x in np.frombuffer(f.read(24), dtype="<u8"))
        bits = np.unpackbits(np.frombuffer(f.read(Lx * Ly // 8), dtype=np.uint8), bitorder="little")
    return bits.reshape(Ly, Lx), t


def block_maps(g, b):
    Ly, Lx = g.shape
    unlike = (g != np.roll(g, -1, axis=1)).astype(np.uint16) + (g != np.roll(g, -1, axis=0))
    bond = unlike.reshape(Ly // b, b, Lx // b, b).sum(axis=(1, 3)) / (2.0 * b * b)
    ones = g.reshape(Ly // b, b, Lx // b, b).sum(axis=(1, 3), dtype=np.int64) / float(b * b)
    return bond, ones


def periodic_label(mask):
    lab, n = ndimage.label(mask)
    parent = list(range(n + 1))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for a, c in ((lab[0, :], lab[-1, :]), (lab[:, 0], lab[:, -1])):
        for i, j in zip(a, c):
            if i and j:
                ri, rj = find(i), find(j)
                if ri != rj:
                    parent[rj] = ri
    root = np.array([find(i) for i in range(n + 1)])
    return root[lab]


def extent(idx, n):
    """Length of the shortest periodic interval that holds the occupied indices."""
    occ = np.zeros(n, bool)
    occ[idx] = True
    if occ.all():
        return n
    gaps, run, best = np.concatenate([~occ, ~occ]), 0, 0
    for v in gaps:
        run = run + 1 if v else 0
        best = max(best, run)
    return n - min(best, n)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("files", nargs="+", type=Path)
    ap.add_argument("--block", type=int, default=32)
    ap.add_argument("--min-blocks", type=int, default=16)
    ap.add_argument("--png", type=Path)
    a = ap.parse_args()
    b, maps = a.block, []
    for path in a.files:
        g, t = load(path)
        bond, ones = block_maps(g, b)
        rho = float(bond.mean())
        lab = periodic_label(bond == 0)
        ids, counts = np.unique(lab[lab > 0], return_counts=True)
        big = [(i, c) for i, c in zip(ids, counts) if c >= a.min_blocks]
        inside = np.isin(lab, [i for i, _ in big])
        frac = float(inside.mean())
        rho_out = float(bond[~inside].mean())
        print(f"{path.name}: t = {t}, bond density {rho:.5f}, absorbed blocks in droplets {frac:.4f} of the area, "
              f"bond density outside them {rho_out:.5f}, {len(big)} droplets")
        for i, c in sorted(big, key=lambda x: -x[1]):
            yy, xx = np.nonzero(lab == i)
            area = c * b * b
            print(f"    area {area:9d} sites, radius {math.sqrt(area / math.pi):7.1f}, extent x {extent(xx, bond.shape[1]) * b:5d} "
                  f"y {extent(yy, bond.shape[0]) * b:5d}, state {int(round(float(ones[lab == i].mean())))}")
        maps.append((path.name, bond))
        del g
    if a.png:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        n = len(maps)
        cols = min(4, n)
        rows = (n + cols - 1) // cols
        fig, axes = plt.subplots(rows, cols, figsize=(3.2 * cols, 3.4 * rows), squeeze=False)
        for ax in axes.ravel():
            ax.axis("off")
        for ax, (name, bond) in zip(axes.ravel(), maps):
            ax.imshow(bond, cmap="magma", vmin=0, vmax=0.4, interpolation="nearest")
            q = name.split("_q")[1].split("_")[0]
            s = name.split("_s")[-1].split(".")[0]
            ax.set_title(f"q = {q}, run {s}", fontsize=9)
        fig.suptitle(f"Bond density in blocks of {b} x {b} sites at the end of the run (black: absorbed)", fontsize=10)
        fig.tight_layout()
        fig.savefig(a.png, dpi=110)


if __name__ == "__main__":
    main()
