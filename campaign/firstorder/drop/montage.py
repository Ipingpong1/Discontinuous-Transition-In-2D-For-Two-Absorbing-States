"""Pictures of seeded droplets against time, from the block maps of one run.

    python3 montage.py TASKS.tsv NAME --png FILE.png [--times 0,0.15,0.3,...] [--half 1280] [--rows 4]

One row per seeded droplet (the first --rows of the run), one column per time (in units of 1e6
steps; the nearest snapshot is used).  Each panel shows the bond density in blocks of 16 x 16 sites
within --half sites of the seeded centre (black: absorbed).
"""
import argparse
from pathlib import Path

import numpy as np

import carve

ap = argparse.ArgumentParser()
ap.add_argument("tasks", type=Path)
ap.add_argument("name")
ap.add_argument("--png", type=Path, required=True)
ap.add_argument("--times", default="0,0.15,0.3,0.45,0.6,0.8,1.0,1.2,1.5")
ap.add_argument("--half", type=int, default=1280)
ap.add_argument("--rows", type=int, default=4)
ap.add_argument("--out", type=Path, default=Path(__file__).resolve().parent / "out")
a = ap.parse_args()
row = None
for line in open(a.tasks):
    w = line.rstrip("\n").split("\t")
    if w[0] == a.name:
        row = w
q, discs = row[1], carve.parse_discs(row[7])[:a.rows]
d = np.load(a.out / f"{a.name}.blk.npz")
t, bond, b, L = d["t"], d["bond"], int(d["block"]), int(d["L"])
ks = [int(np.argmin(np.abs(t - float(x) * 1e6))) for x in a.times.split(",")]
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
h = a.half // b
fig, axes = plt.subplots(len(discs), len(ks), figsize=(1.9 * len(ks), 2.0 * len(discs) + 0.5), squeeze=False)
for r, (x0, y0, R, s) in enumerate(discs):
    ix = (np.arange(-h, h) + int(x0 // b)) % bond.shape[2]
    iy = (np.arange(-h, h) + int(y0 // b)) % bond.shape[1]
    for c, k in enumerate(ks):
        axes[r, c].imshow(bond[k][np.ix_(iy, ix)] / (2.0 * b * b), cmap="magma", vmin=0, vmax=0.4, interpolation="nearest")
        axes[r, c].axis("off")
        if r == 0:
            axes[r, c].set_title(f"t = {t[k] / 1e6:.2f}e6", fontsize=8)
fig.suptitle(f"q = {q}, seeded radius {discs[0][2]:.0f}; each panel {2 * a.half} x {2 * a.half} sites (black: absorbed)", fontsize=9)
fig.tight_layout()
fig.savefig(a.png, dpi=90)
