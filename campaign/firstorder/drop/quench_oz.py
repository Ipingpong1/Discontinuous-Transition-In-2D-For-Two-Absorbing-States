"""Susceptibility and correlation length against time after a quench, from the structure factors.

    python3 quench_oz.py FILE.corr.npz ... [--win 1e6]

FILE.corr.npz is the output of gpu/reduce_snap.py (S binned by |k| L / 2 pi = 1 .. 256).  The
structure factor is averaged over the snapshots of consecutive time windows of width --win and
fitted to the Ornstein-Zernike form as in gpu/analyze_oz.py (1 / S = (1 + xi^2 k^2) / chi, k xi < 1).
Meaningful only while the lattice holds no absorbing droplet (compare analyze_quench.py).
"""
import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "gpu"))
from analyze_oz import oz_fit  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("files", nargs="+", type=Path)
ap.add_argument("--win", type=float, default=1.0e6)
a = ap.parse_args()
for f in sorted(a.files):
    d = np.load(f)
    t, S, L = d["t"].astype(float), d["S"], int(d["Lx"])
    k = 2 * np.pi * np.arange(1, S.shape[1] + 1) / L
    line = []
    lo = 0.0
    while lo < t[-1]:
        sel = (t > lo) & (t <= lo + a.win)
        if sel.sum() >= 2:
            chi, xi, n = oz_fit(k, S[sel].mean(axis=0))
            line.append(f"{lo / 1e6:.1f}-{(lo + a.win) / 1e6:.1f}e6: chi {chi:6.0f} xi {xi:5.1f}")
        lo += a.win
    print(f.name.replace(".corr.npz", ""), "|", " | ".join(line))
