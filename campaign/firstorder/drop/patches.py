"""Spontaneous absorbed patches in stationary states of the active phase (final states of the scan).

    python3 patches.py [--block 32] [--json patches.json] ckpt/scan_L8192_r1_q*_L8192_s*.ckpt

A block of --block x --block sites is absorbed if it holds no unlike nearest-neighbour pair; patches
are connected sets of absorbed blocks (4 neighbours, periodic), radius = sqrt(area / pi).  Per q:
number of patches above a set of radii, summed over the states, and the largest patch.
"""
import argparse
import json
import math
import re
from collections import defaultdict
from pathlib import Path

import numpy as np

import blockmap
import carve
from analyze_quench import periodic_label

ap = argparse.ArgumentParser()
ap.add_argument("files", nargs="+", type=Path)
ap.add_argument("--block", type=int, default=32)
ap.add_argument("--json", type=Path)
a = ap.parse_args()
RADII = (75, 100, 150, 200, 250, 300, 400)
rad = defaultdict(list)
nstate = defaultdict(int)
frac = defaultdict(list)
for f in sorted(a.files):
    q = re.search(r"_q([0-9.]+)_", f.name).group(1)
    _, g, _ = carve.read(f)
    bond, _ = blockmap.maps(g, a.block)
    ab = bond == 0
    lab = periodic_label(ab)
    ids, cnt = np.unique(lab[lab > 0], return_counts=True)
    rad[q].extend(np.sqrt(cnt * a.block ** 2 / math.pi))
    nstate[q] += 1
    frac[q].append(float(ab.mean()))
print(f"blocks of {a.block}; number of patches with radius above r, summed over the states (8192^2 sites each)")
print(f"{'q':>8} {'states':>6} {'absorbed':>9} " + " ".join(f"{'>' + str(r):>6}" for r in RADII) + f" {'largest':>8}")
out = {}
for q in sorted(rad):
    r = np.array(rad[q])
    counts = [int((r > x).sum()) for x in RADII]
    out[q] = dict(states=nstate[q], absorbed_fraction=float(np.mean(frac[q])), counts=dict(zip(map(str, RADII), counts)),
                  largest=float(r.max()))
    print(f"{q:>8} {nstate[q]:6d} {np.mean(frac[q]):9.4f} " + " ".join(f"{c:6d}" for c in counts) + f" {r.max():8.0f}")
if a.json:
    a.json.write_text(json.dumps(out, indent=1))
