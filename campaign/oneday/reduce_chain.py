#!/usr/bin/env python3
"""Reduction of one finished run: block maps first (blockmap.py, with the seeded initial state as the
first record when there is one), then the correlations (reduce_snap.py, which deletes the snapshots
with --delete).  The initial state is removed once both results exist.  The block size is that of the
run's family (families.json, written by make_manifest.py).

    python3 reduce_chain.py PREFIX [--delete]
"""
import json
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
prefix = sys.argv[1]
fams = json.load(open(HERE / os.environ.get("FAMILIES_JSON", "families.json")))
name = Path(prefix).name
fam = max((f for f in fams if name.startswith(f + "_")), key=len)
L = None
for line in open(prefix + ".txt"):
    if line.startswith("# Lx"):
        L = int(line.split()[2])
        break
if not Path(prefix + ".blk.npz").exists():
    cmd = [sys.executable, str(HERE / "blockmap.py"), prefix + ".snap", "--L", str(L), "--block", str(fams[fam]["block"])]
    if Path(prefix + ".init.ckpt").exists():
        cmd += ["--init", prefix + ".init.ckpt"]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
subprocess.run([sys.executable, str(HERE / "reduce_snap.py"), prefix] + sys.argv[2:], check=True)
if Path(prefix + ".corr.npz").exists() and Path(prefix + ".blk.npz").exists():
    Path(prefix + ".init.ckpt").unlink(missing_ok=True)
