#!/usr/bin/env python3
"""Reduction of one finished run of this batch: block maps first (blockmap.py, block 32, with the
seeded initial state as the first record), then the correlations (reduce_snap.py, which deletes the
snapshots with --delete).  The initial state is removed once both results exist.

    python3 reduce_chain.py PREFIX [--delete]
"""
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
prefix = sys.argv[1]
L = None
for line in open(prefix + ".txt"):
    if line.startswith("# Lx"):
        L = int(line.split()[2])
        break
if not Path(prefix + ".blk.npz").exists():
    subprocess.run([sys.executable, str(HERE / "blockmap.py"), prefix + ".snap", "--L", str(L), "--block", "32",
                    "--init", prefix + ".init.ckpt"], check=True, stdout=subprocess.DEVNULL)
subprocess.run([sys.executable, str(HERE / "reduce_snap.py"), prefix] + sys.argv[2:], check=True)
if Path(prefix + ".corr.npz").exists() and Path(prefix + ".blk.npz").exists():
    Path(prefix + ".init.ckpt").unlink(missing_ok=True)
