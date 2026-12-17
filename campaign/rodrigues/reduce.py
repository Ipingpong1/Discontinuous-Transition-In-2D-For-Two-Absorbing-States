"""Reductions for the campaigns of this directory: the bulk and front reductions of
campaign/strengthen/analyze.py (same arguments), reading and writing here.  Times in the
tables are steps; physical time is r t.

    python3 reduce.py bulk  scan0 rod_r0.125_y0.5_bulk x --tref 8000
    python3 reduce.py front pilot rod_r0.125_y0.5_front x --windows 160000:400000 --tref 8000
"""
import argparse
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "strengthen"))
import analyze  # noqa: E402

analyze.HERE = HERE

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("kind", choices=["bulk", "front"])
    ap.add_argument("campaign")
    ap.add_argument("prefix")
    ap.add_argument("key")
    ap.add_argument("--windows", default="100000:250000,250000:500000,100000:500000")
    ap.add_argument("--threshold", type=float, default=0.3)
    ap.add_argument("--tag", default="")
    ap.add_argument("--tref", type=float, default=1000.0)
    ap.add_argument("--half", type=float, default=0.5)
    ap.add_argument("--npts", type=int, default=0)
    ap.add_argument("--qmin", type=float)
    ap.add_argument("--qmax", type=float)
    a = ap.parse_args()
    {"bulk": analyze.bulk, "front": analyze.front}[a.kind](a)
