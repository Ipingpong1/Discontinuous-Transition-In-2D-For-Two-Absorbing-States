"""Runner for the campaigns of this directory: campaign/strengthen/pool.py with the simulator
and the campaign root replaced by the ones here (dnsim v1.6, built from ./dnsim.c).  The
environment variable DNSIM, if set, names the simulator binary (used by the cluster job).

    python3 run_pool.py scan0 [--jobs 16] [--resume]
"""
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "strengthen"))
import pool  # noqa: E402

pool.HERE = HERE
pool.DNSIM = Path(os.environ.get("DNSIM") or HERE / "dnsim")

if __name__ == "__main__":
    sys.exit(pool.main())
