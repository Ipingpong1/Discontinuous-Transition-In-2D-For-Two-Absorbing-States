"""Runner for the CPU campaigns of this directory: campaign/strengthen/pool.py with the campaign
root replaced by this directory.  The simulator is dnsim v1.5 (campaign/round2/dnsim.c): the
binary named by the environment variable DNSIM (set by the cluster job), or campaign/round2/dnsim.

    python3 run_pool.py lifeA [--jobs 16] [--resume]
"""
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "strengthen"))
import pool  # noqa: E402

pool.HERE = HERE
pool.DNSIM = Path(os.environ.get("DNSIM") or HERE.parent / "round2" / "dnsim")

if __name__ == "__main__":
    sys.exit(pool.main())
