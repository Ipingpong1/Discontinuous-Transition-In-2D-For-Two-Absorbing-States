import argparse
import json
import os
from pathlib import Path
import subprocess
import time
from common import ftab, atomic_json

ap = argparse.ArgumentParser()
ap.add_argument('--binary', type=Path, required=True)
ap.add_argument('--out', type=Path, required=True)
a = ap.parse_args()
a.out.mkdir(parents=True, exist_ok=True)
rows = []
for L in (4096, 8192):
    for lam in (0, .5, 1):
        T = 20000
        start = time.monotonic()
        p = subprocess.run([str(a.binary), '--L', str(L), '--T', str(T), '--ftab', ftab(.046),
                            '--ppd', '0', '--every', '0', '--seed', '553349',
                            '--out', str(a.out / f'bench_L{L}_l{lam}.txt')],
                           env=dict(os.environ, DNSIM_REFRESH=str(lam)), check=True, capture_output=True, text=True)
        elapsed = time.monotonic() - start
        row = dict(L=L, refresh=lam, sweeps=T, seconds=elapsed, sites_per_second=L*L*T/elapsed)
        rows.append(row)
        print(json.dumps(row), flush=True)
atomic_json(a.out / 'benchmark.json', rows)
