"""Algorithm tests: scalar equivalence, graph/tail, symmetry, restart, clones."""
import argparse
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import ftab
import carve

ap = argparse.ArgumentParser()
ap.add_argument('--build', type=Path, required=True)
a = ap.parse_args()
B = a.build.resolve()
env = dict(os.environ, OMP_NUM_THREADS='1')


def run(cmd, refresh=0, colored=False):
    e = dict(env, DNSIM_REFRESH=str(refresh))
    e.pop('DNSIM_COLORED_ZERO', None)
    if colored:
        e['DNSIM_COLORED_ZERO'] = '1'
    p = subprocess.run(list(map(str, cmd)), env=e, capture_output=True, text=True)
    if p.returncode:
        raise RuntimeError(f'{cmd}\n{p.stdout}\n{p.stderr}')


with tempfile.TemporaryDirectory() as tmp:
    d = Path(tmp)
    base = [B / 'dnsim_gpu', '--Lx', 128, '--Ly', 16, '--ppd', 0, '--every', 0]
    run(base + ['--T', 1, '--seed', 123, '--save', d / 'init'])
    magic, g, _ = carve.read(d / 'init')
    carve.write(d / 'init', magic, g, 0)
    for lam in (0, .17, .5, 1):
        for r in (1, .25):
            for t in (1, 7, 257):
                opt = ['--T', t, '--seed', 5234234, '--ftab', ftab(.04594, r), '--load', d / 'init']
                run(base + opt + ['--save', d / 'gpu'], lam, colored=(lam == 0))
                run([B / 'reference', d / 'init', d / 'ref', t, .04594, r, lam, 5234234, 'colored'])
                assert (d / 'gpu').read_bytes() == (d / 'ref').read_bytes(), (lam, r, t)
                if lam == 0:
                    run(base + opt + ['--save', d / 'sync'], lam)
                    assert (d / 'gpu').read_bytes() == (d / 'sync').read_bytes()
            # Restart around a graph boundary must preserve RNG and permutation.
            run(base + ['--T', 260, '--seed', 5234234, '--ftab', ftab(.04594, r), '--load', d / 'gpu', '--save', d / 'split'], lam)
            run(base + ['--T', 260, '--seed', 5234234, '--ftab', ftab(.04594, r), '--load', d / 'init', '--save', d / 'whole'], lam)
            assert (d / 'split').read_bytes() == (d / 'whole').read_bytes()
        # Z2 symmetry and both absorbing states under the modified scheduler.
        carve.write(d / 'opposite', magic, 1 - g, 0)
        run(base + ['--T', 13, '--ftab', ftab(.04), '--load', d / 'init', '--save', d / 'a'], lam)
        run(base + ['--T', 13, '--ftab', ftab(.04), '--load', d / 'opposite', '--save', d / 'b'], lam)
        assert np.array_equal(carve.read(d / 'a')[1], 1 - carve.read(d / 'b')[1])
        for state in (0, 1):
            carve.write(d / 'uniform', magic, np.full_like(g, state), 0)
            run(base + ['--T', 17, '--ftab', ftab(.04), '--load', d / 'uniform', '--save', d / 'a'], lam)
            assert np.all(carve.read(d / 'a')[1] == state)
    # Persistent clone reset is identical to separate processes.
    small = g[:16, :128]
    small = np.tile(small, (8, 1))
    carve.write(d / 'square', magic, small, 0)
    for lam in (0, .5, 1):
        run([B / 'micro', d / 'square', d / 'micro.bin', .04594, .5, 2, 123], lam)
        with open(d / 'micro.bin', 'rb') as f:
            h = np.fromfile(f, '<u8', 4)
            L, nc, nt = map(int, h[1:]); times = np.fromfile(f, '<u8', nt)
            initial = f.read(L * L // 8)
            for c in range(nc):
                seed = (123 + c * 0x9E3779B97F4A7C15) % 2**64
                for t in times:
                    state = f.read(L * L // 8)
                    run([B / 'dnsim_gpu', '--L', L, '--load', d / 'square', '--T', t, '--seed', seed,
                         '--ftab', ftab(.04594, .5), '--ppd', 0, '--save', d / 'a'], lam)
                    assert (d / 'a').read_bytes()[32:] == state
            assert not f.read(1)
print('SCHEDULE_VALIDATION_PASSED: scalar, frozen endpoint, graph/tail, restart, Z2, absorption, clone reset')
