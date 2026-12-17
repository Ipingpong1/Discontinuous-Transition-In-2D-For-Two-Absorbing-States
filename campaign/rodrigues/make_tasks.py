"""Task lists for the model of Rodrigues, Chatelain, Tome & de Oliveira (2015) on the
triangular lattice, run with dnsim v1.6 (--nbhd tri) at update probability r per step.

    python3 make_tasks.py scan0     coarse bulk scan in p1 at p2 = 0.5, r = 1/8 (locates the line)
    python3 make_tasks.py scan1     finer bulk scan and short strip fronts, p1 = 0.910 to 0.930
    python3 make_tasks.py pilotA    bulk L = 1024, physical time 2e5, 18 values of p1, 8 runs
    python3 make_tasks.py pilotB    strip fronts 2048 x 4096, physical time 1e5, 7 values of p1, 4 runs
    python3 make_tasks.py pilotC    bulk L = 2048, physical time 2e5, p1 = 0.920 ... 0.9215, 4 runs
    python3 make_tasks.py map0      coarse map of the line below p2 = 1/2 (cluster): bulk L = 512 at
                                    p2 = 0 ... 0.4 against p1, and at p1 = 1 against p2
    python3 make_tasks.py farA      p2 = 0.4: bulk L = 1024, physical time 2e5, 19 values of p1, 8 runs
    python3 make_tasks.py farB      p2 = 0.4: strip fronts 2048 x 4096, physical time 1e5, 9 values of p1, 4 runs
    python3 make_tasks.py farC      p2 = 0.4: bulk L = 2048, physical time 2e5, 6 values of p1, 4 runs
    python3 make_tasks.py edgeA     p1 = 1: bulk L = 1024, physical time 2e5, 20 values of p2, 8 runs

A site with j disagreeing neighbours among six flips with probability r w(j),
    w = (0, 1 - p1, 1 - p2, 1/2, p2, p1, 1),
which is their table 1 with p0 = 1; the voter model is (p1, p2) = (5/6, 2/3).  Their dynamics is
random sequential (continuous time), reached here as r -> 0 at fixed physical time r t.

Each call writes <campaign>/manifest.tsv (name, stop_rho, args) for run_pool.py.  File names:
rod_r<r>_y<p2>_<bulk|front>_x<p1>_L<L>_s<i> when x (p1) is the scanned parameter, and
rod_r<r>_x<p1>_<bulk|front>_y<p2>_L<L>_s<i> when y (p2) is scanned at fixed p1.
Seeds come from a numpy SeedSequence whose entropy is fixed per campaign.
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def seeds(entropy, n):
    s = np.random.SeedSequence(entropy).generate_state(n, dtype=np.uint64)
    return [int(x % (10 ** 12)) + 10 ** 11 for x in s]


def w_rod(p1, p2):
    return [0.0, 1 - p1, 1 - p2, 0.5, p2, p1, 1.0]


def model(p1, p2, r):
    """--ftab rows f[s][k], k = live neighbours 0..8 (entries 7, 8 unused on the triangular lattice)."""
    w = [r * x for x in w_rod(p1, p2)]
    row0 = ",".join(f"{x:.12g}" for x in w + [0.0, 0.0])
    row1 = ",".join(f"{x:.12g}" for x in list(reversed(w)) + [0.0, 0.0])
    return ["--nbhd", "tri", "--ftab", f"{row0};{row1}"]


def bulk(name, mdl, L, T, seed, every):
    return mdl + ["--L", str(L), "--T", str(T), "--every", str(every), "--ppd", "20",
                  "--stop-absorbed", "--seed", str(seed), "--out", f"out/{name}.txt"]


def strip(name, mdl, Lx, Ly, T, seed, every):
    return mdl + ["--Lx", str(Lx), "--Ly", str(Ly), "--T", str(T), "--init", "strip:0.5:0.5",
                  "--bg", "0", "--every", str(every), "--ppd", "10", "--stop-absorbed",
                  "--profile", f"out/{name}.prof", "--seed", str(seed), "--out", f"out/{name}.txt"]


def tag(r, p2):
    return f"rod_r{r:g}_y{p2:g}"


def write(campaign, tasks):
    d = HERE / campaign
    d.mkdir(exist_ok=True)
    names = [t[0] for t in tasks]
    assert len(set(names)) == len(names)
    with open(d / "manifest.tsv", "w") as f:
        f.write("name\tstop_rho\targs\n")
        for name, stop, args in tasks:
            f.write(f"{name}\t{stop}\t{' '.join(args)}\n")
    print(campaign, len(tasks), "tasks")


def scan0():
    """Coarse scan: p2 = 0.5, r = 1/8, L = 512, physical time 2.5e4, two runs per p1."""
    sd = iter(seeds(2026112001, 200))
    r, p2, L = 0.125, 0.5, 512
    T = int(2.5e4 / r)
    tasks = []
    for p1 in np.arange(0.84, 0.991, 0.01):
        for i in (1, 2):
            name = f"{tag(r, p2)}_bulk_x{p1:.4f}_L{L}_s{i}"
            tasks.append((name, "-", bulk(name, model(p1, p2, r), L, T, next(sd), 400)))
    write("scan0", tasks)


def scan1():
    """Bracket of the reversal: p2 = 0.5, r = 1/8, p1 = 0.910 ... 0.930 in steps of 0.002.
    Bulk L = 512 to physical time 5e4 and strip fronts 1024 x 2048 to physical time 2e4, two runs each."""
    sd = iter(seeds(2026112002, 200))
    r, p2 = 0.125, 0.5
    tasks = []
    for p1 in np.arange(0.910, 0.9301, 0.002):
        for i in (1, 2):
            name = f"{tag(r, p2)}_front_x{p1:.4f}_s{i}"
            tasks.append((name, "-", strip(name, model(p1, p2, r), 1024, 2048, int(2e4 / r), next(sd), 1600)))
    for p1 in np.arange(0.910, 0.9301, 0.002):
        for i in (1, 2):
            name = f"{tag(r, p2)}_bulk_x{p1:.4f}_L512_s{i}"
            tasks.append((name, "-", bulk(name, model(p1, p2, r), 512, int(5e4 / r), next(sd), 400)))
    write("scan1", tasks)


PILOT_R, PILOT_P2 = 0.125, 0.5


def pilotA():
    """Bulk from random initial conditions, L = 1024, physical time 2e5 (1.6e6 steps), 8 runs:
    density and chi of the active phase from 2.4% below the reversal found by scan1 (p1 about
    0.9217) to 0.15% above it."""
    sd = iter(seeds(2026112003, 400))
    r, p2 = PILOT_R, PILOT_P2
    grid = [0.900, 0.904, 0.908, 0.910, 0.912, 0.914, 0.916, 0.917, 0.918, 0.919, 0.9195, 0.920,
            0.9205, 0.921, 0.9215, 0.922, 0.9225, 0.923]
    tasks = []
    for p1 in grid:
        for i in range(1, 9):
            name = f"{tag(r, p2)}_bulk_x{p1:.4f}_L1024_s{i}"
            tasks.append((name, "0.05", bulk(name, model(p1, p2, r), 1024, int(2e5 / r), next(sd), 4000)))
    write("pilotA", tasks)


def pilotB():
    """Strip fronts, Lx = 2048, Ly = 4096, physical time 1e5 (8e5 steps), 4 runs."""
    sd = iter(seeds(2026112004, 400))
    r, p2 = PILOT_R, PILOT_P2
    tasks = []
    for p1 in (0.9200, 0.9205, 0.9210, 0.9215, 0.9220, 0.9225, 0.9230):
        for i in range(1, 5):
            name = f"{tag(r, p2)}_front_x{p1:.4f}_s{i}"
            tasks.append((name, "-", strip(name, model(p1, p2, r), 2048, 4096, int(1e5 / r), next(sd), 4000)))
    write("pilotB", tasks)


def pilotC():
    """Bulk, L = 2048, same physical time as pilotA, 4 runs at the four p1 where pilotA goes from
    stationary (0.920, 0.9205) through slowly drifting (0.921) to decaying (0.9215)."""
    sd = iter(seeds(2026112005, 400))
    r, p2 = PILOT_R, PILOT_P2
    tasks = []
    for p1 in (0.920, 0.9205, 0.921, 0.9215):
        for i in range(1, 5):
            name = f"{tag(r, p2)}_bulk_x{p1:.4f}_L2048_s{i}"
            tasks.append((name, "0.05", bulk(name, model(p1, p2, r), 2048, int(2e5 / r), next(sd), 4000)))
    write("pilotC", tasks)


def tag_x(r, p1):
    return f"rod_r{r:g}_x{p1:g}"


def map0():
    """Coarse map of the paramagnetic-absorbing line below p2 = 1/2, r = 1/8, bulk L = 512,
    physical time 5e4 (4e5 steps), two runs per point.  Mean field (8 p1 + 5 p2 = 10) has the line
    leave the square at (p1, p2) = (1, 0.4); the pilot at p2 = 1/2 found it at p1 = 0.9212, below the
    mean-field 0.9375.  Family 1: p2 = 0, 0.1, 0.2, 0.3, 0.4 against p1 = 0.90 ... 1.00 in steps of
    0.005.  Family 2: p1 = 1 against p2 = 0 ... 0.5 in steps of 0.02."""
    sd = iter(seeds(2026112006, 1000))
    r, L = PILOT_R, 512
    T = int(5e4 / r)
    tasks = []
    for p2 in (0.0, 0.1, 0.2, 0.3, 0.4):
        for p1 in np.arange(0.90, 1.0001, 0.005):
            p1 = min(float(p1), 1.0)
            for i in (1, 2):
                name = f"{tag(r, p2)}_bulk_x{p1:.4f}_L{L}_s{i}"
                tasks.append((name, "0.02", bulk(name, model(p1, p2, r), L, T, next(sd), 400)))
    for p2 in np.arange(0.0, 0.5001, 0.02):
        for i in (1, 2):
            name = f"{tag_x(r, 1.0)}_bulk_y{p2:.4f}_L{L}_s{i}"
            tasks.append((name, "0.02", bulk(name, model(1.0, float(p2), r), L, T, next(sd), 400)))
    write("map0", tasks)


FAR_P2 = 0.4
FAR_FINE = [0.9775, 0.9780, 0.9785, 0.9790, 0.9795, 0.9800, 0.9805, 0.9810, 0.9815]


def farA():
    """p2 = 0.4, the smallest p2 of their figure 7.  map0: stationary at p1 = 0.975 (rho 0.214,
    chi 300 at L = 512), slowly decaying at 0.980.  Same protocol as pilotA; the fine part of the
    grid (steps of 5e-4) covers 0.9775 ... 0.9815."""
    sd = iter(seeds(2026112007, 400))
    r, p2 = PILOT_R, FAR_P2
    grid = [0.955, 0.960, 0.965, 0.968, 0.970, 0.972, 0.974, 0.975, 0.976, 0.977] + FAR_FINE
    tasks = []
    for p1 in grid:
        for i in range(1, 9):
            name = f"{tag(r, p2)}_bulk_x{p1:.4f}_L1024_s{i}"
            tasks.append((name, "0.02", bulk(name, model(p1, p2, r), 1024, int(2e5 / r), next(sd), 4000)))
    write("farA", tasks)


def farB():
    """p2 = 0.4, strip fronts as in pilotB on the fine grid of farA."""
    sd = iter(seeds(2026112008, 400))
    r, p2 = PILOT_R, FAR_P2
    tasks = []
    for p1 in FAR_FINE:
        for i in range(1, 5):
            name = f"{tag(r, p2)}_front_x{p1:.4f}_s{i}"
            tasks.append((name, "-", strip(name, model(p1, p2, r), 2048, 4096, int(1e5 / r), next(sd), 4000)))
    write("farB", tasks)


def farC():
    """p2 = 0.4, bulk L = 2048 as in pilotC, p1 = 0.9780 ... 0.9805."""
    sd = iter(seeds(2026112009, 400))
    r, p2 = PILOT_R, FAR_P2
    tasks = []
    for p1 in FAR_FINE[1:7]:
        for i in range(1, 5):
            name = f"{tag(r, p2)}_bulk_x{p1:.4f}_L2048_s{i}"
            tasks.append((name, "0.02", bulk(name, model(p1, p2, r), 2048, int(2e5 / r), next(sd), 4000)))
    write("farC", tasks)


def edgeA():
    """p1 = 1 (the edge of the square, where a site with one disagreeing neighbour never flips),
    p2 scanned.  map0: stationary at p2 = 0.36 (rho 0.213, chi 200 at L = 512), decays at 0.38.
    Bulk only, protocol of pilotA; steps of 0.001 in p2 from 0.365 to 0.376."""
    sd = iter(seeds(2026112010, 400))
    r = PILOT_R
    grid = [0.30, 0.32, 0.34, 0.35, 0.355, 0.36, 0.362, 0.364] + [round(0.365 + 0.001 * k, 3) for k in range(12)]
    tasks = []
    for p2 in grid:
        for i in range(1, 9):
            name = f"{tag_x(r, 1.0)}_bulk_y{p2:.4f}_L1024_s{i}"
            tasks.append((name, "0.02", bulk(name, model(1.0, p2, r), 1024, int(2e5 / r), next(sd), 4000)))
    write("edgeA", tasks)


def maptest():
    """Eight short runs (L = 128, 2e4 steps) for testing the runner and the cluster job."""
    sd = iter(seeds(2026112099, 20))
    r = PILOT_R
    tasks = []
    for p1 in (0.90, 0.95):
        for i in (1, 2):
            name = f"{tag(r, 0.4)}_bulk_x{p1:.4f}_L128_s{i}"
            tasks.append((name, "0.02", bulk(name, model(p1, 0.4, r), 128, 20000, next(sd), 400)))
            name = f"{tag(r, 0.4)}_front_x{p1:.4f}_s{i}"
            tasks.append((name, "-", strip(name, model(p1, 0.4, r), 128, 256, 20000, next(sd), 2000)))
    write("maptest", tasks)


if __name__ == "__main__":
    {"scan0": scan0, "scan1": scan1, "pilotA": pilotA, "pilotB": pilotB, "pilotC": pilotC,
     "map0": map0, "maptest": maptest, "farA": farA, "farB": farB, "farC": farC, "edgeA": edgeA}[sys.argv[1]]()
