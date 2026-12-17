"""CPU task lists for the first-order tests at r = 1 (dnsim v1.5, campaign/round2/dnsim.c).

    python3 make_tasks.py lifeA      test 3: lifetime of the active phase against lattice size at the
                                     front reversal, q = 0.04594
    python3 make_tasks.py lifeB      the same at q = 0.04590 (q* - 4e-5)
    python3 make_tasks.py lifeC      the same at q = 0.04598 (q* + 4e-5)
    python3 make_tasks.py lifeD      lifetime turnover below the reversal (series H3 of campaign/final,
                                     2026-12-01): q = 0.04586, L = 64 ... 1024, at most 1e8 steps
    python3 make_tasks.py lifeE      the same at q = 0.04588, L = 64 ... 512 (larger lattices run on the
                                     GPU: family h3_life of campaign/final)
    python3 make_tasks.py lifetest   a few short runs, to test the job scripts

Model: p = alpha = 1/2, fully parallel update, flip probability
w(j) = (1 - p) alpha R(j) + p j / 8 + q [j = 2] (flip tables as in strengthen/make_tasks.py).
Front reversal q* = 0.04594(2).

lifeA, lifeB, lifeC: torus L x L, L = 64 ... 512 in steps of 64, random initial condition of
density 1/2, 64 runs for each size, at most 2e7 steps (one campaign per q, so that each can be
one cluster job).  A run ends when it is
absorbed, or when the runner sees its interface density below 0.02 (the decay has then been
recorded); runs that are still active at 2e7 steps are censored.  With a line tension between the
active and absorbing phases the lifetime grows exponentially with L at the reversal; at a
generalized-voter point it grows as L^2 ln L.

Each call writes <campaign>/manifest.tsv (name, stop_rho, args) for run_pool.py; the largest
lattices come first, so that the queue ends with the short runs.
Seeds come from a numpy SeedSequence whose entropy is fixed per campaign.
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RULE = ["--rule", "B3678/S34678"]


def seeds(entropy, n):
    s = np.random.SeedSequence(entropy).generate_state(n, dtype=np.uint64)
    return [int(x % (10 ** 12)) + 10 ** 11 for x in s]


def ftab(w):
    row0 = ",".join(f"{x:.9g}" for x in w)
    row1 = ",".join(f"{x:.9g}" for x in reversed(w))
    return ["--ftab", f"{row0};{row1}"]


def w_main(p, alpha, q, r=1.0):
    R = {3, 6, 7, 8}
    return [r * ((1 - p) * alpha * (j in R) + p * j / 8 + (q if j == 2 else 0.0)) for j in range(9)]


def bulk(name, q, L, T, seed, every):
    return RULE + ftab(w_main(0.5, 0.5, float(q))) + [
        "--L", str(L), "--T", str(T), "--every", str(every), "--ppd", "20",
        "--stop-absorbed", "--seed", str(seed), "--out", f"out/{name}.txt"]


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


def life(campaign, entropy, qs, sizes, runs, T):
    sd = {}
    it = iter(seeds(entropy, len(qs) * len(sizes) * runs))
    for q in qs:                       # seeds assigned in a fixed order, independent of the queue order
        for L in sizes:
            for i in range(1, runs + 1):
                sd[(q, L, i)] = next(it)
    tasks = []
    for L in sorted(sizes, reverse=True):
        every = 1000 if L <= 128 else 5000
        for i in range(1, runs + 1):
            for q in qs:
                name = f"life_q{q}_L{L}_s{i}"
                tasks.append((name, "0.02", bulk(name, q, L, T, sd[(q, L, i)], every)))
    write(campaign, tasks)


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else ""
    LIFE = {"lifeA": (2026112110, "0.04594"), "lifeB": (2026112111, "0.04590"), "lifeC": (2026112112, "0.04598")}
    if what in LIFE:
        life(what, LIFE[what][0], (LIFE[what][1],), (64, 128, 192, 256, 320, 384, 448, 512), 64, 20000000)
    elif what == "lifeD":
        life("lifeD", 2026120110, ("0.04586",), (64, 128, 192, 256, 384, 512, 768, 1024), 64, 100000000)
    elif what == "lifeE":
        life("lifeE", 2026120111, ("0.04588",), (64, 128, 192, 256, 384, 512), 64, 100000000)
    elif what == "lifetest":
        life("lifetest", 2026112119, ("0.04594",), (64, 128), 4, 20000)
    else:
        sys.exit(__doc__)
