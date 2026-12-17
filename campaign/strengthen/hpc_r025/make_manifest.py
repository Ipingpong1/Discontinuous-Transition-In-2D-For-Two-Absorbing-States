"""Task manifest of the large-lattice series at update probability r = 1/4 (GPU backend, dnsim v1.5).

    python3 make_manifest.py            writes manifest.tsv (family, name, args)
    python3 make_manifest.py --test     writes manifest_test.tsv: the same families at L = 256, 512
                                        and short times, for a dry run on the workstation

Model: p = alpha = 1/2, flip probability r w(j) with w(j) = (1 - p) alpha R(j) + p j / 8 + q [j = 2],
as in make_tasks.py of the parent directory (same flip tables, digit for digit).  Times: T steps
are physical time r T.  Paths in args are relative to the run directory (RUNROOT/out).

Families
  pilot        one short run per lattice size: throughput, storage and pipeline check
  r025_L4096   r = 1/4, ten q around the reversal q*(1/4) = 0.03971(1), four runs, physical time 3e6
  r025_L8192   the same at L = 8192
  r025_L16384  q = 0.03968, 0.03972, 0.03976, four runs, physical time 3e6
  xi_r         optional: L = 8192 at the reversal and 0.1% above it for r = 1, 3/4, 1/2 (physical
               time 1.5e6), for the correlation length at the reversal as a function of r

Order inside a family: run index first, then distance from the reversal, so that an unfinished
family still holds complete groups of runs at the central probabilities.
Seeds: numpy SeedSequence with a fixed entropy per family, as in the workstation campaigns.
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RULE = ["--rule", "B3678/S34678"]
QSTAR = {0.25: 0.03971, 0.5: 0.04138, 0.75: 0.04349, 1.0: 0.04594}
ENTROPY = {"pilot": 2026111600, "r025_L4096": 2026111601, "r025_L8192": 2026111602,
           "r025_L16384": 2026111603, "xi_r": 2026111604}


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


def rtag(r):
    return f"{r:g}"


def bulk(name, r, q, L, T, seed, every, snap_every, ckpt_every):
    return (RULE + ftab(w_main(0.5, 0.5, float(q), r)) +
            ["--L", str(L), "--T", str(T), "--every", str(every), "--ppd", "20", "--stop-absorbed",
             "--seed", str(seed), "--out", f"{name}.txt",
             "--snap", f"{name}.snap", "--snap-every", str(snap_every), "--snap-from", str(snap_every),
             "--ckpt", f"{name}.ckpt", "--ckpt-every", str(ckpt_every), "--resume"])


def family(fam, r, qs, L, runs, rt, test):
    """rt: physical time.  Output every rt = 3000, snapshot every rt = 1e5 (every rt = rt/4 in a test)."""
    T = int(round(rt / r))
    every = int(round(3000 / r)) if not test else max(1, T // 200)
    snap_every = min(int(round(1e5 / r)), T // 4) if not test else T // 4   # at least four snapshots (pilot)
    # checkpoint interval: a few minutes of GPU time at 5e11 site updates per second
    ckpt_every = max(every, int(1.0e14 / (L * L)) // every * every) if not test else T // 2
    sd = iter(seeds(ENTROPY[fam] + (7 if test else 0) + int(1000 * r), len(qs) * runs))
    tasks = []
    for q in qs:
        for s in range(1, runs + 1):
            name = f"{fam}_r{rtag(r)}_q{q}_L{L}_s{s}"
            tasks.append((s, abs(float(q) - QSTAR[r]), fam, name,
                          bulk(name, r, q, L, T, next(sd), every, snap_every, ckpt_every)))
    return tasks


def main():
    test = "--test" in sys.argv
    QS = ("0.03960", "0.03964", "0.03968", "0.03970", "0.03972", "0.03974", "0.03976", "0.03980", "0.03984",
          "0.03992")
    QC = ("0.03968", "0.03972", "0.03976")
    if test:
        sizes = {"r025_L4096": 256, "r025_L8192": 512, "r025_L16384": 512}
        rt, rt_x, runs, QS = 5000, 5000, 2, QS[2:7:2]
    else:
        sizes = {"r025_L4096": 4096, "r025_L8192": 8192, "r025_L16384": 16384}
        rt, rt_x, runs = 3.0e6, 1.5e6, 4
    tasks = []
    # pilot: 2% of the production length at each size
    for i, (fam, L) in enumerate(sizes.items()):
        t = family("pilot", 0.25, ("0.03976",), L, 1, rt / 50, test)
        if i < 2 or not test:
            tasks += [(i, d, f, n, a) for (_, d, f, n, a) in t]
    for fam, L in sizes.items():
        tasks += family(fam, 0.25, QC if fam.endswith("16384") else QS, L, runs, rt, test)
    Lx = 512 if test else 8192
    for r, qs in ((1.0, ("0.04594", "0.04598")), (0.75, ("0.04350", "0.04354")), (0.5, ("0.04138", "0.04142"))):
        tasks += family("xi_r", r, qs, Lx, runs, rt_x, test)
    # order: family blocks in the order above, inside a family by run index and distance from the reversal
    order = {}
    for t in tasks:
        order.setdefault(t[2], len(order))
    tasks.sort(key=lambda t: (order[t[2]], t[0], t[1]))
    names = [t[3] for t in tasks]
    assert len(set(names)) == len(names), "duplicate task names"
    out = HERE / ("manifest_test.tsv" if test else "manifest.tsv")
    with open(out, "w") as f:
        f.write("family\tname\targs\n")
        for _, _, fam, name, args in tasks:
            f.write(f"{fam}\t{name}\t{' '.join(args)}\n")
    count = {}
    for t in tasks:
        count[t[2]] = count.get(t[2], 0) + 1
    print(out.name, len(tasks), "tasks:", ", ".join(f"{k} {v}" for k, v in count.items()))


if __name__ == "__main__":
    main()
