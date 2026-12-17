"""Task manifest of the first-order tests on large lattices at r = 1 (GPU backend, dnsim v1.5).

    python3 make_manifest.py            writes manifest.tsv (family, name, args)
    python3 make_manifest.py --test     writes manifest_test.tsv: the same families at L = 256, 512
                                        and short times, for a dry run on the workstation

Model: p = alpha = 1/2, fully parallel update (r = 1), flip probability
w(j) = (1 - p) alpha R(j) + p j / 8 + q [j = 2], as in strengthen/make_tasks.py and
strengthen/hpc_r025/make_manifest.py (same flip tables, digit for digit).  Front reversal
q* = 0.04594(2); extrapolated divergence of the susceptibility q_s = 0.0457.

Families
  pilot         one short run per lattice size at q = 0.04594: throughput, storage, pipeline check
  scan_L8192    test 1: L = 8192, q = 0.04580 ... 0.04600 in steps of 2e-5 (11 values), 8 runs,
                5e6 steps; snapshots every 1e5 steps for the structure factor (chi, xi)
  seeds_L16384  test 2: L = 16384, q = 0.04592 and 0.04596 (q* -+ 2e-5), 16 runs, 5e6 steps
                (the v2 GPU series has 4 runs at each of these, without snapshots)

Order inside a family: run index first, then distance from the reversal, so that an unfinished
family still holds complete groups of runs at the central probabilities.
Seeds: numpy SeedSequence with a fixed entropy per family.
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RULE = ["--rule", "B3678/S34678"]
QSTAR = 0.04594
ENTROPY = {"pilot": 2026112100, "scan_L8192": 2026112101, "seeds_L16384": 2026112102}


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


def bulk(name, q, L, T, seed, every, snap_every, ckpt_every):
    return (RULE + ftab(w_main(0.5, 0.5, float(q))) +
            ["--L", str(L), "--T", str(T), "--every", str(every), "--ppd", "20", "--stop-absorbed",
             "--seed", str(seed), "--out", f"{name}.txt",
             "--snap", f"{name}.snap", "--snap-every", str(snap_every), "--snap-from", str(snap_every),
             "--ckpt", f"{name}.ckpt", "--ckpt-every", str(ckpt_every), "--resume"])


def family(fam, qs, L, runs, T, test):
    """Output every 3000 steps, snapshot every 1e5 steps (every T/4 in a test or a pilot)."""
    every = 3000 if not test else max(1, T // 200)
    snap_every = min(100000, T // 4) if not test else T // 4       # at least four snapshots
    # checkpoint interval: a few minutes of GPU time at 5e11 site updates per second
    ckpt_every = max(every, int(1.0e14 / (L * L)) // every * every) if not test else T // 2
    sd = iter(seeds(ENTROPY[fam] + (7 if test else 0), len(qs) * runs))
    tasks = []
    for q in qs:
        for s in range(1, runs + 1):
            name = f"{fam}_r1_q{q}_L{L}_s{s}"
            tasks.append((s, abs(float(q) - QSTAR), fam, name,
                          bulk(name, q, L, T, next(sd), every, snap_every, ckpt_every)))
    return tasks


def main():
    test = "--test" in sys.argv
    QS = tuple(f"{0.04580 + 0.00002 * i:.5f}" for i in range(11))
    QC = ("0.04592", "0.04596")
    if test:
        sizes, T, runs8, runs16, QS = {"scan_L8192": 256, "seeds_L16384": 512}, 5000, 2, 2, QS[5:8]
    else:
        sizes, T, runs8, runs16 = {"scan_L8192": 8192, "seeds_L16384": 16384}, 5000000, 8, 16
    tasks = []
    for i, L in enumerate(sizes.values()):                     # pilot: 2% of the production length
        tasks += [(i, d, f, n, a) for (_, d, f, n, a) in family("pilot", ("0.04594",), L, 1, T // 50, test)]
    tasks += family("scan_L8192", QS, sizes["scan_L8192"], runs8, T, test)
    tasks += family("seeds_L16384", QC, sizes["seeds_L16384"], runs16, T, test)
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
