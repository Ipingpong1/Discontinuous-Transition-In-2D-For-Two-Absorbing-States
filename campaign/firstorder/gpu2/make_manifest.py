"""Task manifest of the second batch of first-order tests at r = 1 (GPU backend, dnsim v1.5).

    python3 make_manifest.py            writes manifest.tsv (family, name, args) and inits.tsv
                                        (family, name, source checkpoint, discs)
    python3 make_manifest.py --test     the same families at L = 8192 with short times, sources taken
                                        from the scan (dry run on the workstation)

Model and flip tables as in gpu/make_manifest.py (p = alpha = 1/2, r = 1).  Every run starts from a
stationary state of the active phase on 16384^2 sites (final checkpoint, t = 5e6, of a run of the
series seeds_L16384), written with time 0 by prep_init.py, and uses its own seed.

Families
  dropbig   test 5 near the reversal: discs of an absorbing state of radius R cut into a stationary
            state of q = 0.04592 and run at q = 0.04593, where the planar front speed -0.64(15)e-4
            sites per step and D = 0.207 predict a critical radius of 3200 (2600-4200) sites:
            R = 2000, 3000 (four discs, states 0 1 1 0), 4000, 5000 (two discs on the diagonal),
            5e6 steps; and R = 3000 at q = 0.04594 from a state of q = 0.04596 (curvature alone)
  quench    test 4: a stationary state of q = 0.04596 run at q = 0.04582 ... 0.04590 (seven values),
            two states each; snapshots every 1e5 steps (block maps for counting droplets, and the
            structure factor)
Order inside quench: state 1 for every q first, the central values first.
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RULE = ["--rule", "B3678/S34678"]
ENTROPY = {"dropbig": 2026112120, "quench": 2026112121}


def seeds(entropy, n):
    s = np.random.SeedSequence(entropy).generate_state(n, dtype=np.uint64)
    return [int(x % (10 ** 12)) + 10 ** 11 for x in s]


def ftab(q):
    R = {3, 6, 7, 8}
    w = [0.25 * (j in R) + 0.5 * j / 8 + (q if j == 2 else 0.0) for j in range(9)]
    row0 = ",".join(f"{x:.9g}" for x in w)
    row1 = ",".join(f"{x:.9g}" for x in reversed(w))
    return ["--ftab", f"{row0};{row1}"]


def args(name, q, L, T, seed, snap_every):
    every = 3000
    ckpt_every = max(every, int(1.0e14 / (L * L)) // every * every)
    return (RULE + ftab(float(q)) +
            ["--L", str(L), "--T", str(T), "--every", str(every), "--ppd", "20", "--seed", str(seed),
             "--out", f"{name}.txt", "--snap", f"{name}.snap", "--snap-every", str(snap_every),
             "--load", f"{name}.init.ckpt", "--ckpt", f"{name}.ckpt", "--ckpt-every", str(ckpt_every), "--resume"])


def discs(L, R, n):
    c4 = [(L // 4, L // 4, 0), (3 * L // 4, L // 4, 1), (L // 4, 3 * L // 4, 1), (3 * L // 4, 3 * L // 4, 0)]
    c = c4 if n == 4 else [c4[0], (3 * L // 4, 3 * L // 4, 1)]
    return ";".join(f"{x},{y},{R},{s}" for x, y, s in c)


def main():
    test = "--test" in sys.argv
    L = 8192 if test else 16384
    f = 0.5 if test else 1.0           # radii scale with the lattice in the test
    def src(q, s):
        return (f"scan_L8192_r1_q{q}_L8192_s{s}.ckpt" if test else f"seeds_L16384_r1_q{q}_L16384_s{s}.ckpt")
    tasks, inits = [], []
    sd = iter(seeds(ENTROPY["dropbig"], 8))
    T = 20000 if test else 5000000
    snap = 10000 if test else 100000
    for q, qsrc, R, n, s in (("0.04593", "0.04592", 3000, 4, 1), ("0.04593", "0.04592", 4000, 2, 2),
                             ("0.04593", "0.04592", 2000, 4, 3), ("0.04593", "0.04592", 5000, 2, 4),
                             ("0.04594", "0.04596", 3000, 4, 1)):
        name = f"dropbig_q{q}_R{R}"
        tasks.append(("dropbig", name, args(name, q, L, T, next(sd), snap)))
        inits.append(("dropbig", name, src(qsrc, s), discs(L, int(R * f), n)))
    sd = iter(seeds(ENTROPY["quench"], 32))
    plan = (("0.04586", 6000000), ("0.04584", 3500000), ("0.04588", 10000000), ("0.04582", 2500000),
            ("0.04590", 10000000), ("0.04587", 8000000), ("0.04585", 4500000))
    for s in (1, 2):
        for q, T in plan:
            name = f"quench_q{q}_s{s}"
            tasks.append(("quench", name, args(name, q, L, 20000 if test else T, next(sd), snap)))
            inits.append(("quench", name, src("0.04596", s), "-"))
    names = [t[1] for t in tasks]
    assert len(set(names)) == len(names)
    suffix = "_test" if test else ""
    with open(HERE / f"manifest{suffix}.tsv", "w") as fo:
        fo.write("family\tname\targs\n")
        for fam, name, a in tasks:
            fo.write(f"{fam}\t{name}\t{' '.join(a)}\n")
    with open(HERE / f"inits{suffix}.tsv", "w") as fo:
        fo.write("family\tname\tsrc\tdiscs\n")
        for row in inits:
            fo.write("\t".join(row) + "\n")
    if not test:      # task list in the format of drop/analyze_drop.py (name, q, L, src, T, snap_every, seed, discs)
        arg = {name: a for _, name, a in tasks}
        with open(HERE / "tasks_dropbig.tsv", "w") as fo:
            fo.write("name\tq\tL\tsrc\tT\tsnap_every\tseed\tdiscs\n")
            for fam, name, src_, d in inits:
                if fam == "dropbig":
                    x = arg[name]
                    fo.write(f"{name}\t{name.split('_q')[1].split('_')[0]}\t{L}\t{src_}\t{x[x.index('--T') + 1]}\t"
                             f"{x[x.index('--snap-every') + 1]}\t{x[x.index('--seed') + 1]}\t{d}\n")
    print(f"manifest{suffix}.tsv", len(tasks), "tasks")


if __name__ == "__main__":
    main()
