"""Task lists for the local strengthening campaigns (workstation, dnsim v1.3).

    python3 make_tasks.py eta      second rule: fronts, bulk density and susceptibility
    python3 make_tasks.py lazy     reduced synchrony at p = alpha = 1/2 (r = 1/2, 1/8, 1/16)
    python3 make_tasks.py qstar16  16-run axial front reversal at p = alpha = 1/2, L = 2048
    python3 make_tasks.py p09      voter weight p = 0.9: fronts, bulk density and susceptibility
    python3 make_tasks.py p09b     voter weight p = 0.9: L = 2048, 2e6 steps near the reversal

Each call writes <campaign>/manifest.tsv (name, stop_rho, args).  Paths in args are
relative to the campaign directory, which is the working directory of every run.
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
    """Explicit self-complementary flip table from w(j), j = 0..8."""
    row0 = ",".join(f"{x:.9g}" for x in w)
    row1 = ",".join(f"{x:.9g}" for x in reversed(w))
    return ["--ftab", f"{row0};{row1}"]


def w_main(p, alpha, q, r=1.0):
    R = {3, 6, 7, 8}
    return [r * ((1 - p) * alpha * (j in R) + p * j / 8 + (q if j == 2 else 0.0)) for j in range(9)]


def w_eta(alpha, eta):
    R = {3, 6, 7, 8}
    return [0.0 if j == 0 else (alpha if j in R else eta) for j in range(9)]


def bulk(name, model, L, T, seed, every=500):
    return RULE + model + ["--L", str(L), "--T", str(T), "--every", str(every), "--ppd", "20",
                           "--stop-absorbed", "--seed", str(seed), "--out", f"out/{name}.txt"]


def strip(name, model, Lx, Ly, T, seed, every):
    return RULE + model + ["--Lx", str(Lx), "--Ly", str(Ly), "--T", str(T), "--init", "strip:0.5:0.5",
                           "--bg", "0", "--every", str(every), "--ppd", "10", "--stop-absorbed",
                           "--profile", f"out/{name}.prof", "--seed", str(seed), "--out", f"out/{name}.txt"]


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


def eta():
    sd = iter(seeds(2026111302, 400))
    tasks = []
    # strip fronts: Lx 2048, Ly 4096, 5e5 steps, 4 runs
    for e in ("0.01290", "0.01296", "0.01302", "0.01308", "0.01316"):
        for s in range(1, 5):
            name = f"eta_front_e{e}_Lx2048_Ly4096_s{s}"
            tasks.append((name, "-", strip(name, ftab(w_eta(0.5, float(e))), 2048, 4096, 500_000, next(sd), 4000)))
    # bulk: L 1024, 1e6 steps, 8 runs; stop after decay
    for e in ("0.01300", "0.01305", "0.01312", "0.01322", "0.01337", "0.01360", "0.01395", "0.01450"):
        for s in range(1, 9):
            name = f"eta_bulk_e{e}_L1024_s{s}"
            tasks.append((name, "0.08", bulk(name, ftab(w_eta(0.5, float(e))), 1024, 1_000_000, next(sd))))
    write("eta", tasks)


def eta2():
    """Second series for the second rule: the first one lay entirely above the front reversal."""
    sd = iter(seeds(2026111308, 400))
    tasks = []
    for e in ("0.01268", "0.01274", "0.01280", "0.01286"):
        for s in range(1, 5):
            name = f"eta_front_e{e}_Lx2048_Ly4096_s{s}"
            tasks.append((name, "-", strip(name, ftab(w_eta(0.5, float(e))), 2048, 4096, 500_000, next(sd), 4000)))
    for e in ("0.01270", "0.01276", "0.01282", "0.01286", "0.01290", "0.01295"):
        for s in range(1, 9):
            name = f"eta_bulk_e{e}_L1024_s{s}"
            tasks.append((name, "0.08", bulk(name, ftab(w_eta(0.5, float(e))), 1024, 1_000_000, next(sd))))
    write("eta2", tasks)


def eta3():
    """Second rule: long runs on a larger lattice just above the front reversal (stationarity check)."""
    sd = iter(seeds(2026111311, 400))
    tasks = []
    for e in ("0.01286", "0.01290"):
        for s in range(1, 5):
            name = f"eta_bulk_e{e}_L2048_s{s}"
            tasks.append((name, "0.08", bulk(name, ftab(w_eta(0.5, float(e))), 2048, 2_000_000, next(sd), every=1000)))
    write("eta3", tasks)


def lazy():
    sd = iter(seeds(2026111303, 400))
    tasks = []
    # strip fronts over physical time r T = 5e4
    plan = [("0.5", 2048, 4096, 3, ("0.0390", "0.0396", "0.0402", "0.0408", "0.0414")),
            ("0.125", 1024, 2048, 4, ("0.0386", "0.0391", "0.0396", "0.0401", "0.0406")),
            ("0.0625", 1024, 2048, 4, ("0.0386", "0.0391", "0.0396", "0.0401", "0.0406"))]
    for r, Lx, Ly, n, qs in plan:
        T = int(round(50_000 / float(r)))
        for q in qs:
            for s in range(1, n + 1):
                name = f"lazy_front_r{r}_q{q}_Lx{Lx}_Ly{Ly}_s{s}"
                tasks.append((name, "-", strip(name, ftab(w_main(0.5, 0.5, float(q), float(r))), Lx, Ly, T,
                                               next(sd), max(500, int(round(500 / float(r)))))))
    # bulk over physical time 1e5
    for r in ("0.5", "0.125", "0.0625"):
        T = int(round(100_000 / float(r)))
        for q in ("0.0392", "0.0400", "0.0404", "0.0412"):
            for s in range(1, 3):
                name = f"lazy_bulk_r{r}_q{q}_L1024_s{s}"
                tasks.append((name, "-", bulk(name, ftab(w_main(0.5, 0.5, float(q), float(r))), 1024, T, next(sd),
                                              every=max(500, int(round(500 / float(r)))))))
    write("lazy", tasks)


def lazy2(q16=("0.0377", "0.0380", "0.0383")):
    """Corrected reduced-synchrony grids: the first series did not bracket the reversal."""
    sd = iter(seeds(2026111309, 400))
    tasks = []
    plan = [("0.5", 2048, 4096, 4, ("0.0411", "0.0414", "0.0417", "0.0420")),
            ("0.125", 1024, 2048, 4, ("0.0381", "0.0384", "0.0387", "0.0390")),
            ("0.0625", 1024, 2048, 4, tuple(q16))]
    for r, Lx, Ly, n, qs in plan:
        T = int(round(50_000 / float(r)))
        for q in qs:
            for s in range(1, n + 1):
                name = f"lazy_front_r{r}_q{q}_Lx{Lx}_Ly{Ly}_s{s}"
                tasks.append((name, "-", strip(name, ftab(w_main(0.5, 0.5, float(q), float(r))), Lx, Ly, T,
                                               next(sd), max(500, int(round(500 / float(r)))))))
    T = int(round(100_000 / 0.5))
    for q in ("0.0418", "0.0426", "0.0438"):
        for s in range(1, 3):
            name = f"lazy_bulk_r0.5_q{q}_L1024_s{s}"
            tasks.append((name, "-", bulk(name, ftab(w_main(0.5, 0.5, float(q), 0.5)), 1024, T, next(sd), every=1000)))
    write("lazy2", tasks)


def lazy3():
    """Density and susceptibility scan at r = 1/8, close to the continuous-time limit."""
    sd = iter(seeds(2026111310, 400))
    tasks = []
    r = 0.125
    T = int(round(200_000 / r))
    for q in ("0.0388", "0.0390", "0.0392", "0.0395", "0.0400", "0.0406", "0.0414", "0.0425"):
        for s in range(1, 9):
            name = f"lazy_bulk_r0.125_q{q}_L1024_s{s}"
            tasks.append((name, "0.05", bulk(name, ftab(w_main(0.5, 0.5, float(q), r)), 1024, T, next(sd), every=4000)))
    tasks.sort(key=lambda t: (int(t[0].rsplit("_s", 1)[1]), t[0]))
    write("lazy3", tasks)


def lazy4():
    """Density and susceptibility scans at r = 1/2 and 1/4, and fronts at r = 1/4 with the same protocol."""
    sd = iter(seeds(2026111312, 600))
    tasks = []
    for r, qs in (("0.5", ("0.0414", "0.0416", "0.0418", "0.0421", "0.0425", "0.0430", "0.0438", "0.0450")),
                  ("0.25", ("0.0398", "0.0400", "0.0402", "0.0405", "0.0409", "0.0414", "0.0422", "0.0434"))):
        T = int(round(200_000 / float(r)))
        for q in qs:
            for s in range(1, 9):
                name = f"lazy_bulk_r{r}_q{q}_L1024_s{s}"
                tasks.append((name, "0.05", bulk(name, ftab(w_main(0.5, 0.5, float(q), float(r))), 1024, T, next(sd),
                                                 every=int(round(500 / float(r))))))
    tasks.sort(key=lambda t: (int(t[0].rsplit("_s", 1)[1]), t[0]))
    fronts = []
    T = int(round(50_000 / 0.25))
    for q in ("0.0391", "0.0394", "0.0397", "0.0400", "0.0403"):
        for s in range(1, 5):
            name = f"lazy_front_r0.25_q{q}_Lx2048_Ly4096_s{s}"
            fronts.append((name, "-", strip(name, ftab(w_main(0.5, 0.5, float(q), 0.25)), 2048, 4096, T, next(sd), 2000)))
    write("lazy4", fronts + tasks)


def lazy5():
    """r = 3/4: fronts and a density and susceptibility scan, between the synchronous rule and r = 1/2."""
    sd = iter(seeds(2026111313, 600))
    r = 0.75
    fronts, tasks = [], []
    T = int(round(50_000 / r))
    for q in ("0.0428", "0.0432", "0.0436", "0.0440", "0.0444"):
        for s in range(1, 5):
            name = f"lazy_front_r0.75_q{q}_Lx2048_Ly4096_s{s}"
            fronts.append((name, "-", strip(name, ftab(w_main(0.5, 0.5, float(q), r)), 2048, 4096, T, next(sd), 667)))
    T = int(round(200_000 / r))
    for q in ("0.0430", "0.0434", "0.0437", "0.0440", "0.0443", "0.0447", "0.0452", "0.0458", "0.0466", "0.0478"):
        for s in range(1, 9):
            name = f"lazy_bulk_r0.75_q{q}_L1024_s{s}"
            tasks.append((name, "0.05", bulk(name, ftab(w_main(0.5, 0.5, float(q), r)), 1024, T, next(sd), every=667)))
    tasks.sort(key=lambda t: (int(t[0].rsplit("_s", 1)[1]), t[0]))
    write("lazy5", fronts + tasks)


def lazy6():
    """r = 1 control with the protocol of the reduced-synchrony series (same sizes, physical times, table path),
    and r = 0.9 and 0.6 to bracket the update probability at which the two thresholds separate."""
    sd = iter(seeds(2026111314, 900))
    fronts, tasks = [], []
    grids = (("1", 1.0, ("0.0452", "0.0456", "0.0460", "0.0464", "0.0468"),
              ("0.0460", "0.0462", "0.0465", "0.0468", "0.0472", "0.0477", "0.0483", "0.0491", "0.0503", "0.0520")),
             ("0.9", 0.9, ("0.0441", "0.0445", "0.0449", "0.0453", "0.0457"),
              ("0.0446", "0.0448", "0.0450", "0.0453", "0.0456", "0.0460", "0.0465", "0.0471", "0.0479", "0.0491")),
             ("0.6", 0.6, ("0.0413", "0.0417", "0.0421", "0.0425", "0.0429"),
              ("0.0420", "0.0422", "0.0424", "0.0427", "0.0430", "0.0434", "0.0439", "0.0445", "0.0453", "0.0465")))
    for tag, r, qf, qb in grids:
        every = int(round(500 / r))
        for q in qf:
            for s in range(1, 5):
                name = f"lazy_front_r{tag}_q{q}_Lx2048_Ly4096_s{s}"
                fronts.append((name, "-", strip(name, ftab(w_main(0.5, 0.5, float(q), r)), 2048, 4096,
                                                int(round(50_000 / r)), next(sd), every)))
        for q in qb:
            for s in range(1, 9):
                name = f"lazy_bulk_r{tag}_q{q}_L1024_s{s}"
                tasks.append((name, "0.05", bulk(name, ftab(w_main(0.5, 0.5, float(q), r)), 1024,
                                                 int(round(200_000 / r)), next(sd), every=every)))
    rank = {"1": 0, "0.9": 1, "0.6": 2}
    key = lambda t: (rank[t[0].split("_r")[1].split("_q")[0]], int(t[0].rsplit("_s", 1)[1]), t[0])
    write("lazy6", sorted(fronts, key=key) + sorted(tasks, key=key))


def lazy7():
    """Is the bulk active phase stationary at the front-reversal point?  Random starts at the two ends of the
    range of q*(r) found from the front windows, followed to physical time 5e5 at two sizes."""
    sd = iter(seeds(2026111315, 400))
    tasks = []
    plan = (("0.9", 0.9, "0.04483", "0.04495"), ("0.75", 0.75, "0.04345", "0.04362"),
            ("0.6", 0.6, "0.04197", "0.04218"), ("0.5", 0.5, "0.04128", "0.04134"))
    for tag, r, qlo, qhi in plan:
        T, every = int(round(500_000 / r)), int(round(500 / r))
        for q, L, n in ((qlo, 1024, 8), (qhi, 1024, 8), (qhi, 2048, 4)):
            for s in range(1, n + 1):
                name = f"lazy_star_r{tag}_q{q}_L{L}_s{s}"
                tasks.append((name, "0.05", bulk(name, ftab(w_main(0.5, 0.5, float(q), r)), L, T, next(sd), every=every)))
    tasks.sort(key=lambda t: (-int(t[0].split("_L")[1].split("_s")[0]), int(t[0].rsplit("_s", 1)[1]), t[0]))
    write("lazy7", tasks)


def lazy8():
    """r = 3/4 with the long protocol of the p = 0.9 series: strips and bulk runs of 1e6 steps (physical time 7.5e5)."""
    sd = iter(seeds(2026111317, 400))
    r = 0.75
    tasks = []
    for q in ("0.04346", "0.04354", "0.04362", "0.04370"):
        for s in range(1, 5):
            name = f"long_front_r0.75_q{q}_Lx2048_Ly4096_s{s}"
            tasks.append((name, "-", strip(name, ftab(w_main(0.5, 0.5, float(q), r)), 2048, 4096, 1_000_000, next(sd), 5000)))
    for q in ("0.04338", "0.04346", "0.04354", "0.04362", "0.04370", "0.04380", "0.04395", "0.04415", "0.04440",
              "0.04480", "0.04530", "0.04600", "0.04700", "0.04800"):
        for s in range(1, 9):
            name = f"long_bulk_r0.75_q{q}_L1024_s{s}"
            tasks.append((name, "0.05", bulk(name, ftab(w_main(0.5, 0.5, float(q), r)), 1024, 1_000_000, next(sd), every=1000)))
    write("lazy8", tasks)


def lazy9():
    """r = 1/2 with the long protocol of lazy8 and the same physical time (7.5e5): strips and bulk runs of 1.5e6 steps."""
    sd = iter(seeds(2026111319, 400))
    r = 0.5
    tasks = []
    for q in ("0.04128", "0.04136", "0.04144", "0.04152"):
        for s in range(1, 5):
            name = f"long_front_r0.5_q{q}_Lx2048_Ly4096_s{s}"
            tasks.append((name, "-", strip(name, ftab(w_main(0.5, 0.5, float(q), r)), 2048, 4096, 1_500_000, next(sd), 7500)))
    for q in ("0.04120", "0.04128", "0.04136", "0.04144", "0.04152", "0.04162", "0.04176", "0.04195", "0.04220",
              "0.04255", "0.04300", "0.04370", "0.04460", "0.04560"):
        for s in range(1, 9):
            name = f"long_bulk_r0.5_q{q}_L1024_s{s}"
            tasks.append((name, "0.05", bulk(name, ftab(w_main(0.5, 0.5, float(q), r)), 1024, 1_500_000, next(sd), every=1500)))
    write("lazy9", tasks)


def lazy10():
    """r = 1/2 near the long-protocol reversal: more strip runs (eight in all at q = 0.04136, 0.04140, 0.04144,
    with the four of lazy9 at the outer two) and bulk runs at L = 2048, all of 1.5e6 steps (physical time 7.5e5)."""
    sd = iter(seeds(2026111320, 400))
    r = 0.5
    tasks = []
    for q in ("0.04144", "0.04152", "0.04136"):
        for s in range(1, 5):
            name = f"long_bulk_r0.5_q{q}_L2048_s{s}"
            tasks.append((name, "0.05", bulk(name, ftab(w_main(0.5, 0.5, float(q), r)), 2048, 1_500_000, next(sd), every=1500)))
    for q, first, last in (("0.04140", 1, 8), ("0.04136", 5, 8), ("0.04144", 5, 8)):
        for s in range(first, last + 1):
            name = f"long_front_r0.5_q{q}_Lx2048_Ly4096_s{s}"
            tasks.append((name, "-", strip(name, ftab(w_main(0.5, 0.5, float(q), r)), 2048, 4096, 1_500_000, next(sd), 7500)))
    write("lazy10", tasks)


def lazy11():
    """r = 1/4 with the long protocol of lazy8 and lazy9 and the same physical time (7.5e5): runs of 3e6 steps."""
    sd = iter(seeds(2026111321, 400))
    r = 0.25
    tasks = []
    for q in ("0.03960", "0.03968", "0.03976", "0.03984", "0.03992"):
        for s in range(1, 5):
            name = f"long_front_r0.25_q{q}_Lx2048_Ly4096_s{s}"
            tasks.append((name, "-", strip(name, ftab(w_main(0.5, 0.5, float(q), r)), 2048, 4096, 3_000_000, next(sd), 15000)))
    for q in ("0.03952", "0.03960", "0.03968", "0.03976", "0.03984", "0.03992", "0.04004", "0.04020", "0.04042",
              "0.04075", "0.04120", "0.04185", "0.04270", "0.04370"):
        for s in range(1, 9):
            name = f"long_bulk_r0.25_q{q}_L1024_s{s}"
            tasks.append((name, "0.05", bulk(name, ftab(w_main(0.5, 0.5, float(q), r)), 1024, 3_000_000, next(sd), every=3000)))
    write("lazy11", tasks)


def lazy12():
    """r = 1/2: more bulk runs of the long protocol at the probabilities closest to the reversal, where the
    run-to-run spread of chi limits the extrapolation (24 runs in all at 0.04144-0.04176, 16 at 0.04148 and
    at 0.04195-0.04255, counting the eight of lazy9)."""
    sd = iter(seeds(2026111322, 400))
    r = 0.5
    tasks = []
    for q, first, last in (("0.04144", 9, 24), ("0.04148", 1, 16), ("0.04152", 9, 24), ("0.04162", 9, 24),
                           ("0.04176", 9, 24), ("0.04195", 9, 16), ("0.04220", 9, 16), ("0.04255", 9, 16)):
        for s in range(first, last + 1):
            name = f"long_bulk_r0.5_q{q}_L1024_s{s}"
            tasks.append((name, "0.05", bulk(name, ftab(w_main(0.5, 0.5, float(q), r)), 1024, 1_500_000, next(sd), every=1500)))
    write("lazy12", tasks)


def lazy13():
    """r = 1/4 near the long-protocol reversal, as lazy10 for r = 1/2: more strip runs (eight in all at
    q = 0.03968, 0.03972, 0.03976, counting the four of lazy11 at the outer two) and bulk runs at L = 2048,
    all of 3e6 steps (physical time 7.5e5)."""
    sd = iter(seeds(2026111323, 400))
    r = 0.25
    tasks = []
    for q, first, last in (("0.03972", 1, 8), ("0.03968", 5, 8), ("0.03976", 5, 8)):
        for s in range(first, last + 1):
            name = f"long_front_r0.25_q{q}_Lx2048_Ly4096_s{s}"
            tasks.append((name, "-", strip(name, ftab(w_main(0.5, 0.5, float(q), r)), 2048, 4096, 3_000_000, next(sd), 15000)))
    for q in ("0.03976", "0.03984", "0.03968"):
        for s in range(1, 5):
            name = f"long_bulk_r0.25_q{q}_L2048_s{s}"
            tasks.append((name, "0.05", bulk(name, ftab(w_main(0.5, 0.5, float(q), r)), 2048, 3_000_000, next(sd), every=3000)))
    write("lazy13", tasks)


def lazy14():
    """r = 1/4: more bulk runs of the long protocol at the probabilities closest to the reversal, as lazy12 for
    r = 1/2 (24 runs in all at 0.03976-0.04004, 16 at 0.03980 and at 0.04020-0.04075, counting the eight of
    lazy11)."""
    sd = iter(seeds(2026111324, 400))
    r = 0.25
    tasks = []
    for q, first, last in (("0.03976", 9, 24), ("0.03980", 1, 16), ("0.03984", 9, 24), ("0.03992", 9, 24),
                           ("0.04004", 9, 24), ("0.04020", 9, 16), ("0.04042", 9, 16), ("0.04075", 9, 16)):
        for s in range(first, last + 1):
            name = f"long_bulk_r0.25_q{q}_L1024_s{s}"
            tasks.append((name, "0.05", bulk(name, ftab(w_main(0.5, 0.5, float(q), r)), 1024, 3_000_000, next(sd), every=3000)))
    write("lazy14", tasks)


def lazy15():
    """r = 1/4: strip runs between the two probabilities that bracket the reversal (eight at q = 0.03970 and
    eight more at q = 0.03968, sixteen there with lazy11 and lazy13), 3e6 steps as before."""
    sd = iter(seeds(2026111325, 400))
    r = 0.25
    tasks = []
    for q, first, last in (("0.03970", 1, 8), ("0.03968", 9, 16)):
        for s in range(first, last + 1):
            name = f"long_front_r0.25_q{q}_Lx2048_Ly4096_s{s}"
            tasks.append((name, "-", strip(name, ftab(w_main(0.5, 0.5, float(q), r)), 2048, 4096, 3_000_000, next(sd), 15000)))
    write("lazy15", tasks)


def qstar16():
    sd = iter(seeds(2026111304, 400))
    tasks = []
    for q in ("0.04592", "0.04594", "0.04596"):
        for s in range(1, 17):
            name = f"qstar_front_q{q}_L2048_s{s}"
            model = ["--alpha", "0.5", "--voter", "0.5", "--jflip", f"2:{q}"]
            tasks.append((name, "-", strip(name, model, 2048, 2048, 2_000_000, next(sd), 5000)))
    # interleave the probabilities so that a partial series is balanced
    tasks.sort(key=lambda t: (int(t[0].rsplit("_s", 1)[1]), t[0]))
    write("qstar16", tasks)


def p09():
    sd = iter(seeds(2026111305, 400))
    tasks = []
    for q in ("0.01196", "0.01200", "0.01204", "0.01208"):
        for s in range(1, 5):
            name = f"p09_front_q{q}_Lx2048_Ly4096_s{s}"
            model = ["--alpha", "0.5", "--voter", "0.9", "--jflip", f"2:{q}"]
            tasks.append((name, "-", strip(name, model, 2048, 4096, 1_000_000, next(sd), 5000)))
    for q in ("0.01192", "0.01196", "0.01200", "0.01204", "0.01208", "0.01214", "0.01222", "0.01234", "0.01252", "0.01280", "0.01330"):
        for s in range(1, 9):
            name = f"p09_bulk_q{q}_L1024_s{s}"
            model = ["--alpha", "0.5", "--voter", "0.9", "--jflip", f"2:{q}"]
            tasks.append((name, "0.08", bulk(name, model, 1024, 1_000_000, next(sd), every=1000)))
    write("p09", tasks)


def p09b():
    """Voter weight p = 0.9: longer runs on a larger lattice at the front reversal and just above it."""
    sd = iter(seeds(2026111316, 400))
    tasks = []
    model = lambda q: ["--alpha", "0.5", "--voter", "0.9", "--jflip", f"2:{q}"]
    for q in ("0.01204", "0.01208", "0.01200"):
        for s in range(1, 5):
            name = f"p09_bulk_q{q}_L2048_s{s}"
            tasks.append((name, "0.08", bulk(name, model(q), 2048, 2_000_000, next(sd), every=1000)))
    write("p09b", tasks)


def window2():
    """Second lifetime series inside q_s < q < q*: larger size and two intermediate probabilities."""
    sd = iter(seeds(2026111306, 400))
    tasks = []
    model = lambda q: ["--alpha", "0.5", "--voter", "0.5", "--jflip", f"2:{q}"]
    plan = [(2048, ("0.04570", "0.04578", "0.04586"), 8, 2_000_000),
            (1024, ("0.04574", "0.04582"), 8, 2_000_000)]
    for L, qs, n, T in plan:
        for q in qs:
            for s in range(1, n + 1):
                name = f"p0.5_a0.5_j2_q{q}_L{L}_s{s}"
                tasks.append((name, "0.10", bulk(name, model(q), L, T, next(sd))))
    # cheap runs first, so that decays are recorded early
    order = {"0.04570": 0, "0.04574": 1, "0.04578": 2, "0.04582": 3, "0.04586": 4}
    tasks.sort(key=lambda t: order[t[0].split("_q")[1].split("_")[0]])
    write("window2", tasks)


def window3():
    """Third size for the lifetimes below q*: L = 4096 at the two probabilities where every smaller run decayed."""
    sd = iter(seeds(2026111308, 400))
    tasks = []
    model = lambda q: ["--alpha", "0.5", "--voter", "0.5", "--jflip", f"2:{q}"]
    for q in ("0.04570", "0.04578"):
        for s in range(1, 5):
            name = f"p0.5_a0.5_j2_q{q}_L4096_s{s}"
            tasks.append((name, "0.10", bulk(name, model(q), 4096, 2_000_000, next(sd))))
    write("window3", tasks)


def decay2():
    """Decay below the reversal on a larger lattice (L = 2048) for voter weight p = 0.9 and for the second rule."""
    sd = iter(seeds(2026111318, 400))
    tasks = []
    for s in range(1, 9):
        name = f"p09_bulk_q0.01192_L2048_s{s}"
        model = ["--alpha", "0.5", "--voter", "0.9", "--jflip", "2:0.01192"]
        tasks.append((name, "0.08", bulk(name, model, 2048, 1_500_000, next(sd), every=1000)))
    for e in ("0.01270", "0.01276"):
        for s in range(1, 9):
            name = f"eta_bulk_e{e}_L2048_s{s}"
            tasks.append((name, "0.08", bulk(name, ftab(w_eta(0.5, float(e))), 2048, 1_000_000, next(sd))))
    write("decay2", tasks)


def quench():
    """Lifetimes after a quench from a state equilibrated above q*, as a control on the random start."""
    sd = iter(seeds(2026111307, 400))
    tasks = []
    T0, T1, L = 50_000, 2_000_000, 1024
    for q in ("0.04570", "0.04578", "0.04586"):
        for s in range(1, 9):
            name = f"quench_q{q}_L{L}_s{s}"
            seed = next(sd)
            common = f"--rule B3678/S34678 --alpha 0.5 --voter 0.5 --L {L} --ppd 20 --seed {seed}"
            line = (f"SH DNSIM {common} --jflip 2:0.0462 --T {T0} --every 5000 --out out/{name}.prep "
                    f"--save out/{name}.grid && DNSIM {common} --jflip 2:{q} --load out/{name}.grid "
                    f"--T {T0 + T1} --every 500 --stop-absorbed --out out/{name}.txt; rm -f out/{name}.grid")
            tasks.append((name, "0.10", line.split(" ")))
    write("quench", tasks)


if __name__ == "__main__":
    for which in sys.argv[1:]:
        {"eta": eta, "eta2": eta2, "eta3": eta3, "lazy": lazy, "lazy2": lazy2, "lazy3": lazy3, "lazy4": lazy4, "lazy5": lazy5, "lazy6": lazy6, "lazy7": lazy7, "lazy8": lazy8, "lazy9": lazy9, "lazy10": lazy10, "lazy11": lazy11, "lazy12": lazy12, "lazy13": lazy13, "lazy14": lazy14, "lazy15": lazy15, "qstar16": qstar16, "p09": p09, "p09b": p09b, "window2": window2, "window3": window3, "quench": quench, "decay2": decay2}[which]()
