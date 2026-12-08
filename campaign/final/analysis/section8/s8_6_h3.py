"""Section 8, task 6: the lifetime turnover (H3) against the critical radius and the quench half-time.

    python3 s8_6_h3.py                    # writes s8_6_h3.json

Lifetime of a run: first recorded time at which the bond density is below 0.14 (life_reduce.py); runs
start from a random initial condition.  Sources: ../../../firstorder/lifeD and lifeE (CPU, L <= 1024) and
family h3_life (GPU, L >= 768).  Per (q, L): runs, decayed runs, mean lifetime with the standard error from
the sample, median, and the coefficient of variation (1 for a single rare event, smaller when the decay is
the sum of many droplets or of a growth time).
Maximum: parabola in ln L through the three sizes around the largest mean lifetime; its position is
resampled from the errors of the three means.  R_c = (D / s) / (q* - q) from the H2 droplets
(s8_1_growth_law.json).  Large-L level: half-time of the quenches on 16384^2 at the same q
(../h1_quench_summary.json; density at half of its first record, from a stationary state of q = 0.04596).
"""
import collections
import json
import math
import re

import numpy as np

import s8_common as C

FO = C.AN.parent.parent / "firstorder"
SRC = [FO / "lifeD" / "out", FO / "lifeE" / "out", C.OUT]
THR = 0.14
G = collections.defaultdict(list)
for src in SRC:
    for f in sorted(src.glob("life_q*_L*_s*.txt")) + sorted(src.glob("h3_life_q*_L*_s*.txt")):
        m = re.search(r"life_q([\d.]+)_L(\d+)_s(\d+)", f.name)
        ts = np.loadtxt(f, usecols=(0, 2))
        below = np.nonzero(ts[1:, 1] < THR)[0]
        G[(m.group(1), int(m.group(2)))].append((float(ts[below[0] + 1, 0]), True) if len(below) else (float(ts[-1, 0]), False))
g1 = json.load(open(C.HERE / "s8_1_growth_law.json"))["r1"]["H2"]
qn = json.load(open(C.AN / "h1_quench_summary.json"))
res = {}
for q in sorted({k[0] for k in G}):
    Rc = g1["D"] / (g1["s"] * (g1["gstar"] - float(q)))
    th = np.array([x["t_half"] for x in qn if x["q"] == q and x["t_half"]])
    print(f"\n== q = {q}: R_c = {Rc:.0f} (H2 law); quench half-time on 16384^2: {th.mean():.3g} +- {th.std(ddof=1) / math.sqrt(len(th)):.2g} ({len(th)} runs) ==")
    print(f"{'L':>6} {'L/R_c':>6} {'runs':>4} {'decayed':>7} {'mean lifetime':>22} {'median':>10} {'CV':>5} {'mean / half-time':>16}")
    rows = {}
    for L in sorted(k[1] for k in G if k[0] == q):
        v = np.array([a[0] for a in G[(q, L)]]); ev = sum(a[1] for a in G[(q, L)])
        rows[L] = dict(n=len(v), decayed=int(ev), mean=float(v.mean()), se=float(v.std(ddof=1) / math.sqrt(len(v))), median=float(np.median(v)),
                       cv=float(v.std(ddof=1) / v.mean()), over_half_time=float(v.mean() / th.mean()))
        r = rows[L]
        print(f"{L:6d} {L / Rc:6.2f} {r['n']:4d} {ev:7d} {r['mean']:12.4g} +- {r['se']:8.2g} {r['median']:10.4g} {r['cv']:5.2f} {r['over_half_time']:16.2f}"
              + ("   (censored runs: the mean is a lower bound)" if ev < len(v) else ""))
    Ls = sorted(rows); i = int(np.argmax([rows[L]["mean"] for L in Ls])); tri = Ls[i - 1:i + 2]
    rng = np.random.default_rng(3); pos = []
    for _ in range(4000):
        y = [math.log(max(rng.normal(rows[L]["mean"], rows[L]["se"]), 1.0)) for L in tri]
        p = np.polyfit(np.log(tri), y, 2)
        if p[0] < 0:
            pos.append(math.exp(-p[1] / (2 * p[0])))
    p = np.polyfit(np.log(tri), [math.log(rows[L]["mean"]) for L in tri], 2); Lmax = math.exp(-p[1] / (2 * p[0]))
    lo, hi = np.percentile(pos, [16, 84])
    res[q] = dict(Rc=Rc, half_time=float(th.mean()), half_time_se=float(th.std(ddof=1) / math.sqrt(len(th))), rows={str(L): r for L, r in rows.items()},
                  Lmax=Lmax, Lmax_int=[float(lo), float(hi)], Lmax_sizes=tri, Lmax_over_Rc=Lmax / Rc, Lmax_over_Rc_int=[float(lo / Rc), float(hi / Rc)],
                  largest_mean_at=Ls[i])
    print(f"largest mean lifetime at L = {Ls[i]}; parabola through L = {tri}: maximum at L = {Lmax:.0f} [{lo:.0f}, {hi:.0f}] = {Lmax / Rc:.2f} [{lo / Rc:.2f}, {hi / Rc:.2f}] R_c"
          f"  (the sizes are spaced by a factor 1.33 to 1.5, so the position is not known better than that)")
C.dump(res, C.HERE / "s8_6_h3.json")
