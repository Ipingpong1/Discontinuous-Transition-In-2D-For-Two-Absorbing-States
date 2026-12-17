"""Lifetime of the active phase against lattice size (campaigns lifeA, lifeB, lifeC).

    python3 life_reduce.py lifeA [lifeB lifeC] [--thr 0.14] [--json life_summary.json]

For every run the lifetime is the first recorded time at which the interface density (column 3)
is below --thr (half of the stationary density 0.287 of the active phase at the reversal).  Runs
that end at T above the threshold are censored at T; unfinished runs (no "# done" line and not
stopped by the runner after the decay) are censored at their last record and counted separately.

For each (q, L):
  events / n   runs that decayed / runs read
  median       median lifetime, if more than half of the runs decayed
  tau          exposure / events, the maximum-likelihood mean lifetime for exponentially distributed
               lifetimes with censoring (exposure = sum of lifetimes and censoring times), with the
               relative error 1 / sqrt(events); a lower bound exposure / 1 if there is no event
Then, per q, weighted least-squares fits of ln tau over the sizes with at least 4 events:
  exponential  ln tau = a + c L                 (line tension between the phases)
  voter-like   ln tau = a + ln(L^2 ln L)        (one free amplitude)
  power law    ln tau = a + z ln L
"""
import argparse
import json
import math
import re
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
NAME = re.compile(r"^life_q(?P<q>[\d.]+)_L(?P<L>\d+)_s(?P<s>\d+)$")


def read_run(path, thr):
    """Returns (time, event, complete): event True if the density fell below thr at that time."""
    T, done, last = None, False, 0.0
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                w = line.split()
                if line.startswith("# Lx") and "T" in w:
                    T = float(w[w.index("T") + 1])
                done = done or line.startswith("# done")
                continue
            w = line.split()
            if len(w) < 3:
                continue
            try:
                t, rho = float(w[0]), float(w[2])
            except ValueError:
                continue
            last = t
            if t > 0 and rho < thr:
                return t, True, True
    return last, False, done or (T is not None and last >= T)


def wfit(x, y, s, order):
    """Weighted polynomial fit; returns coefficients, chi2, degrees of freedom."""
    c = np.polyfit(x, y, order, w=1 / s)
    chi2 = float(np.sum(((y - np.polyval(c, x)) / s) ** 2))
    return c, chi2, len(x) - order - 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("campaigns", nargs="+")
    ap.add_argument("--thr", type=float, default=0.14)
    ap.add_argument("--json", type=Path)
    a = ap.parse_args()
    groups = defaultdict(list)
    for c in a.campaigns:
        for p in sorted((HERE / c / "out").glob("life_q*_L*_s*.txt")):
            m = NAME.match(p.stem)
            if m:
                groups[(m["q"], int(m["L"]))].append(read_run(p, a.thr))
    summary = []
    print(f"threshold rho < {a.thr}")
    print(f"{'q':>8} {'L':>5} {'n':>4} {'events':>6} {'unfin':>5} {'median':>11} {'tau':>11} {'rel.err':>7} {'ln tau':>7}")
    for (q, L) in sorted(groups, key=lambda k: (k[0], k[1])):
        runs = groups[(q, L)]
        ev = [t for t, e, _ in runs if e]
        unfinished = sum(1 for _, e, done in runs if not e and not done)
        exposure = sum(t for t, _, _ in runs)
        n, k = len(runs), len(ev)
        times = sorted(t if e else math.inf for t, e, _ in runs)
        med = times[(n - 1) // 2] if n % 2 else 0.5 * (times[n // 2 - 1] + times[n // 2])
        tau = exposure / max(k, 1)
        row = dict(q=q, L=L, n=n, events=k, unfinished=unfinished, median=None if math.isinf(med) else med,
                   tau=tau, rel_err=1 / math.sqrt(k) if k else None, exposure=exposure)
        summary.append(row)
        print(f"{q:>8} {L:5d} {n:4d} {k:6d} {unfinished:5d} "
              f"{(f'{med:11.4g}' if not math.isinf(med) else '          -')} "
              f"{('>' if k == 0 else ' ')}{tau:10.4g} {(f'{1 / math.sqrt(k):7.2f}' if k else '      -')} {math.log(tau):7.2f}")
    fits = {}
    for q in sorted({r["q"] for r in summary}):
        rows = [r for r in summary if r["q"] == q and r["events"] >= 4]
        if len(rows) < 3:
            continue
        L = np.array([r["L"] for r in rows], float)
        y = np.log([r["tau"] for r in rows])
        s = np.array([r["rel_err"] for r in rows])
        (c1, c0), chi_e, dof_e = wfit(L, y, s, 1)
        (z, a0), chi_p, dof_p = wfit(np.log(L), y, s, 1)
        g = y - np.log(L ** 2 * np.log(L))
        av = float(np.sum(g / s ** 2) / np.sum(1 / s ** 2))
        chi_v = float(np.sum(((g - av) / s) ** 2))
        fits[q] = dict(sizes=[int(x) for x in L], exp_slope=float(c1), exp_chi2=chi_e, exp_dof=dof_e,
                       power_z=float(z), power_chi2=chi_p, power_dof=dof_p, voter_chi2=chi_v, voter_dof=len(L) - 1)
        print(f"q = {q}, L = {int(L[0])} ... {int(L[-1])} ({len(L)} sizes with >= 4 events): "
              f"exponential c = {c1:.4f} per site (1/c = {1 / c1:.0f}), chi2 {chi_e:.1f}/{dof_e}; "
              f"power z = {z:.2f}, chi2 {chi_p:.1f}/{dof_p}; L^2 ln L chi2 {chi_v:.1f}/{len(L) - 1}")
    if a.json:
        a.json.write_text(json.dumps(dict(threshold=a.thr, groups=summary, fits=fits), indent=1))


if __name__ == "__main__":
    main()
