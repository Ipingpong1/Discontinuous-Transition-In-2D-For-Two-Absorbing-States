"""Nucleation rate after a quench against the distance from the reversal (test 4).

    python3 fit_rate.py [--summary quench_summary.json] [--fit fit_drop.json] [--r 300] [--json rate_fit.json]

Rate: appearance of droplets of radius above --r per site and step (analyze_quench.py).  In two
dimensions a critical droplet of radius R_c = D / [s (q* - q)] costs a barrier proportional to R_c,
so the classical form is  ln(rate) = c - B / (q* - q)  (q*, s, D from fit_drop.py).  Weights: the
relative error of a rate is taken as 1 / sqrt(largest number of such droplets seen at one time).
Prints the fit, the same slope per unit of R_c, and the rates extrapolated to q = 0.04590 and
0.04592 with the number of droplets expected in a run of 1e7 steps on 16384^2 sites.
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ap = argparse.ArgumentParser()
ap.add_argument("--summary", type=Path, default=HERE / "quench_summary.json")
ap.add_argument("--fit", type=Path, default=HERE / "fit_drop.json")
ap.add_argument("--r", default="300")
ap.add_argument("--json", type=Path)
a = ap.parse_args()
fit = json.loads(a.fit.read_text())
qs, s, D = fit["qstar"], fit["s"], fit["D"]
pts = []
for r in json.loads(a.summary.read_text()):
    v = r["rates"].get(a.r)
    if v and v["rate"] > 0:
        pts.append((float(r["q"]), v["rate"], v["n_max"], r["name"]))
pts.sort()
q = np.array([p[0] for p in pts]); rate = np.array([p[1] for p in pts]); n = np.array([p[2] for p in pts], float)
x = 1.0 / (qs - q); y = np.log(rate); w = n            # weight = 1 / sigma^2, sigma = 1 / sqrt(n)
A = np.vstack([np.ones(len(x)), -x]).T
cov = np.linalg.inv(A.T @ (A * w[:, None]))
c, B = cov @ (A.T @ (w * y))
chi2 = float((w * (y - A @ np.array([c, B])) ** 2).sum())
eB = math.sqrt(cov[1, 1])
print(f"{len(pts)} runs, droplets of radius above {a.r}; q* = {qs:.6f}")
for (qq, rr, nn, name), yy in zip(pts, A @ np.array([c, B])):
    print(f"  {name:22s} q = {qq:.5f}  q* - q = {(qs - qq) * 1e5:5.2f}e-5  R_c = {D / (s * (qs - qq)):4.0f}  rate {rr:.2e} ({nn:.0f} droplets)  fit {math.exp(yy):.2e}")
print(f"ln(rate) = c - B / (q* - q):  c = {c:.2f}, B = {B:.3e} +- {eB:.1e}, chi2 = {chi2:.1f} for {len(pts) - 2} degrees of freedom")
print(f"per unit of the critical radius: ln(rate) = c - {B * s / D:.4f} R_c")
out = dict(qstar=qs, c=float(c), B=float(B), B_err=eB, chi2=chi2, dof=len(pts) - 2, per_Rc=float(B * s / D), n_runs=len(pts),
           rate_max=float(rate.max()), rate_min=float(rate.min()), extrapolated={})
for qq in (0.04590, 0.04592):
    r = math.exp(c - B / (qs - qq))
    out["extrapolated"][f"{qq:.5f}"] = dict(rate=r, expected_16384_1e7=r * 16384 ** 2 * 1e7)
    print(f"extrapolated to q = {qq:.5f}: rate {r:.1e} per site and step; {r * 16384 ** 2 * 1e7:.2g} droplets expected in 1e7 steps on 16384^2 sites")
if a.json:
    a.json.write_text(json.dumps(out, indent=1))
