"""Section 8, task 5: the nucleation rate after a quench at p = 1/2 (H1), in one table.

    python3 s8_5_h1.py                    # writes s8_5_h1.json

Input: ../h1_quench_summary.json (analyze_quench.py; 84 runs on 16384^2).  Rate J: appearance of absorbed
regions of radius above THR per site and step.  Runs with q <= 0.04589 have a rate (68 for THR = 300).
Weights as in fit_rate.py: relative error of a rate = 1 / sqrt(largest number of such regions seen at one
time).  Forms:
    exponential      ln J = c - B / (q0 - q)
    inverse square   ln J = c - B / (q0 - q)^2
    power law        ln J = c + x ln(q0 - q)
each with the end point q0 held at the reversal (several determinations) and with q0 free (scan; the
interval is where chi2 rises by 1, and by chi2/dof for the scaled version).  Errors of B and c: from
the weights ("fit"), scaled by sqrt(chi2/dof) ("scaled"), and from a bootstrap over runs within each q.
Out of sample: fit to q <= 0.04588 predicts the counts at 0.04589 and 0.04590; fit to q <= 0.04589
predicts 0.04590.  Expected count = J L^2 T (runs), which neglects the time a nucleus needs to reach THR
(an upper bound), and the same with T reduced by the median time of first appearance at q = 0.04589.
"""
import collections
import json
import math

import numpy as np
from scipy import stats

import s8_common as C

d = json.load(open(C.AN / "h1_quench_summary.json"))
L2 = 16384 ** 2
QSTAR = {"manuscript 0.0459395": 0.0459395, "joint 0.0459400": 0.0459400, "H2 droplets 0.0459406": 0.0459406, "bands 0.0459417": 0.0459417}
FORMS = {"exponential": lambda q, q0: -1 / (q0 - q), "inverse square": lambda q, q0: -1 / (q0 - q) ** 2, "power law": lambda q, q0: np.log(q0 - q)}
res = {}


def points(thr, qmax):
    p = []
    for x in d:
        v = x["rates"].get(thr)
        if v and v["rate"] > 0 and float(x["q"]) <= qmax + 1e-9:
            p.append((float(x["q"]), math.log(v["rate"]), v["n_max"], x["name"]))
    return p


def wfit(p, form, q0):
    q = np.array([a[0] for a in p]); y = np.array([a[1] for a in p]); w = np.array([a[2] for a in p], float)
    A = np.stack([np.ones_like(q), FORMS[form](q, q0)], axis=1)
    cov = np.linalg.inv(A.T @ (A * w[:, None])); c = cov @ (A.T @ (w * y))
    return c, cov, float((w * (y - A @ c) ** 2).sum())


def bootB(p, form, q0, n=2000):
    by = collections.defaultdict(list)
    for a in p:
        by[a[0]].append(a)
    rng = np.random.default_rng(7); out = []
    for _ in range(n):
        s = [v[i] for v in by.values() for i in rng.integers(0, len(v), len(v))]
        out.append(wfit(s, form, q0)[0])
    return np.percentile(np.array(out), [16, 84], axis=0)


for thr in ("300", "500"):
    p = points(thr, 0.04589); dof = len(p) - 2
    res[thr] = dict(n=len(p), fixed={}, free={})
    print(f"\n== regions of radius above {thr}: {len(p)} rates, q <= 0.04589 ==")
    print("end point held fixed:")
    for form in FORMS:
        for lab, q0 in QSTAR.items():
            c, cov, chi2 = wfit(p, form, q0); lo, hi = bootB(p, form, q0)
            sc = math.sqrt(chi2 / dof)
            res[thr]["fixed"][f"{form}, {lab}"] = dict(c=c[0], slope=c[1], c_err=math.sqrt(cov[0, 0]), slope_err=math.sqrt(cov[1, 1]), scale=sc,
                                                      c_boot=[lo[0], hi[0]], slope_boot=[lo[1], hi[1]], chi2=chi2, dof=dof)
            name = "x" if form == "power law" else "B"
            print(f"  {form:15s} q0 = {lab:24s} chi2 {chi2:6.1f}/{dof}  {name} = {c[1]:.4g} +- {math.sqrt(cov[1, 1]):.2g} (fit), +- {math.sqrt(cov[1, 1]) * sc:.2g} (scaled), "
                  f"bootstrap [{lo[1]:.4g}, {hi[1]:.4g}];  c = {c[0]:.2f} +- {math.sqrt(cov[0, 0]):.2f} (fit), +- {math.sqrt(cov[0, 0]) * sc:.2f} (scaled)")
    print("end point free (three parameters):")
    grid = np.linspace(0.045892, 0.04605, 3161)
    for form in FORMS:
        chis = np.array([wfit(p, form, q0)[2] for q0 in grid]); i = int(chis.argmin()); c, cov, chi2 = wfit(p, form, grid[i])
        ok1 = grid[chis < chi2 + 1]; ok2 = grid[chis < chi2 + chi2 / (dof - 1)]
        res[thr]["free"][form] = dict(q0=grid[i], q0_int=[ok1[0], ok1[-1]], q0_int_scaled=[ok2[0], ok2[-1]], slope=c[1], c=c[0], chi2=chi2, dof=dof - 1,
                                      at_grid_edge=bool(i in (0, len(grid) - 1)))
        print(f"  {form:15s} q0 = {grid[i]:.6f} [{ok1[0]:.6f}, {ok1[-1]:.6f}] (scaled [{ok2[0]:.6f}, {ok2[-1]:.6f}])  chi2 {chi2:.1f}/{dof - 1}  slope {c[1]:.4g}  c {c[0]:.2f}"
              + ("  (at the edge of the scan)" if i in (0, len(grid) - 1) else ""))

print("\n== out of sample ==")
obs = {}
for q in ("0.04589", "0.04590"):
    runs = [x for x in d if x["q"] == q]
    obs[q] = dict(runs=len(runs), T=runs[0]["t_end"], N300=sum(x["N_max_R300"] for x in runs), N500=sum(x["N_max_R500"] for x in runs),
                  runs_with_500=sum(x["N_max_R500"] > 0 for x in runs), N500_end=sum(x["N_end_R500"] for x in runs),
                  runs_Rmax_above_1000=sum(x["Rmax_end"] > 1000 for x in runs),
                  t_first_500=float(np.median([x["rates"]["500"]["t_first"] for x in runs if "500" in x["rates"]])) if any("500" in x["rates"] for x in runs) else None)
    print(f"observed at q = {q}: {obs[q]['runs']} runs of {obs[q]['T']:.0e} steps; regions above 300: {obs[q]['N300']}, above 500: {obs[q]['N500']} in {obs[q]['runs_with_500']} runs "
          f"(at the end: {obs[q]['N500_end']}); runs with a region above radius 1000 at the end: {obs[q]['runs_Rmax_above_1000']}")
res["observed"] = obs
delay = obs["0.04589"]["t_first_500"]
print(f"median time of first appearance of a region above 500 at q = 0.04589: {delay:.2e} steps")
res["predictions"] = {}
for qmax, targets in ((0.04588, ("0.04589", "0.04590")), (0.04589, ("0.04590",))):
    for thr in ("500",):
        p = points(thr, qmax)
        for form, lab in (("exponential", "manuscript 0.0459395"), ("exponential", "H2 droplets 0.0459406"), ("inverse square", "H2 droplets 0.0459406"), ("power law", "H2 droplets 0.0459406")):
            q0 = QSTAR[lab]; c, cov, chi2 = wfit(p, form, q0)
            for qt in targets:
                a = np.array([1.0, float(FORMS[form](np.array([float(qt)]), q0)[0])])
                lnJ = float(a @ c); e = math.sqrt(a @ cov @ a * max(1.0, chi2 / (len(p) - 2)))
                n_up = math.exp(lnJ) * L2 * obs[qt]["T"] * obs[qt]["runs"]; n_lo = math.exp(lnJ) * L2 * (obs[qt]["T"] - delay) * obs[qt]["runs"]
                o = obs[qt]["N500"]
                pv = stats.poisson.sf(o - 1, n_up) if o > n_up else stats.poisson.cdf(o, n_up)
                res["predictions"][f"fit q<={qmax:.5f} ({len(p)} rates), {form}, q0 {lab}, target {qt}"] = dict(expected_upper=n_up, expected_with_delay=n_lo, rel_err_of_J=e, observed=o, poisson_p=float(pv))
                print(f"  fit to q <= {qmax:.5f} ({len(p)} rates above 500), {form:14s} q0 = {lab:22s} -> q = {qt}: expected {n_lo:.1f} to {n_up:.1f} "
                      f"(factor {math.exp(e):.2f} from the fit), observed {o}; one-sided Poisson p (against the upper value) = {pv:.3f}")
print("  the same with the end point free in the fit (three parameters):")
for qmax, targets in ((0.04588, ("0.04589", "0.04590")), (0.04589, ("0.04590",))):
    p = points("500", qmax)
    for form in FORMS:
        grid = np.linspace(qmax + 2e-6, 0.04605, 3000)
        chis = np.array([wfit(p, form, q0)[2] for q0 in grid]); q0 = grid[int(chis.argmin())]; c, cov, chi2 = wfit(p, form, q0)
        for qt in targets:
            if float(qt) >= q0:
                n_up = 0.0
            else:
                n_up = math.exp(c[0] + c[1] * float(FORMS[form](np.array([float(qt)]), q0)[0])) * L2 * obs[qt]["T"] * obs[qt]["runs"]
            o = obs[qt]["N500"]; n_lo = n_up * (obs[qt]["T"] - delay) / obs[qt]["T"]
            pv = stats.poisson.sf(o - 1, n_up) if o > n_up else stats.poisson.cdf(o, n_up)
            res["predictions"][f"free end point, fit q<={qmax:.5f}, {form}, target {qt}"] = dict(q0=q0, chi2=chi2, expected_upper=n_up, expected_with_delay=n_lo, observed=o, poisson_p=float(pv))
            print(f"  fit to q <= {qmax:.5f}, {form:14s} q0 = {q0:.6f} (chi2 {chi2:.1f}/{len(p) - 3}) -> q = {qt}: expected {n_lo:.1f} to {n_up:.1f}, observed {o}; Poisson p = {pv:.3f}")
C.dump(res, C.HERE / "s8_5_h1.json")
