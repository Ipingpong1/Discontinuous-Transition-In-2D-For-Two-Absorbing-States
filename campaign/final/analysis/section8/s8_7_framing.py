"""Section 8, task 7: the "same curvature coefficient, different noise" checks (tracked version of
../framing_check_2026-12-07.py; source of Section 0 of reports/unified_direction_2026-12-06.md).

    python3 s8_7_framing.py               # needs s8_1_growth_law.json; writes s8_7_framing.json

Part 1.  Curvature coefficient D by droplet kind and radius range, with the reversal point g* held at
the value of the absorbing droplets of the condition (s and D free), and with g* and s both held (D the
only free number).  Per step and per unit of physical time (divided by r).
Part 2.  Rough rate laws ln J = c - B / (g* - g) from the quench summaries (weights: largest number of
regions seen), for thresholds 300, 500, 800, with g* moved by -3e-6 and +3e-6; and the noise strength
that B = pi D^2 / (noise s) would need (per physical time: D / r, s / r, B unchanged).  At the three
new conditions there are four runs per value of g; the campaign judged that too few for a rate law.
"""
import json
import math

import numpy as np

import s8_common as C

g1 = json.load(open(C.HERE / "s8_1_growth_law.json"))
res = dict(D={}, rates={})
RANGES = [(200, 1e9), (200, 600), (600, 1e9), (600, 1200), (1200, 1e9)]
print("== Part 1: D with the reversal point held fixed (per unit of physical time) ==")
for key, c in C.COND.items():
    gs, s0, r = g1[key]["absorbing"]["gstar"], g1[key]["absorbing"]["s"], c["r"]
    res["D"][key] = dict(gstar=gs, s=s0, r=r)
    print(f"{c['label']}: g* = {gs:.7f}, s = {s0:.2f} per step = {s0 / r:.2f} per physical time")
    for kind, sign in C.SIGN.items():
        for lo, hi in RANGES:
            dr = C.load(c["files"], kind, lo, hi)
            if len(dr) < 20:
                continue
            f2 = C.fit2(dr, sign, gs); b2 = C.boot(lambda d: C.fit2(d, sign, gs), dr, n=1000)
            f1 = C.fit1(dr, sign, gs, s0); b1 = C.boot(lambda d: C.fit1(d, sign, gs, s0), dr, n=1000)
            lab = f"{kind}, R in [{lo:g}, {'inf' if hi > 1e8 else f'{hi:g}'})"
            res["D"][key][lab] = dict(n=len(dr), per_step=dict(s=f2["s"], D_gfix=f2["D"], D_gfix_int=b2["D"], D_gsfix=f1["D"], D_gsfix_int=b1["D"]),
                                      per_time=dict(s=f2["s"] / r, D_gfix=f2["D"] / r, D_gfix_int=[x / r for x in b2["D"]], D_gsfix=f1["D"] / r, D_gsfix_int=[x / r for x in b1["D"]]))
            print(f"  {lab:34s} n={len(dr):3d} | g* fixed: s={f2['s'] / r:6.2f} D={C.fmt(f2['D'] / r, [x / r for x in b2['D']])} | g*, s fixed: D={C.fmt(f1['D'] / r, [x / r for x in b1['D']])}")

print("\n== Part 2: rough rate laws and the noise they imply ==")
QN = {"r1": (C.AN / "h1_quench_summary.json", 0.045891), "r075": (C.AN / "qn_r075_summary.json", 1), "p09": (C.AN / "qn_p09_summary.json", 1), "eta": (C.AN / "qn_eta_summary.json", 1)}
for key, (f, gmax) in QN.items():
    d = json.load(open(f)); c = C.COND[key]; r = c["r"]
    gs, s = g1[key]["absorbing"]["gstar"], g1[key]["absorbing"]["s"]
    D = res["D"][key]["absorbing, R in [200, inf)"]["per_step"]["D_gsfix"]
    res["rates"][key] = {}
    for thr in ("300", "500", "800"):
        pts = [(float(x["q"]), math.log(x["rates"][thr]["rate"]), x["rates"][thr]["n_max"]) for x in d
               if thr in x.get("rates", {}) and x["rates"][thr]["rate"] > 0 and x["rates"][thr]["n_max"] >= 4 and float(x["q"]) <= gmax]
        if len(pts) < 6:
            print(f"{c['label']:22s} threshold {thr}: {len(pts)} rates, too few"); continue
        g = np.array([p[0] for p in pts]); y = np.array([p[1] for p in pts]); w = np.array([p[2] for p in pts], float)
        out = {}
        for lab, dg in (("0", 0.0), ("-3e-6", -3e-6), ("+3e-6", 3e-6)):
            A = np.stack([np.ones_like(g), -1 / (gs + dg - g)], axis=1)
            cov = np.linalg.inv(A.T @ (A * w[:, None])); co = cov @ (A.T @ (w * y)); chi2 = float((w * (y - A @ co) ** 2).sum())
            out[lab] = dict(B=co[1], B_err=math.sqrt(cov[1, 1]) * max(1.0, math.sqrt(chi2 / (len(pts) - 2))), c=co[0], chi2=chi2, dof=len(pts) - 2)
        B = out["0"]["B"]; noise = math.pi * D * D / (B * s) / r           # per physical time: (D/r)^2 / (s/r) = D^2 / (s r)
        dist = gs - g
        out.update(n=len(pts), values_of_g=len(set(g)), distance=[float(dist.min()), float(dist.max())], barrier=[float(B / dist.max()), float(B / dist.min())],
                   noise_per_time=noise, noise_range_gstar=[math.pi * D * D / (out[k]["B"] * s) / r for k in ("+3e-6", "-3e-6")])
        res["rates"][key][thr] = out
        print(f"{c['label']:22s} threshold {thr}: {len(pts):2d} rates at {len(set(g))} values, g* - g = {dist.min():.1e}..{dist.max():.1e}, chi2 {out['0']['chi2']:.1f}/{len(pts) - 2}, "
              f"B = {B:.3e} +- {out['0']['B_err']:.1e} (g* -3e-6: {out['-3e-6']['B']:.2e}, +3e-6: {out['+3e-6']['B']:.2e}), barrier B/(g*-g) = {B / dist.max():.1f}..{B / dist.min():.1f}, "
              f"implied noise (physical time) {noise:.1f} [{out['noise_range_gstar'][0]:.1f}, {out['noise_range_gstar'][1]:.1f}]")
C.dump(res, C.HERE / "s8_7_framing.json")
