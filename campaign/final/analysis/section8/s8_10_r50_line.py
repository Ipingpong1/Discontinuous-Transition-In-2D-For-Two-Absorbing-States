"""Reversal point from the counts alone (2026-12-08): straight line through 1 / R_50 against g.

    python3 s8_10_r50_line.py            # prints the table, writes s8_10_r50_line.json

If the critical radius is K / (g* - g), then 1 / R_50 is linear in g and vanishes at g*.  R_50 is the
seeded radius at which half of the droplets grow (s8_1_growth_law.json); it uses no growth rate.  The
weighted fit uses the 68% intervals of ln R_50.  For the active patches the line has the opposite slope.
Also: the largest change of R_50 under the variants of s8_9_sensitivity.json.
"""
import json
import math

import numpy as np

import s8_common as C

res = json.load(open(C.HERE / "s8_1_growth_law.json"))
out = {}
for key in C.COND:
    r = res[key]; gs = r["absorbing"]["gstar"]
    out[key] = {}
    for kind, tab, sign in (("absorbing", "R50", 1.0), ("active", "R50_active", -1.0)):
        pts = [(float(g), v) for g, v in r[tab].items() if v and sign * (gs - float(g)) > 1.5e-6]
        if len(pts) < 2:
            continue
        g = np.array([p[0] for p in pts]); y = 1 / np.array([p[1]["R50"] for p in pts])
        rel = np.array([(math.log(p[1]["hi"]) - math.log(p[1]["lo"])) / 2 for p in pts])
        w = 1 / (y * rel) ** 2
        g0 = g.mean()
        A = np.stack([np.ones_like(g), g - g0], axis=1)
        cov = np.linalg.inv(A.T @ (A * w[:, None])); c = cov @ (A.T @ (w * y))
        zero = g0 - c[0] / c[1]
        J = np.array([-1 / c[1], c[0] / c[1] ** 2])
        zerr = math.sqrt(J @ cov @ J)
        chi2 = float((w * (y - A @ c) ** 2).sum())
        K = -sign * 1 / c[1] * 1.0
        out[key][kind] = dict(n=len(pts), zero=zero, zero_err=zerr, K=abs(1 / c[1]), K_err=abs(math.sqrt(cov[1, 1]) / c[1] ** 2), chi2=chi2, dof=len(pts) - 2,
                              gstar_rates=gs, D_over_s=r["absorbing"]["D"] / r["absorbing"]["s"])
        print(f"{C.COND[key]['label']:22s} {kind:9s} n={len(pts)}  zero of 1/R50 = {zero:.7f} +- {zerr:.1e}  K = {abs(1 / c[1]):.5f} +- "
              f"{abs(math.sqrt(cov[1, 1]) / c[1] ** 2):.5f}  chi2 = {chi2:.2f}/{len(pts) - 2}   (rates: g* = {gs:.7f}, D/s = {r['absorbing']['D'] / r['absorbing']['s']:.5f})")
sens = json.load(open(C.HERE / "s8_9_sensitivity.json"))
print()
for key, o in sens.items():
    gl = list(o["base"]["R50"])
    dev = {g: max(abs(o[v]["R50"][g]["R50"] / o["base"]["R50"][g]["R50"] - 1) for v in o if v != "base" and o[v]["R50"][g]) for g in gl}
    fits = {v: o[v]["fit"] for v in o if "fit" in o[v]}
    b = fits["base"]
    print(f"{key}: largest change of R50 per g: " + ", ".join(f"{g}: {100 * d:.1f}%" for g, d in dev.items())
          + f";  fit: s {min(f['s'] for f in fits.values()):.2f}-{max(f['s'] for f in fits.values()):.2f}, D {min(f['D'] for f in fits.values()):.3f}-"
          f"{max(f['D'] for f in fits.values()):.3f}, D/s {min(f['D_over_s'] for f in fits.values()):.5f}-{max(f['D_over_s'] for f in fits.values()):.5f}, "
          f"g* {min(f['gstar'] for f in fits.values()):.7f}-{max(f['gstar'] for f in fits.values()):.7f}")
    out[key]["sensitivity"] = dict(R50_max_change=dev)
C.dump(out, C.HERE / "s8_10_r50_line.json")
