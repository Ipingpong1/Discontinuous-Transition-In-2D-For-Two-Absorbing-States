"""Pooled growth law for seeded droplets, with a bootstrap over lattices (campaign/final, 2026-12-06).

    python3 pooled_fit.py LABEL SUMMARY.json [SUMMARY2.json ...] [--kind absorbing] [--json out.json]

Input: summaries of ../../firstorder/drop/analyze_drop.py.  Every droplet with a fitted rate is one
point: y = (dA/dt) / 2 pi, R = mean radius over the fit window.  Model for absorbing droplets:
y = s (g* - g) R - D  (g: control parameter; for active patches the sign of s is reversed).  Least
squares with equal weights; intervals (16%, 84%) from 2000 resamplings of the lattices (run names),
so that droplets of one lattice stay together.  Also: per value of g, the fraction of droplets larger at
the end than at t_min against the seeded radius.
"""
import argparse, json, collections
import numpy as np
ap = argparse.ArgumentParser(); ap.add_argument("label"); ap.add_argument("files", nargs="+")
ap.add_argument("--kind", default="absorbing"); ap.add_argument("--json")
a = ap.parse_args()
D = []
for f in a.files:
    D += json.load(open(f))["droplets"]
D = [d for d in D if d["kind"] == a.kind and "dAdt" in d and d["R_mean"] >= 200]
sign = 1.0 if a.kind == "absorbing" else -1.0
names = sorted({d["name"] for d in D})
by = collections.defaultdict(list)
for d in D:
    by[d["name"]].append((float(d["q"]), d["R_mean"], d["dAdt"] / (2 * np.pi)))
def fit(rows):
    g, R, y = np.array(rows).T
    # y = sign * s * (gs - g) * R - D  = (sign*s*gs) R - sign*s (g R) - D : linear in (s gs, s, D)
    A = np.stack([sign * R, -sign * g * R, -np.ones_like(R)], axis=1)
    c, *_ = np.linalg.lstsq(A, y, rcond=None)
    s = c[1]; gs = c[0] / c[1]; Dk = c[2]
    res = y - A @ c
    return s, gs, Dk, float(np.sqrt(np.mean(res ** 2)))
rows = [r for n in names for r in by[n]]
s, gs, Dk, rms = fit(rows)
rng = np.random.default_rng(20261206); B = []
for _ in range(2000):
    pick = rng.choice(len(names), len(names))
    B.append(fit([r for i in pick for r in by[names[i]]])[:3])
B = np.array(B); lo, hi = np.percentile(B, [16, 84], axis=0)
out = dict(label=a.label, kind=a.kind, droplets=len(rows), lattices=len(names), s=s, gstar=gs, D=Dk, rms=rms,
           s_int=[lo[0], hi[0]], gstar_int=[lo[1], hi[1]], D_int=[lo[2], hi[2]])
print(f"{a.label} ({a.kind}): {len(rows)} droplets on {len(names)} lattices")
print(f"  s = {s:.2f} [{lo[0]:.2f}, {hi[0]:.2f}]   g* = {gs:.7f} [{lo[1]:.7f}, {hi[1]:.7f}]   D = {Dk:.3f} [{lo[2]:.3f}, {hi[2]:.3f}]   rms {rms:.3f}")
gl = sorted({r[0] for r in rows})
print("  critical radius D / [s |g* - g|]: " + ", ".join(f"{g:g}: {Dk / (s * abs(gs - g)):.0f}" for g in gl if abs(gs - g) > 0))
if a.json:
    json.dump(out, open(a.json, "w"), indent=1)
