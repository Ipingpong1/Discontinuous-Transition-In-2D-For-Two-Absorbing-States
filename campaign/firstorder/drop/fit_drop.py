"""Pooled growth law of seeded absorbing droplets and flat fronts (test 5).

    python3 fit_drop.py SUMMARY.json [SUMMARY2.json ...] [--rmin 200] [--fig fig.png] [--json fit.json]

Input: the summaries of analyze_drop.py.  Model: an absorbing region bounded by a front of curvature
1 / R advances with the speed  a(q) - D / R,  a(q) = s (q* - q)  (positive below the reversal q*).
Then for a droplet of area A = pi R^2:  (dA/dt) / 2 pi = s (q* - q) R - D,  and for a flat front
(band) the speed is s (q* - q).  The three parameters s, q*, D are fitted to every droplet with
mean radius above --rmin and every band, by least squares with one standard deviation for the
droplets and one for the bands, each set equal to the root mean square of the residuals of its
kind (iterated).  Errors: from the curvature of chi^2, and from a bootstrap over the runs
(droplets of one lattice are resampled together).  Critical radius R_c(q) = D / (s (q* - q)).

Second estimate ("fates"), free of the selection that the first one makes (it uses only droplets
that live long enough for a slope, and their mean radius): every droplet with seeded radius above
--rmin enters with its radius at t_min and its radius at the end of the run (0 if it vanished);
the law dR/dt = s (q* - q) - D / R is integrated from the first to the second and the three
parameters are fitted to the final radii (least squares, bands as above).
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("summaries", nargs="+", type=Path)
ap.add_argument("--rmin", type=float, default=200.0)
ap.add_argument("--fig", type=Path)
ap.add_argument("--json", type=Path)
ap.add_argument("--boot", type=int, default=2000)
a = ap.parse_args()

actives = []                         # active droplets in the absorbing phase: (run, q, R, y), not fitted
drops, bands, fates = [], [], []     # (run, q, R, y), (run, q, v), (run, q, R at t_min, R at the end, duration)
for f in a.summaries:
    d = json.loads(f.read_text())
    for x in d["droplets"]:
        if x.get("kind", "absorbing") == "active":      # mirror: (dA/dt) / 2 pi = -s (q* - q) R - D
            if "dAdt" in x and x["R_mean"] >= a.rmin:
                actives.append((x["name"], float(x["q"]), x["R_mean"], x["dAdt"] / (2 * math.pi)))
            continue
        if "dAdt" in x and x["R_mean"] >= a.rmin:
            drops.append((x["name"], float(x["q"]), x["R_mean"], x["dAdt"] / (2 * math.pi)))
        if x["R0"] >= a.rmin:
            fates.append((x["name"], float(x["q"]), x["R_tmin"], 0.0 if x["vanished_at"] is not None else x["R_end"],
                          x["t_end"] - d["tmin"]))
    for q, v in d["flat"].items():
        for i, x in enumerate(v["values"]):
            bands.append((f"band_q{q}", float(q), x))
runs = sorted(set(r for r, *_ in drops) | set(r for r, *_ in bands))
Q0 = 0.04594


def design(dr, bd):
    """Linear in (alpha, beta, D) with a(q) = alpha - beta (q - Q0): s = beta, q* = Q0 + alpha / beta."""
    Ad = np.array([[R, -(q - Q0) * R, -1.0] for _, q, R, _ in dr]) if dr else np.zeros((0, 3))
    yd = np.array([y for *_, y in dr])
    Ab = np.array([[1.0, -(q - Q0), 0.0] for _, q, _ in bd]) if bd else np.zeros((0, 3))
    yb = np.array([v for *_, v in bd])
    return Ad, yd, Ab, yb


def solve(dr, bd, sd=None, sb=None):
    Ad, yd, Ab, yb = design(dr, bd)
    sd = sd or 0.08
    sb = sb or 0.5e-4
    for _ in range(20):
        A = np.vstack([Ad / sd, Ab / sb])
        y = np.concatenate([yd / sd, yb / sb])
        c, *_ = np.linalg.lstsq(A, y, rcond=None)
        rd = yd - Ad @ c
        rb = yb - Ab @ c
        nsd = math.sqrt((rd ** 2).mean()) if len(rd) > 3 else sd
        nsb = math.sqrt((rb ** 2).mean()) if len(rb) > 3 else sb
        if abs(nsd - sd) < 1e-6 * sd and abs(nsb - sb) < 1e-6 * sb:
            break
        sd, sb = nsd, nsb
    cov = np.linalg.inv(A.T @ A)
    return c, cov, sd, sb


def derived(c):
    alpha, beta, D = c
    return beta, Q0 + alpha / beta, D


c, cov, sd, sb = solve(drops, bands)
s, qs, D = derived(c)
J = np.array([[0, 1, 0], [1 / c[1], -c[0] / c[1] ** 2, 0], [0, 0, 1]])
e = np.sqrt(np.diag(J @ cov @ J.T))
rng = np.random.default_rng(20261121)
bs = []
for _ in range(a.boot):
    pick = rng.choice(len(runs), len(runs))
    dr = [x for i in pick for x in drops if x[0] == runs[i]]
    bd = [x for i in pick for x in bands if x[0] == runs[i]]
    if len(set(q for _, q, *_ in dr + bd)) < 3:
        continue
    try:
        bs.append(derived(solve(dr, bd, sd, sb)[0]))
    except np.linalg.LinAlgError:
        pass
bs = np.array(bs)
lo, hi = np.percentile(bs, [16, 84], axis=0)
print(f"{len(drops)} droplets (mean radius >= {a.rmin:.0f}) and {len(bands)} bands from {len(runs)} runs")
print(f"  residual scatter: droplets {sd:.3f} in (dA/dt)/2pi, bands {sb * 1e4:.2f}e-4 in the speed")
print(f"  s  = {s:.2f} +- {e[0]:.2f}  (bootstrap 68%: {lo[0]:.2f} .. {hi[0]:.2f})   front speed per unit of q* - q")
print(f"  q* = {qs:.6f} +- {e[1]:.6f}  (bootstrap: {lo[1]:.6f} .. {hi[1]:.6f})")
print(f"  D  = {D:.3f} +- {e[2]:.3f}  (bootstrap: {lo[2]:.3f} .. {hi[2]:.3f})")
print("  q        a(q) = s (q* - q)     R_c = D / a   (bootstrap 68%)")
out = dict(s=s, s_err=float(e[0]), qstar=qs, qstar_err=float(e[1]), D=D, D_err=float(e[2]), sigma_droplet=sd, sigma_band=sb,
           n_droplets=len(drops), n_bands=len(bands), boot=dict(lo=lo.tolist(), hi=hi.tolist()), Rc={})
for q in sorted(set(q for _, q, *_ in drops + bands)):
    aq = s * (qs - q)
    rb = bs[:, 2] / (bs[:, 0] * (bs[:, 1] - q))
    rb = np.where(bs[:, 0] * (bs[:, 1] - q) > 0, rb, np.inf)
    with np.errstate(invalid="ignore"):
        l, h = np.percentile(rb, [16, 84])
    rc = D / aq if aq > 0 else float("inf")
    out["Rc"][f"{q:.5f}"] = dict(a=aq, Rc=rc, lo=float(l), hi=float(h))
    print(f"  {q:.5f}  {aq * 1e4:+7.3f}e-4          {rc:8.0f}      ({l:.0f} .. {h:.0f})" if aq > 0 else
          f"  {q:.5f}  {aq * 1e4:+7.3f}e-4          none (every droplet shrinks)")
def integrate(R0, aq, D, T, dt=4000.0):
    """dR/dt = aq - D / R from R0 for the time T (arrays); a droplet that reaches 50 sites is gone."""
    R = R0.astype(float).copy()
    left = T.astype(float).copy()
    alive = R > 50
    for _ in range(int(T.max() / dt) + 1):
        act = alive & (left > 0)
        if not act.any():
            break
        h = np.minimum(dt, left[act])
        R[act] += h * (aq[act] - D / R[act])
        left[act] -= h
        alive &= R > 50
    R[~alive] = 0.0
    return R


def fate_fit(ft, bd, x0):
    from scipy.optimize import least_squares
    q = np.array([f[1] for f in ft]); R0 = np.array([f[2] for f in ft]); R1 = np.array([f[3] for f in ft])
    T = np.array([f[4] for f in ft])
    qb = np.array([b[1] for b in bd]); vb = np.array([b[2] for b in bd])

    def res(p, sr=90.0, sv=sb):
        s_, qs_, D_ = p[0], Q0 + p[1] * 1e-5, p[2]
        pred = integrate(R0, s_ * (qs_ - q), D_, T)
        return np.concatenate([(R1 - pred) / sr, (vb - s_ * (qs_ - qb)) / sv])

    best = None
    for d0 in (x0[2], 0.7 * x0[2], 1.4 * x0[2]):
        r = least_squares(res, [x0[0], (x0[1] - Q0) / 1e-5, d0], x_scale=[1.0, 0.1, 0.02], diff_step=[1e-2, 1e-2, 1e-2])
        if best is None or r.cost < best.cost:
            best = r
    pred = integrate(R0, best.x[0] * (Q0 + best.x[1] * 1e-5 - q), best.x[2], T)
    agree = int(((pred > 0) == (R1 > 0)).sum())
    return best.x[0], Q0 + best.x[1] * 1e-5, best.x[2], float(np.sqrt(((R1 - pred) ** 2).mean())), agree


if len(fates) >= 10:
    fs, fq, fD, rms, agree = fate_fit(fates, bands, (s, qs, D))
    fb = []
    for _ in range(min(a.boot, 60)):
        pick = rng.choice(len(runs), len(runs))
        ft = [x for i in pick for x in fates if x[0] == runs[i]]
        bd = [x for i in pick for x in bands if x[0] == runs[i]]
        if len(set(x[1] for x in ft)) < 3 or len(bd) < 2:
            continue
        fb.append(fate_fit(ft, bd, (fs, fq, fD))[:3])
    fb = np.array(fb)
    flo, fhi = np.percentile(fb, [16, 84], axis=0)
    print(f"\nfit to the final radii of all {len(fates)} droplets seeded with radius >= {a.rmin:.0f} (integrated law):")
    print(f"  s = {fs:.2f} ({flo[0]:.2f} .. {fhi[0]:.2f}), q* = {fq:.6f} ({flo[1]:.6f} .. {fhi[1]:.6f}), D = {fD:.3f} ({flo[2]:.3f} .. {fhi[2]:.3f})"
          f"   [bootstrap 68%, {len(fb)} resamplings]")
    print(f"  rms deviation of the final radius {rms:.0f} sites; survival or disappearance predicted correctly for {agree} of {len(fates)}")
    for q in sorted(set(f[1] for f in fates)):
        aq = fs * (fq - q)
        print(f"  {q:.5f}  a = {aq * 1e4:+.3f}e-4  R_c = " + (f"{fD / aq:.0f}" if aq > 0 else "none"))
    out["fates"] = dict(s=fs, qstar=fq, D=fD, lo=flo.tolist(), hi=fhi.tolist(), rms_R=rms, agree=agree, n=len(fates))

if actives:
    print("\nactive droplets in the absorbing phase (not used in the fits): (dA/dt) / 2 pi against the")
    print("prediction -s (q* - q) R - D of the pooled fit, by q and radius")
    key = sorted(set((q, round(R / 50) * 50) for _, q, R, _ in actives))
    byrun = {}
    for name, q, R, y in actives:
        byrun.setdefault((name, q), []).append((R, y))
    out["active"] = []
    for (name, q), v in sorted(byrun.items(), key=lambda kv: (kv[0][1], kv[1][0][0])):
        v = np.array(v)
        pred = -s * (qs - q) * v[:, 0].mean() - D
        rc = D / (s * (q - qs)) if q > qs else float("inf")
        se = v[:, 1].std(ddof=1) / math.sqrt(len(v)) if len(v) > 1 else float("nan")
        out["active"].append(dict(name=name, q=q, R=float(v[:, 0].mean()), n=len(v), y=float(v[:, 1].mean()), y_err=float(se),
                                  predicted=float(pred), Rc_active=float(rc)))
        print(f"  {name:24s} q = {q:.5f}  R = {v[:, 0].mean():5.0f}  n = {len(v):2d}  measured {v[:, 1].mean():+.4f}({se:.4f})  "
              f"predicted {pred:+.4f}   critical radius of an active droplet {rc:.0f}")
if a.json:
    a.json.write_text(json.dumps(out, indent=1))
if a.fig:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    qsu = sorted(set(q for _, q, *_ in drops))
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.0))
    cm = plt.get_cmap("viridis")
    for i, q in enumerate(qsu):
        col = cm(0.92 * i / max(1, len(qsu) - 1))
        pts = np.array([(R, y) for _, qq, R, y in drops if qq == q])
        # group by seeded size: bins of the mean radius
        order = np.argsort(pts[:, 0])
        pts = pts[order]
        edges = [0]
        for k in range(1, len(pts)):
            if pts[k, 0] > 1.18 * pts[edges[-1], 0] and k - edges[-1] >= 3:
                edges.append(k)
        edges.append(len(pts))
        for u, v in zip(edges[:-1], edges[1:]):
            g = pts[u:v]
            axes[0].errorbar(g[:, 0].mean(), g[:, 1].mean(), yerr=g[:, 1].std(ddof=1) / math.sqrt(len(g)) if len(g) > 1 else 0,
                             fmt="o", ms=4, color=col, capsize=2)
        rr = np.linspace(0, pts[:, 0].max() * 1.08, 50)
        axes[0].plot(rr, s * (qs - q) * rr - D, color=col, lw=1, label=f"q = {q:.5f}")
    axes[0].axhline(0, color="k", lw=0.6)
    axes[0].set_xlabel("droplet radius R (sites)")
    axes[0].set_ylabel(r"$(dA/dt)\,/\,2\pi$  (sites$^2$ per step)")
    axes[0].set_xscale("log")
    axes[0].set_xlim(150, 7000)
    axes[0].set_xticks([200, 500, 1000, 2000, 5000])
    axes[0].set_xticks([], minor=True)
    axes[0].set_xticklabels(["200", "500", "1000", "2000", "5000"])
    axes[0].legend(fontsize=7)
    qb = sorted(set(q for _, q, _ in bands)) or [0.04590, 0.04594]
    qq = np.linspace(min(qb) - 1e-5, max(qb) + 1e-5, 50)
    axes[1].plot(qq, s * (qs - qq) * 1e4, "k-", lw=1, label="s (q* - q), pooled fit")
    axes[1].axhline(0, color="k", lw=0.6)
    axes[1].axvline(qs, color="gray", ls="--", lw=0.8)
    axes[1].legend(fontsize=7)
    for q in sorted(set(q for _, q, _ in bands)):
        v = np.array([x for _, qq, x in bands if qq == q])
        axes[1].errorbar(q, v.mean() * 1e4, yerr=v.std(ddof=1) / math.sqrt(len(v)) * 1e4 if len(v) > 1 else 0, fmt="s", ms=4,
                         color="C1", capsize=2)
    axes[1].set_xlabel("q")
    axes[1].set_ylabel("flat-front speed (1e-4 sites per step)")
    axes[1].ticklabel_format(axis="x", style="plain", useOffset=False)
    plt.setp(axes[1].get_xticklabels(), rotation=30, ha="right")
    axes[1].set_title(f"s = {s:.1f}, q* = {qs:.5f}, D = {D:.3f}", fontsize=9)
    fig.tight_layout()
    fig.savefig(a.fig, dpi=130)
