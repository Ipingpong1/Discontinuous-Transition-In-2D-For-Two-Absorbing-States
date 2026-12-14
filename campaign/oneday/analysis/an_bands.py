"""Section 8, task 3: zero of the flat-front speed at the three new conditions, with an error.

    python3 s8_3_bands.py                 # writes s8_3_bands.json

Bands of an absorbing state cut into stationary states (families band_p09, band_eta, band_r075; 8192^2;
16 bands per value of g, two per source state, "s1a" and "s1b").  The width W(t) of a band comes from
band_widths of ../../../firstorder/drop/analyze_drop.py; the front speed is half the slope of W(t) for
t >= t_min (positive: the absorbing phase advances).  A value of g enters the determination of the zero
only if (i) no band has closed or filled the lattice (W between 300 and L - 1500 at the end) and (ii) the
bulk density of the reference strip changes by less than 1% between t_min and the end, so that the number
is a front speed and not the decay of the phase.  Zero: weighted straight line through the mean speeds of
the admitted values within WIN of the sign change; the error is the larger of the fit error and the
bootstrap over source states (the two bands of one state are resampled together).  Sensitivity: t_min and the window.
"""
import collections
import math
import re
import sys

import numpy as np

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent.parent.parent / "final" / "analysis" / "section8"))
import s8_common as C

sys.path.insert(0, str(C.OLD))
import carve  # noqa: E402
from analyze_drop import band_widths  # noqa: E402

CONDS = {"r1": dict(tmins=(5e5, 1e6), win=2.1e-5), "p09": dict(tmins=(5e5, 1e6), win=2.1e-5),
         "r075": dict(tmins=(1.33e6, 2.0e6, 2.67e6), win=2.1e-5)}
OD = __import__("pathlib").Path(__file__).resolve().parent.parent
res = {}


def zero(gl, v, e, weighted=True):
    w = 1 / e ** 2 if weighted else np.ones_like(e)
    A = np.stack([gl - gl.mean(), np.ones_like(gl)], axis=1)
    cov = np.linalg.inv(A.T @ (A * w[:, None])); c = cov @ (A.T @ (w * v))
    chi2 = float(((v - A @ c) ** 2 / e ** 2).sum())
    z = gl.mean() - c[1] / c[0]
    J = np.array([c[1] / c[0] ** 2, -1 / c[0]])
    return z, math.sqrt(J @ cov @ J), -c[0], math.sqrt(cov[0, 0]), chi2, len(gl) - 2


for key, cf in CONDS.items():
    runs = collections.defaultdict(dict)       # g -> state -> list of (t, W, rho_bulk)
    for line in list(open(OD / "analysis" / f"tasks_fb_{key}.tsv"))[1:]:
        name, g, L, src, T, snap, seed, discs = line.rstrip("\n").split("\t")
        dl = carve.parse_discs(discs)
        if dl[0][0] != "band" or not (OD / "out" / f"{name}.blk.npz").exists():
            continue
        st = re.search(r"_s(\d+)[ab]?$", name).group(1)
        runs[g].setdefault(st, []).append(band_widths(OD / "out" / f"{name}.blk.npz", dl) + (int(L),))
    out = res[key] = dict(speeds={}, zeros={})
    print(f"\n== {C.COND[key]['label']}: {sum(len(b) for s in runs.values() for b in s.values())} bands ==")
    for tmin in cf["tmins"]:
        print(f"t_min = {tmin:.3g}:  g, bands/states, speed (1e-4 per step), W at the end (min..max), bulk density change, admitted")
        pts = {}
        for g in sorted(runs, key=float):
            sp = {}; wend = []; drho = []
            for st, bl in runs[g].items():
                for t, W, rb, L in bl:
                    sel = t >= tmin
                    sp.setdefault(st, []).append(float(np.polyfit(t[sel], W[sel, 0], 1)[0]) / 2)
                    wend.append(W[-1, 0]); drho.append(rb[-1] / rb[sel][0] - 1)
            sm = np.array([np.mean(v) for v in sp.values()])          # one number per source state
            allv = np.concatenate(list(sp.values()))
            ok = min(wend) > 300 and max(wend) < L - 1500 and abs(np.mean(drho)) < 0.01
            pts[g] = dict(v=float(allv.mean()), err=float(sm.std(ddof=1) / math.sqrt(len(sm))), err_bands=float(allv.std(ddof=1) / math.sqrt(len(allv))),
                          n=len(allv), states=len(sm), by_state={k: v for k, v in sp.items()}, admitted=bool(ok),
                          W_end=[float(min(wend)), float(max(wend))], drho=float(np.mean(drho)))
            print(f"  {g:9s} {len(allv):2d}/{len(sm)}  {allv.mean() * 1e4:+7.3f}({pts[g]['err'] * 1e4:.3f})  {min(wend):6.0f}..{max(wend):6.0f}  {np.mean(drho) * 100:+6.2f}%  {'yes' if ok else 'no'}")
        out["speeds"][f"{tmin:g}"] = pts
        adm = [g for g in sorted(pts, key=float) if pts[g]["admitted"]]
        gl = np.array([float(g) for g in adm]); v = np.array([pts[g]["v"] for g in adm]); e = np.array([pts[g]["err"] for g in adm])
        # sign change of the admitted speeds
        i = int(np.argmax(v < 0)); g0 = 0.5 * (gl[i - 1] + gl[i]) if i > 0 else gl[0]
        for win in (cf["win"], cf["win"] + 1e-5, 1.1e-5):
            m = np.abs(gl - g0) <= win
            if m.sum() < 2:
                continue
            for weighted in (True,):
                z, ze, s, se_, chi2, dof = zero(gl[m], v[m], e[m], weighted)
                # bootstrap over source states, independently at each g
                rng = np.random.default_rng(1); zb = []
                for _ in range(2000):
                    vb = []
                    for g in np.array(adm)[m]:
                        st = list(pts[g]["by_state"].values()); pick = rng.integers(0, len(st), len(st))
                        vb.append(np.mean(np.concatenate([st[j] for j in pick])))
                    zb.append(zero(gl[m], np.array(vb), e[m], weighted)[0])
                lo, hi = np.percentile(zb, [16, 84])
                lab = f"tmin {tmin:g}, |g - g0| <= {win:.1e}, {'weighted' if weighted else 'unweighted'}"
                out["zeros"][lab] = dict(zero=z, err_fit=ze, boot=[float(lo), float(hi)], slope=s, slope_err=se_, chi2=chi2, dof=dof, points=int(m.sum()))
                print(f"    zero ({lab}; {m.sum()} values): {z:.7f} +- {ze:.1e} (fit), bootstrap [{lo:.7f}, {hi:.7f}]; slope {s:.2f}({se_:.2f}) per step; chi2 {chi2:.1f}/{dof}")
C.dump(res, OD / "analysis" / "bands.json")
