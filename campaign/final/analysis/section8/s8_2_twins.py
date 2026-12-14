"""Section 8, task 2: xi and chi of the unseeded twins (rule 2 of the design asks for "no trend in xi").

    python3 s8_2_twins.py                 # writes s8_2_twins.json

Twins: the state of the ladder, uncut, run at the target value of g for the length of the ladder
(families ladtw_p09, ladtw_eta, ladtw_r075: four lattices of 16384^2 per value; h2_twin_r1 for p = 1/2).
Per value of g: bond density, and chi and xi from the Ornstein-Zernike fit 1/S = (1 + xi^2 k^2)/chi over
k xi < 1 (oz_fit of ../../../firstorder/gpu/analyze_oz.py) of the structure factor averaged over the
snapshots of a window.  Windows: 5-35% ("early") and 70-100% ("late") of the run; the snapshot at t = 0 is
left out.  Errors: standard error over the lattices.  Trend: (late - early) / early, with its error, and
the slope of a straight line through the per-snapshot values of all lattices (per 1e6 steps).
Droplets in the twins: the metastable phase nucleates absorbing droplets, and one droplet adds weight to
S(k) at small k.  For every lattice the block map of the last snapshot gives the absorbed fraction (blocks
without an unlike pair) and the radius of the largest connected absorbed region, sqrt(area / pi).  The
columns "xi late, R < 300" use only the lattices whose largest region stays below radius 300 at the end (an ad hoc cut: at the reversal the largest void of the stationary phase
already has radius 150 to 250 by this measure).
"""
import collections
import re
import sys

import numpy as np
from scipy import ndimage

import s8_common as C

sys.path.insert(0, str(C.AN.parent.parent / "firstorder" / "gpu"))
from analyze_oz import oz_fit  # noqa: E402

FAM = {"p09": "ladtw_p09", "eta": "ladtw_eta", "r075": "ladtw_r075", "r1": "h2_twin_r1"}


def se(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]          # a failed fit (nan) is left out
    if len(x) == 0:
        return float("nan"), float("nan")
    return float(x.mean()), float(x.std(ddof=1) / np.sqrt(len(x))) if len(x) > 1 else float("nan")


res = {}
for key, fam in FAM.items():
    G = collections.defaultdict(list)
    for f in sorted(C.OUT.glob(fam + "_*.corr.npz")):
        m = re.match(fam + r"_[gq]([\d.]+)(?:_L\d+)?_s(\d+)", f.name)
        G[m.group(1)].append(f)
    print(f"\n== {C.COND[key]['label']} ({fam}) ==")
    print(f"{'g':>9} {'n':>2} {'T':>8} | {'rho early':>10} {'rho late':>10} {'change':>8} | {'xi early':>10} {'xi late':>10} {'change':>12} {'slope/1e6':>12} | "
          f"{'chi early':>10} {'chi late':>10} {'change':>12} | bins")
    res[key] = {}
    for g in sorted(G, key=float):
        rows = []; snaps = []
        for f in G[g]:
            d = np.load(f); L = int(d["Lx"]); t = d["t"].astype(float); T = t[-1]
            ts = np.loadtxt(str(f).replace(".corr.npz", ".txt"))
            k = 2 * np.pi * np.arange(1, d["S"].shape[1] + 1) / L
            w = {}
            for lab, lo, hi in (("early", 0.05, 0.35), ("late", 0.70, 1.0)):
                sel = (t >= lo * T) & (t <= hi * T) & (t > 0)
                chi, xi, nb = oz_fit(k, d["S"][sel].mean(axis=0))
                tt = (ts[:, 0] >= lo * T) & (ts[:, 0] <= hi * T)
                w[lab] = dict(chi=chi, xi=xi, nb=nb, rho=ts[tt, 2].mean(), nsnap=int(sel.sum()))
            b = np.load(str(f).replace(".corr.npz", ".blk.npz")); bs = int(b["block"]); z = b["bond"][-1] == 0
            lab, nl = ndimage.label(z)
            w["X_end"] = float(z.mean())
            w["Rmax_end"] = float(np.sqrt(np.bincount(lab.ravel())[1:].max() * bs * bs / np.pi)) if nl else 0.0
            w["absorbed"] = "absorbed 1" in open(str(f).replace(".corr.npz", ".txt")).read()[-300:]
            rows.append(w)
            for i in np.nonzero(t > 0.05 * T)[0]:
                c, x, _ = oz_fit(k, d["S"][i])
                snaps.append((t[i], c, x))
        o = dict(n=len(rows), T=T, L=L)
        for q in ("rho", "xi", "chi"):
            e = se([r["early"][q] for r in rows]); l = se([r["late"][q] for r in rows])
            rel = [r["late"][q] / r["early"][q] - 1 for r in rows]
            o[q] = dict(early=e, late=l, change=se(rel))
        sn = np.array(snaps); ok = np.isfinite(sn[:, 2])
        p, cov = np.polyfit(sn[ok, 0] / 1e6, sn[ok, 2], 1, cov=True)
        o["xi_slope_per_1e6"] = [float(p[0]), float(np.sqrt(cov[0, 0]))]
        o["xi_snapshots_nan"] = int((~ok).sum())
        o["bins"] = [r["late"]["nb"] for r in rows]
        o["Rmax_end"] = [r["Rmax_end"] for r in rows]; o["X_end"] = [r["X_end"] for r in rows]
        o["xi_late_each"] = [r["late"]["xi"] for r in rows]; o["xi_early_each"] = [r["early"]["xi"] for r in rows]
        clean = [r for r in rows if r["Rmax_end"] < 300]
        o["clean"] = dict(n=len(clean), xi_early=se([r["early"]["xi"] for r in clean]) if clean else None,
                          xi_late=se([r["late"]["xi"] for r in clean]) if clean else None,
                          change=se([r["late"]["xi"] / r["early"]["xi"] - 1 for r in clean]) if clean else None)
        res[key][g] = o
        print(f"{g:>9} {o['n']:2d} {T:8.2e} | {o['rho']['early'][0]:.5f}    {o['rho']['late'][0]:.5f}  {o['rho']['change'][0] * 100:+6.2f}% | "
              f"{o['xi']['early'][0]:5.1f}({o['xi']['early'][1]:4.1f}) {o['xi']['late'][0]:5.1f}({o['xi']['late'][1]:4.1f}) "
              f"{o['xi']['change'][0] * 100:+5.1f}({o['xi']['change'][1] * 100:4.1f})% {p[0]:+5.1f}({np.sqrt(cov[0, 0]):3.1f}) | "
              f"{o['chi']['early'][0]:6.0f}({o['chi']['early'][1]:4.0f}) {o['chi']['late'][0]:6.0f}({o['chi']['late'][1]:4.0f}) "
              f"{o['chi']['change'][0] * 100:+5.1f}({o['chi']['change'][1] * 100:4.1f})% | {min(o['bins'])}-{max(o['bins'])}")
        print(f"{'':12s} per lattice: xi early " + " ".join(f"{x:5.0f}" for x in o["xi_early_each"]) + "; xi late " + " ".join(f"{x:5.0f}" for x in o["xi_late_each"])
              + "; largest absorbed region at the end, radius " + " ".join(f"{x:5.0f}" for x in o["Rmax_end"])
              + (f"; lattices with R < 300: {o['clean']['n']}, xi {o['clean']['xi_early'][0]:.1f} -> {o['clean']['xi_late'][0]:.1f} ({o['clean']['change'][0] * 100:+.1f}({o['clean']['change'][1] * 100:.1f})%)" if o["clean"]["n"] else "; no lattice without a droplet"))
C.dump(res, C.HERE / "s8_2_twins.json")
