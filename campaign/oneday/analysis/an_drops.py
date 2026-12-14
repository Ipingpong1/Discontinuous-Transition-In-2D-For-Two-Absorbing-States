"""Experiment 1 of the one-day campaign: critical radii on small lattices and the unseeded copies.

    python3 an_drops.py [--skip-reduce]        # writes sd_C.json (analyze_drop.py, unchanged) and drops.json

Rules: ../README.md, "Rules fixed before the runs".  Growth criterion, radius and counts as in
../../final/analysis/section8/s8_1_growth_law.py (counts, r50, copied here unchanged); twin measures as
s8_2_twins.py (Ornstein-Zernike fit; largest absorbed region on blocks of 32 sites, here at every
snapshot after t = 0, not only the last).
"""
import collections
import json
import math
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
from scipy import ndimage
from scipy.optimize import minimize
from scipy.stats import fisher_exact

HERE = Path(__file__).resolve().parent
OD = HERE.parent
CAMP = OD.parent
sys.path.insert(0, str(CAMP / "firstorder" / "gpu"))
from analyze_oz import oz_fit  # noqa: E402

TMIN = {"r1": 1e5, "p09": 3e5, "r075": 4e5}
# large lattices (campaign/final, RESULTS.md Section 1): R_50 with its 68% interval, critical radius of the pooled law
BIG = {"r1": {"0.04588": (313, 298, 328, 310), "0.04590": (484, 465, 504, 463)},
       "p09": {"0.012003": (803, 770, 838, 726), "0.012008": (1107, 1053, 1170, 1004)},
       "r075": {"0.043475": (773, 738, 813, 734), "0.043480": (1119, 1072, 1170, 1000)}}
# counts of the large lattices at the radii also run here (campaign/final README: grown / seeded)
out = {}


def r50(pts):
    """Radius at which half of the droplets grow: logistic in ln R0, maximum likelihood (s8_1_growth_law.r50)."""
    pts = sorted(pts)
    if len(pts) < 3 or all(k == 0 for _, _, k in pts) or all(k == n for _, n, k in pts):
        return None
    R = np.array([p[0] for p in pts]); n = np.array([p[1] for p in pts]); k = np.array([p[2] for p in pts])

    def nll(par):
        z = par[1] * (np.log(R) - par[0])
        return float(np.sum(n * np.logaddexp(0, z) - k * z))
    best = min((minimize(nll, [math.log(R0), w], method="Nelder-Mead") for R0 in (R[len(R) // 2], R[1], R[-2]) for w in (3.0, 8.0)),
               key=lambda o: o.fun)
    grid = np.linspace(best.x[0] - 1.0, best.x[0] + 1.0, 801)
    prof = np.array([minimize(lambda w: nll([m, w[0]]), [best.x[1]], method="Nelder-Mead").fun for m in grid])
    ok = grid[prof < best.fun + 0.5]
    return dict(R50=float(math.exp(best.x[0])), lo=float(math.exp(ok[0])), hi=float(math.exp(ok[-1])), width=float(best.x[1]))


def se(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    return (float(x.mean()), float(x.std(ddof=1) / np.sqrt(len(x)))) if len(x) > 1 else (float("nan"), float("nan"))


for cond in ("r1", "p09", "r075"):
    js = HERE / f"sd_{cond}.json"
    if "--skip-reduce" not in sys.argv or not js.exists():
        subprocess.run([sys.executable, str(CAMP / "firstorder" / "drop" / "analyze_drop.py"), str(HERE / f"tasks_sd_{cond}.tsv"),
                        "--out", str(OD / "out"), "--tmin", str(TMIN[cond]), "--json", str(js), "--quiet"], check=True,
                       stdout=open(HERE / f"sd_{cond}.log", "w"))
    dr = json.load(open(js))["droplets"]
    cnt = collections.defaultdict(lambda: [0, 0, 0])
    for x in dr:
        L = int(re.search(r"_L(\d+)_", x["name"]).group(1))
        c = cnt[(x["q"], L, int(round(x["R0"])))]
        c[0] += 1
        c[1] += int(x["R_end"] > x["R_tmin"] and x["vanished_at"] is None)
        c[2] += int(x["vanished_at"] is not None)
    res = out[cond] = dict(counts={f"{q} L{L} R{R}": v for (q, L, R), v in sorted(cnt.items())}, r50={}, fisher={}, twins={})
    print(f"\n==== {cond}: {len(dr)} droplets, t_min {TMIN[cond]:g} ====")
    for q in sorted({k[0] for k in cnt}, key=float):
        big = BIG[cond][q]
        print(f" q = {q}   (large lattices: R_50 = {big[0]} [{big[1]}, {big[2]}], critical radius {big[3]})")
        sizes = sorted({k[1] for k in cnt if k[0] == q})
        for L in sizes:
            print(f"   L = {L}: grown / seeded  " + "  ".join(f"R{R}: {v[1]}/{v[0]}" for (qq, LL, R), v in sorted(cnt.items()) if qq == q and LL == L))
        sets = {f"L{L}": [(R, v[0], v[1]) for (qq, LL, R), v in cnt.items() if qq == q and LL == L] for L in sizes}
        # all sizes together, counts at a radius run on two sizes added
        allp = collections.defaultdict(lambda: [0, 0])
        for (qq, LL, R), v in cnt.items():
            if qq == q and not (cond == "r1" and LL == 2048):      # 2048^2 is the size test, not part of the main set
                allp[R][0] += v[0]; allp[R][1] += v[1]
        sets["main"] = [(R, n, k) for R, (n, k) in allp.items()]
        for lab, pts in sets.items():
            f = r50(pts)
            if f is None:
                continue
            sig_new = (math.log(f["hi"]) - math.log(f["lo"])) / 2
            sig_big = (math.log(big[2]) - math.log(big[1])) / 2
            z = (math.log(f["R50"]) - math.log(big[0])) / math.hypot(sig_new, sig_big)
            res["r50"][f"{q} {lab}"] = dict(f, ratio=f["R50"] / big[0], z=z)
            print(f"   R_50 ({lab}): {f['R50']:.0f} [{f['lo']:.0f}, {f['hi']:.0f}]   ratio to the large lattices {f['R50'] / big[0]:.3f}, {z:+.1f} combined standard errors")
        for R in sorted({k[2] for k in cnt if k[0] == q}):
            both = [(L, cnt[(q, L, R)]) for L in sizes if (q, L, R) in cnt]
            if len(both) == 2:
                (L1, a), (L2, b) = both
                p = fisher_exact([[a[1], a[0] - a[1]], [b[1], b[0] - b[1]]])[1]
                res["fisher"][f"{q} R{R}"] = dict(sizes=[L1, L2], grown=[a[1], b[1]], seeded=[a[0], b[0]], p=float(p))
                print(f"   size test R = {R}: {a[1]}/{a[0]} on {L1}^2 against {b[1]}/{b[0]} on {L2}^2, Fisher p = {p:.2f}")

    # ---- unseeded copies ------------------------------------------------------------------------------
    G = collections.defaultdict(list)
    for f in sorted((OD / "out").glob(f"stw_{cond}_*.corr.npz")):
        m = re.match(rf"stw_{cond}_g([\d.]+)_L(\d+)_s(\d+)", f.name)
        G[(m.group(1), int(m.group(2)))].append(f)
    print("  unseeded copies: q, L, n | not nucleated (largest region below the critical radius at every snapshot) | xi early -> late of those, change | "
          "density change | largest region, median and maximum")
    for (q, L), files in sorted(G.items(), key=lambda kv: (float(kv[0][0]), kv[0][1])):
        Rc = BIG[cond][q][3]
        rows = []
        for f in files:
            d = np.load(f); t = d["t"].astype(float); T = t[-1]
            k = 2 * np.pi * np.arange(1, d["S"].shape[1] + 1) / L
            ts = np.loadtxt(str(f).replace(".corr.npz", ".txt"))
            w = {}
            for lab, lo, hi in (("early", 0.05, 0.35), ("late", 0.70, 1.0)):
                sel = (t >= lo * T) & (t <= hi * T) & (t > 0)
                chi, xi, nb = oz_fit(k, d["S"][sel].mean(axis=0))
                tt = (ts[:, 0] >= lo * T) & (ts[:, 0] <= hi * T)
                w[lab] = dict(xi=xi, chi=chi, rho=ts[tt, 2].mean())
            b = np.load(str(f).replace(".corr.npz", ".blk.npz")); bs = int(b["block"]); c = 32 // bs
            rmax = 0.0
            for i in range(len(b["t"])):
                if b["t"][i] == 0:
                    continue
                bond = b["bond"][i]; n = bond.shape[0]
                z = bond.reshape(n // c, c, n // c, c).sum(axis=(1, 3)) == 0
                lab_, nl = ndimage.label(z)
                if nl:
                    rmax = max(rmax, float(np.sqrt(np.bincount(lab_.ravel())[1:].max() * 32 * 32 / np.pi)))
            w["Rmax"] = rmax
            w["absorbed"] = "absorbed 1" in open(str(f).replace(".corr.npz", ".txt")).read()[-300:]
            rows.append(w)
        clean = [r for r in rows if r["Rmax"] < Rc and not r["absorbed"]]
        xe = se([r["early"]["xi"] for r in clean]); xl = se([r["late"]["xi"] for r in clean])
        ch = se([r["late"]["xi"] / r["early"]["xi"] - 1 for r in clean])
        rho = se([r["late"]["rho"] / r["early"]["rho"] - 1 for r in rows])
        xall = se([r["late"]["xi"] / r["early"]["xi"] - 1 for r in rows])
        rm = [r["Rmax"] for r in rows]
        frac = len(clean) / len(rows)
        passed = frac >= 0.75 and (abs(ch[0]) < 0.15 or abs(ch[0]) < 2 * ch[1])
        res["twins"][f"{q} L{L}"] = dict(n=len(rows), clean=len(clean), Rc=Rc, xi_early=xe, xi_late=xl, xi_change_clean=ch, xi_change_all=xall,
                                         rho_change=rho, Rmax_median=float(np.median(rm)), Rmax_max=float(max(rm)), Rmax=rm, rule1=bool(passed))
        print(f"   {q} {L:5d} {len(rows):2d} | {len(clean):2d}/{len(rows)} | {xe[0]:6.1f}({xe[1]:.1f}) -> {xl[0]:6.1f}({xl[1]:.1f}), {ch[0] * 100:+5.1f}({ch[1] * 100:.1f})% "
              f"(all lattices {xall[0] * 100:+5.1f}({xall[1] * 100:.1f})%) | {rho[0] * 100:+.2f}% | {np.median(rm):.0f}, {max(rm):.0f} (critical radius {Rc}) | rule 1 {'met' if passed else 'NOT met'}")

json.dump(out, open(HERE / "drops.json", "w"), indent=1)
