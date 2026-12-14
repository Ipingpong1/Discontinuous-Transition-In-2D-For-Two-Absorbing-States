"""Susceptibility and correlation length of the active phase from the structure factor of the snapshots.

    python3 analyze_oz.py [--out out] [--family scan_L8192] [--from 1.5e6] [--to inf] [--qc 0.04586]
                          [--scan 6e-4] [--fig file] [--json file]

For every finished run the structure factor S(k) (reduce_snap.py; S(k -> 0) is the magnetic second
moment per site, chi) is averaged over the snapshots with physical time --from <= rt <= --to and fitted to the
Ornstein-Zernike form 1 / S = (1 + xi^2 k^2) / chi over k xi < KXI (iterated).  Means and standard
errors are over runs.  Then, for the probabilities at which every run is still active and the density
of the last third of the run is within 2% of that of the middle third (column "stat"):

  1 / chi  = (q - q_s) / A          (straight line, and a free exponent)
  1 / xi^2 = (q - q_xi) / B
  1 / rho  = a + b ln[1 / (q - q_c)] for a given q_c (generalized-voter form of a stationary density)

and the same logarithmic form in time, 1 / rho = a_t + b_t ln(rt), for the common early part of all
runs.  Groups are (family, r, L, q); r is read from the task name.

First-order series (r = 1): --qc defaults to 0.04586, the point at which finite-size scaling of the
lifetimes would put a generalized-voter transition; the free-exponent scan of the divergence point
covers --scan below the lowest stationary probability (the susceptibility extrapolates to 0.0457).
With --to the window can be put before the decay of the metastable phase (for example --from 1e5
--to 5e5 at q = 0.04588); the column "stat" always refers to the whole run.
"""
import argparse
import collections
import json
import re
from pathlib import Path

import numpy as np

KXI = 1.0
HERE = Path(__file__).resolve().parent


def oz_fit(k, S):
    """Fit 1/S = (1 + xi^2 k^2)/chi over k xi < KXI, at least 6 bins.  Returns chi, xi, number of bins."""
    n = 12
    for _ in range(30):
        c = np.polyfit(k[:n] ** 2, 1 / S[:n], 1)
        if c[0] <= 0 or c[1] <= 0:
            return float("nan"), float("nan"), n
        xi = np.sqrt(c[0] / c[1])
        n2 = int(np.clip(np.searchsorted(k, KXI / xi), 6, len(k)))
        if n2 == n:
            break
        n = n2
    return 1 / c[1], xi, n


def mean_se(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if len(x) == 0:
        return float("nan"), float("nan")
    return float(x.mean()), float(x.std(ddof=1) / np.sqrt(len(x))) if len(x) > 1 else float("nan")


def wls(x, y, e):
    w = 1 / np.asarray(e) ** 2
    A = np.vstack([x, np.ones(len(x))]).T
    cov = np.linalg.inv(A.T @ (A * w[:, None]))
    c = cov @ (A.T @ (w * y))
    return c, cov, float((w * (y - A @ c) ** 2).sum())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(HERE / "out"))
    ap.add_argument("--family", default="")
    ap.add_argument("--from", dest="t0", type=float, default=1.5e6)
    ap.add_argument("--to", dest="t1", type=float, default=float("inf"))
    ap.add_argument("--qc", type=float, default=0.04586)
    ap.add_argument("--scan", type=float, default=6.0e-4)
    ap.add_argument("--fig", default="")
    ap.add_argument("--json", default="")
    ap.add_argument("--export", default="", help="directory for the reduced tables of the manuscript figure")
    a = ap.parse_args()
    G = collections.defaultdict(list)
    for f in sorted(Path(a.out).glob("*.corr.npz")):
        m = re.match(r"(\w+?)_r([\d.]+)_q([\d.]+)_L(\d+)_s(\d+)\.corr$", f.stem + "")
        m = m or re.match(r"(\w+?)_r([\d.]+)_q([\d.]+)_L(\d+)_s(\d+)", f.name)
        fam, r, q, L = m.group(1), float(m.group(2)), m.group(3), int(m.group(4))
        if fam == "pilot" or (a.family and fam != a.family):
            continue
        txt = Path(str(f).replace(".corr.npz", ".txt"))
        if not txt.exists() or "# done" not in txt.read_text()[-400:]:
            continue
        ts = np.loadtxt(txt)
        d = np.load(f)
        rt = d["t"] * r
        T = ts[-1, 0] * r
        t0 = a.t0 if a.t0 < T else T / 2
        sel = (rt >= t0) & (rt <= a.t1)
        if not sel.any():
            continue
        k = 2 * np.pi * np.arange(1, d["S"].shape[1] + 1) / L
        chi, xi, nb = oz_fit(k, d["S"][sel].mean(axis=0))
        # the two halves of the averaging window, for a drift of chi and xi
        idx = np.nonzero(sel)[0]
        h = [oz_fit(k, d["S"][part].mean(axis=0)) for part in (idx[:len(idx) // 2], idx[len(idx) // 2:])]
        x = ts[:, 0] * r
        third = [ts[(x > lo * T) & (x <= hi * T), 2].mean() for lo, hi in ((1 / 3, 2 / 3), (2 / 3, 1.0))]
        late = ts[(x >= t0) & (x <= a.t1)]
        G[(fam, r, L, q)].append(dict(chi=chi, xi=xi, nb=nb, chi_h=(h[0][0], h[1][0]), xi_h=(h[0][1], h[1][1]),
                                      rho=late[:, 2].mean(), rho_mid=third[0], rho_late=third[1],
                                      m2=float(((2 * late[:, 1] - 1) ** 2).mean() * L * L),
                                      mabs=float(abs(2 * ts[-1, 1] - 1)), S=d["S"][sel].mean(axis=0), k=k, ts=ts, r=r))
    rows = []
    print(f"averaging window: {a.t0:g} <= rt <= {a.t1:g} (second half of shorter runs); errors over runs")
    print(f"{'family':12s} {'r':>5} {'L':>6} {'q':>8} {'n':>2} {'rho':>12} {'late/mid':>8} {'chi (OZ)':>16} {'xi (OZ)':>12} "
          f"{'chi halves':>19} {'xi halves':>13} {'chi_L series':>13} stat")
    for (fam, r, L, q), runs in sorted(G.items()):
        rho, chi, xi = (mean_se([u[key] for u in runs]) for key in ("rho", "chi", "xi"))
        ratio = np.mean([u["rho_late"] for u in runs]) / np.mean([u["rho_mid"] for u in runs])
        ch = [np.nanmean([u["chi_h"][i] for u in runs]) for i in (0, 1)]
        xh = [np.nanmean([u["xi_h"][i] for u in runs]) for i in (0, 1)]
        stat = abs(ratio - 1) < 0.02
        rows.append(dict(family=fam, r=r, L=L, q=q, n=len(runs), rho=rho, ratio=float(ratio), chi=chi, xi=xi,
                         chi_halves=ch, xi_halves=xh, chi_series=mean_se([u["m2"] for u in runs]), stationary=bool(stat)))
        print(f"{fam:12s} {r:5g} {L:6d} {q:>8} {len(runs):2d} {rho[0]:.4f}({rho[1]:.4f}) {ratio:8.3f} "
              f"{chi[0]:9.3g}({chi[1]:.2g}) {xi[0]:7.1f}({xi[1]:.1f}) {ch[0]:9.3g} {ch[1]:9.3g} {xh[0]:6.1f} {xh[1]:6.1f} "
              f"{rows[-1]['chi_series'][0]:13.3g} {'yes' if stat else 'no'}")
    res = dict(rows=rows, fits={})
    for fam, r, L in sorted({(x["family"], x["r"], x["L"]) for x in rows}):
        sub = [x for x in rows if (x["family"], x["r"], x["L"]) == (fam, r, L) and x["stationary"] and x["n"] > 1]
        if len(sub) < 4:
            continue
        q = np.array([float(x["q"]) for x in sub])
        chi, dchi = np.array([x["chi"] for x in sub]).T
        xi, dxi = np.array([x["xi"] for x in sub]).T
        rho, drho = np.array([x["rho"] for x in sub]).T
        print(f"\n{fam}  r = {r:g}, L = {L}: fits to the {len(sub)} stationary probabilities {sub[0]['q']} to {sub[-1]['q']}")
        out = {}
        c, cov, x2 = wls(q, 1 / chi, dchi / chi ** 2)
        qs = -c[1] / c[0]
        J = np.array([c[1] / c[0] ** 2, -1 / c[0]])
        out["curie_weiss"] = dict(q_s=float(qs), err=float(np.sqrt(J @ cov @ J)), A=float(1 / c[0]), chi2=x2, dof=len(q) - 2)
        print(f"  1/chi  linear: q_s  = {qs:.6f}({np.sqrt(J @ cov @ J):.1e})  A = {1 / c[0]:.3f}  chi2 = {x2:.1f}/{len(q) - 2}")
        c, cov, x2 = wls(q, 1 / xi ** 2, 2 * dxi / xi ** 3)
        qx = -c[1] / c[0]
        J = np.array([c[1] / c[0] ** 2, -1 / c[0]])
        out["xi"] = dict(q_xi=float(qx), err=float(np.sqrt(J @ cov @ J)), B=float(1 / c[0]), chi2=x2, dof=len(q) - 2)
        print(f"  1/xi^2 linear: q_xi = {qx:.6f}({np.sqrt(J @ cov @ J):.1e})  xi^2 (q - q_xi) = {1 / c[0]:.3f}  chi2 = {x2:.1f}/{len(q) - 2}")
        # free exponents by a scan of the divergence point
        for name, y, dy in (("chi", chi, dchi), ("xi", xi, dxi)):
            best = None
            for q0 in np.linspace(q[0] - a.scan, q[0] - 2.0e-6, 600):
                cc, cv, xx = wls(np.log(q - q0), np.log(y), dy / y)
                if best is None or xx < best[0]:
                    best = (xx, q0, -cc[0])
            ok = [q0 for q0 in np.linspace(q[0] - a.scan, q[0] - 2.0e-6, 600) if wls(np.log(q - q0), np.log(y), dy / y)[2] < best[0] + 1]
            ex = [-wls(np.log(q - q0), np.log(y), dy / y)[0][0] for q0 in (ok[0], ok[-1])]
            out["free_" + name] = dict(q0=float(best[1]), q0_lo=float(ok[0]), q0_hi=float(ok[-1]), exponent=float(best[2]),
                                       exp_range=[float(min(ex)), float(max(ex))], chi2=float(best[0]), dof=len(q) - 3)
            print(f"  {name} ~ (q - q0)^-x: q0 = {best[1]:.6f} [{ok[0]:.6f}, {ok[-1]:.6f}]  x = {best[2]:.2f} "
                  f"[{min(ex):.2f}, {max(ex):.2f}]  chi2 = {best[0]:.1f}/{len(q) - 3}")
        for qc in (a.qc - 1.0e-5, a.qc, a.qc + 0.5e-5):
            c, cov, x2 = wls(np.log(1 / (q - qc)), 1 / rho, drho / rho ** 2)
            out[f"log_qc{qc:.6f}"] = dict(a=float(c[1]), b=float(c[0]), b_err=float(np.sqrt(cov[0, 0])), chi2=x2, dof=len(q) - 2)
            print(f"  1/rho = a + b ln[1/(q - {qc:.6f})]: b = {c[0]:.3f}({np.sqrt(cov[0, 0]):.3f})  a = {c[1]:.2f}  chi2 = {x2:.1f}/{len(q) - 2}")
        # logarithmic decay in time, common to all runs of the group before they separate
        ts_all = [u["ts"] for key, runs in G.items() if key[:3] == (fam, r, L) for u in runs]
        nmin = min(len(t) for t in ts_all)
        x = ts_all[0][:nmin, 0] * r
        rho_t = np.mean([t[:nmin, 2] for t in ts_all], axis=0)
        for lo, hi in ((1e2, 1e3), (1e3, 1e4), (1e4, 1e5)):
            s = (x >= lo) & (x <= hi)
            if s.sum() > 3:
                cc = np.polyfit(np.log(x[s]), 1 / rho_t[s], 1)
                out[f"log_t_{lo:g}_{hi:g}"] = dict(a=float(cc[1]), b=float(cc[0]))
                print(f"  1/rho = a_t + b_t ln(rt) over rt = {lo:g}-{hi:g} (all runs): b_t = {cc[0]:.3f}  a_t = {cc[1]:.2f}")
        res["fits"][f"{fam}_r{r:g}_L{L}"] = out
    if a.json:
        json.dump(res, open(a.json, "w"), indent=1)
    if a.export:
        ex = Path(a.export)
        ex.mkdir(parents=True, exist_ok=True)
        with open(ex / "oz_table.csv", "w") as f:
            f.write("family,r,L,q,runs,rho,rho_sem,late_over_mid,chi,chi_sem,xi,xi_sem,stationary\n")
            for x in rows:
                f.write(f"{x['family']},{x['r']:g},{x['L']},{x['q']},{x['n']},{x['rho'][0]:.6f},{x['rho'][1]:.6f},{x['ratio']:.4f},"
                        f"{x['chi'][0]:.5g},{x['chi'][1]:.3g},{x['xi'][0]:.5g},{x['xi'][1]:.3g},{int(x['stationary'])}\n")
        # run-averaged density against physical time, thinned to about 40 points per decade
        with open(ex / "traces.csv", "w") as f:
            f.write("family,r,L,q,runs,rt,rho\n")
            for (fam, r, L, q), runs in sorted(G.items()):
                nmin = min(len(u["ts"]) for u in runs)
                x = runs[0]["ts"][:nmin, 0] * r
                y = np.mean([u["ts"][:nmin, 2] for u in runs], axis=0)
                keep = np.unique(np.searchsorted(x, np.logspace(np.log10(x[1]), np.log10(x[-1]), 240)).clip(0, nmin - 1))
                for i in keep:
                    f.write(f"{fam},{r:g},{L},{q},{len(runs)},{x[i]:.6g},{y[i]:.6f}\n")
        json.dump(dict(window_from=a.t0, kxi=KXI, fits=res["fits"]), open(ex / "fits.json", "w"), indent=1)
        print("exported to", ex)
    if a.fig:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 3, figsize=(13, 4))
        for (fam, r, L, q), runs in sorted(G.items()):
            S = np.mean([u["S"] for u in runs], axis=0)
            if L == 8192:
                ax[0].loglog(runs[0]["k"], S, label=q, lw=0.9)
        ax[0].set(xlabel="k", ylabel="S(k)", title="L = 8192")
        ax[0].legend(fontsize=6, ncol=2)
        for mk, L in (("o", 4096), ("s", 8192), ("^", 16384)):
            sub = [x for x in rows if x["L"] == L and x["stationary"]]
            if sub:
                q = np.array([float(x["q"]) for x in sub])
                ax[1].errorbar(q, [1e5 / x["chi"][0] for x in sub], [1e5 * x["chi"][1] / x["chi"][0] ** 2 for x in sub], fmt=mk, ms=4, label=f"L={L}")
                ax[2].errorbar(q, [1e4 / x["xi"][0] ** 2 for x in sub], [2e4 * x["xi"][1] / x["xi"][0] ** 3 for x in sub], fmt=mk, ms=4, label=f"L={L}")
        ax[1].set(xlabel="q", ylabel=r"$10^5/\chi$")
        ax[2].set(xlabel="q", ylabel=r"$10^4/\xi^2$")
        for x in ax[1:]:
            x.tick_params(axis="x", labelrotation=30, labelsize=8)
            x.axvline(a.qc, color="gray", lw=0.6)
            x.axhline(0, color="gray", lw=0.6)
            x.legend(fontsize=7)
        fig.tight_layout()
        fig.savefig(a.fig, dpi=130)
        print("wrote", a.fig)


if __name__ == "__main__":
    main()
