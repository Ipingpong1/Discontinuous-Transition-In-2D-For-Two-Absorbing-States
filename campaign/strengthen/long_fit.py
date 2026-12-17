"""Front reversal and Curie-Weiss extrapolation from the reduced tables of a long series.

    python3 long_fit.py <front.csv> <bulk.csv> [--window 250000:1000000] [--out summary.json]

The tables come from analyze.py (front velocities per window with their zero; late-window
density and chi = L^2 <m^2> per probability).  The fit follows fig_p09.py of the draft:
q* is the zero of the velocity in the stated window; 1/chi of the points above q* at which
every run is still active is fitted by a straight line, each chi with at least a 5%
relative error; the fit is repeated without the lowest, the highest and the two highest
points; a free exponent is scanned in the position of the divergence.
"""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

REL_FLOOR = 0.05


def line_fit(x, y, s):
    x, y, s = map(np.asarray, (x, y, s))
    w = 1 / s ** 2
    A = np.vstack([x, np.ones_like(x)]).T
    cov = np.linalg.inv(A.T @ (A * w[:, None]))
    slope, icpt = cov @ (A.T @ (w * y))
    J = np.array([icpt / slope ** 2, -1 / slope])
    return slope, icpt, float(np.sqrt(J @ cov @ J)), float(np.sum(w * (y - slope * x - icpt) ** 2))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("front")
    ap.add_argument("bulk")
    ap.add_argument("--window", default="250000:1000000")
    ap.add_argument("--qstar", type=float, default=None, help="use this reversal point instead of the window zero")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    front = list(csv.DictReader(open(a.front)))
    bulk = list(csv.DictReader(open(a.bulk)))
    t0, t1 = (float(x) for x in a.window.split(":"))
    zeros = {f"{float(r['t0']):.0f}-{float(r['t1']):.0f}": (float(r["v"]), float(r["sem"])) for r in front if r["param"] == "zero"}
    print("front zeros by window:")
    for k, (z, e) in zeros.items():
        print(f"   {k}: {z:.6f}  (bootstrap sd {e:.1e})")
    for r in front:
        if r["param"] != "zero":
            print(f"   {float(r['t0']):.0f}-{float(r['t1']):.0f}  q={r['param']}  v={float(r['v']):+.3e} +- {float(r['sem']):.1e}  n={r['n']}/{r['n_total']}")
    q_star = a.qstar if a.qstar is not None else zeros[f"{t0:.0f}-{t1:.0f}"][0]
    b = [(float(r["param"]), int(r["n"]), int(r["alive"]), int(r["events"]), float(r["rho"]), float(r["rho_sem"]),
          float(r["chi"]), float(r["chi_sem"]), float(r["drift"]), float(r["drift_sem"]), r["half_times"]) for r in bulk]
    print(f"\nq* = {q_star:.6f}\n        q   n alive   rho        chi         drift")
    for x in b:
        print(f"  {x[0]:.5f} {x[1]:3d} {x[2]:4d}  {x[4]:.4f}({x[5]:.4f})  {x[6]:9.0f}({x[7]:.0f})  {x[8]:+.1e}({x[9]:.1e})  {x[10][:60]}")
    stat = [x for x in b if x[2] == x[1]]
    above = [x for x in stat if x[0] > q_star]
    q = np.array([x[0] for x in above]); chi = np.array([x[6] for x in above])
    ce = np.maximum(np.array([x[7] for x in above]), REL_FLOOR * chi)
    inv, invs = 1 / chi, ce / chi ** 2
    fits = {}
    for name, mask in (("all points above the reversal", np.ones(len(q), bool)),
                       ("without the lowest", q > q.min()), ("without the highest", q < q.max()),
                       ("without the two highest", q < np.sort(q)[-2]),
                       ("without the two lowest", q > np.sort(q)[1])):
        if mask.sum() < 3:
            continue
        slope, icpt, err, c2 = line_fit(q[mask], inv[mask], invs[mask])
        fits[name] = dict(q_s=float(-icpt / slope), err=err, amplitude=float(1 / slope), chi2=c2, dof=int(mask.sum() - 2),
                          gap_percent=float(100 * (1 + icpt / slope / q_star)))
    scan = []
    for q0 in np.arange(q.min() * 0.96, q.min() - 2e-6, 1e-6):
        xx = np.log(q - q0)
        w = (chi / ce) ** 2
        A = np.vstack([xx, np.ones_like(xx)]).T
        cov = np.linalg.inv(A.T @ (A * w[:, None]))
        bb = cov @ (A.T @ (w * np.log(chi)))
        scan.append((float(np.sum(w * (np.log(chi) - A @ bb) ** 2)), float(q0), float(-bb[0])))
    scan = np.array(scan)
    best = scan[scan[:, 0].argmin()]
    ok = scan[scan[:, 0] <= best[0] + 1]
    main_fit = fits["all points above the reversal"]
    q_s = main_fit["q_s"]
    rng = [min(f["q_s"] for f in fits.values()), max(f["q_s"] for f in fits.values())]
    summary = dict(q_star=q_star, q_star_by_window=zeros, curie_weiss=fits, q_s=q_s, q_s_range=rng,
                   gap_percent=100 * (1 - q_s / q_star), chi_fit_at_q_star=main_fit["amplitude"] / (q_star - q_s),
                   free_exponent_fit=dict(q0=best[1], gamma=best[2], chi2=best[0], dof=len(q) - 3,
                                          q0_range=[float(ok[:, 1].min()), float(ok[:, 1].max())],
                                          gamma_range=[float(ok[:, 2].min()), float(ok[:, 2].max())],
                                          gap_percent=100 * (1 - best[1] / q_star)),
                   points_above=[dict(q=float(x), chi=float(c), chi_fit=float(main_fit["amplitude"] / (x - q_s))) for x, c in zip(q, chi)])
    print()
    for name, f in fits.items():
        print(f"  {name:32s} q_s = {f['q_s']:.6f}({f['err']:.1e})  A = {f['amplitude']:.3f}  chi2 = {f['chi2']:.1f}/{f['dof']}  gap = {f['gap_percent']:.2f}%")
    fe = summary["free_exponent_fit"]
    print(f"  free exponent: gamma = {fe['gamma']:.2f} [{fe['gamma_range'][0]:.2f}, {fe['gamma_range'][1]:.2f}]  q0 = {fe['q0']:.6f} "
          f"[{fe['q0_range'][0]:.6f}, {fe['q0_range'][1]:.6f}]  chi2 = {fe['chi2']:.1f}/{fe['dof']}  gap = {fe['gap_percent']:.2f}%")
    print(f"  q_s range {rng[0]:.6f} - {rng[1]:.6f};  gap {summary['gap_percent']:.2f}%;  chi fit at q* = {summary['chi_fit_at_q_star']:.0f}")
    if a.out:
        Path(a.out).write_text(json.dumps(summary, indent=1) + "\n")


if __name__ == "__main__":
    main()
