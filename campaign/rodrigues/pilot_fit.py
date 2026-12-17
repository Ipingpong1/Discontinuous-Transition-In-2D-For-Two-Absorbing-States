"""Fits to the bulk table of a pilot campaign (output of reduce.py bulk):
straight-line (Curie-Weiss) and power-law extrapolations of 1/chi, and three forms for the
stationary density (power law, power law plus a constant, logarithm).

    python3 pilot_fit.py pilotA/bulk_rod_r0.125_y0.5_bulk.csv [--xmax 0.920] [--xc 0.9212] [--lo ...] [--lines ...]

Points with x > xmax (not stationary, or chi no longer small against L^2) are left out.
"""
import argparse
import csv

import numpy as np
from scipy.optimize import curve_fit

ap = argparse.ArgumentParser()
ap.add_argument("table")
ap.add_argument("--xmax", type=float, default=0.920)
ap.add_argument("--xc", type=float, default=0.9212, help="transition point held fixed in the constant-plus-power-law fit and used for starting values")
ap.add_argument("--lo", default="0.900,0.908,0.912", help="lower ends of the fit ranges")
ap.add_argument("--lines", default="0.900:0.912,0.908:0.916,0.912:0.918,0.916:0.920,0.918:0.920", help="ranges of the straight-line fits")
a = ap.parse_args()

rows = [r for r in csv.DictReader(open(a.table)) if r["alive"] == r["n"] and float(r["param"]) <= a.xmax + 1e-9]
x = np.array([float(r["param"]) for r in rows])
rho = np.array([float(r["rho"]) for r in rows]); rho_se = np.array([float(r["rho_sem"]) for r in rows])
chi = np.array([float(r["chi"]) for r in rows]); chi_se = np.array([float(r["chi_sem"]) for r in rows])
y, y_se = 1 / chi, chi_se / chi ** 2

LO = [float(v) for v in a.lo.split(",")]
print("Straight line through 1/chi (weighted), zero crossing:")
for lo, hi in [tuple(float(v) for v in w.split(":")) for w in a.lines.split(",")]:
    m = (x >= lo - 1e-9) & (x <= hi + 1e-9)
    if m.sum() < 2:
        continue
    p, cov = np.polyfit(x[m], y[m], 1, w=1 / y_se[m], cov="unscaled") if m.sum() > 2 else (np.polyfit(x[m], y[m], 1), None)
    x0 = -p[1] / p[0]
    print(f"  {lo:.3f}-{hi:.3f}  n={m.sum()}  slope {p[0]:8.3f}  zero at {x0:.5f}")

print("Power law 1/chi = A (xc - x)^gamma:")
for lo in LO:
    m = x >= lo - 1e-9
    f = lambda x, A, xc, g: A * np.clip(xc - x, 1e-9, None) ** g
    p, cov = curve_fit(f, x[m], y[m], p0=[1, a.xc, 1.2], sigma=y_se[m], absolute_sigma=True, maxfev=20000)
    c2 = np.sum(((y[m] - f(x[m], *p)) / y_se[m]) ** 2)
    e = np.sqrt(np.diag(cov))
    print(f"  x >= {lo:.3f}  n={m.sum()}  xc {p[1]:.5f}({e[1]:.5f})  gamma {p[2]:.3f}({e[2]:.3f})  chi2/dof {c2:.1f}/{m.sum() - 3}")

print("Density (unweighted; rms residual in units of 1e-4):")
forms = {
    "A (xc-x)^beta": (lambda x, A, xc, b: A * np.clip(xc - x, 1e-9, None) ** b, [1, a.xc + 0.0003, 0.2]),
    "rc + A (xc-x)^b, xc fixed": (lambda x, rc, A, b: rc + A * np.clip(a.xc - x, 1e-9, None) ** b, [0.1, 1, 0.5]),
    "1 / (a + b ln(1/(xc-x)))": (lambda x, a_, b, xc: 1 / (a_ + b * np.log(1 / np.clip(xc - x, 1e-9, None))), [1, 0.7, a.xc + 0.0003]),
}
for lo in LO[::2]:
    m = x >= lo - 1e-9
    for name, (f, p0) in forms.items():
        try:
            p, cov = curve_fit(f, x[m], rho[m], p0=p0, maxfev=40000)
        except RuntimeError:
            print(f"  x >= {lo:.3f}  {name}: no convergence")
            continue
        rms = np.sqrt(np.mean((rho[m] - f(x[m], *p)) ** 2))
        print(f"  x >= {lo:.3f}  {name}:  " + "  ".join(f"{v:.5g}" for v in p) + f"   rms {rms * 1e4:.1f}")
