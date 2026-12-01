"""Second rule, w(j) = alpha R(j) + eta [j in {1,2,4,5}], alpha = 1/2: fronts and active branch.

    python3 fig_eta_rule.py            plot from figure_data/eta_rule/*.csv
    python3 fig_eta_rule.py --copy     first copy the reduced tables from the campaign directory

Tables (made by campaign/strengthen/analyze.py from the workstation series "eta" and "eta2"):
  front.csv  strip-front velocities (Lx 2048, Ly 4096, 5e5 steps, four runs) per window
  bulk.csv   late-window interface density and chi = L^2 <m^2> (L 1024, 1e6 steps, eight runs);
             a run whose density falls below half its value at t = 1000 counts as decayed
Outputs: figs/fig_eta_rule.{pdf,png}, figure_data/eta_rule/fit_summary.json.
"""
import csv
import json
import os
import shutil
import sys
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/dn-v3-matplotlib")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

BASE = Path(__file__).resolve().parent
DATA = BASE / "figure_data" / "eta_rule"
SRC = Path.home() / "Desktop" / "dn" / "campaign" / "strengthen" / "eta2"   # pooled tables of the eta and eta2 series
WINDOW = (100000.0, 500000.0)       # front-velocity window shown and used for eta*

plt.rcParams.update({
    "font.family": "serif", "mathtext.fontset": "cm", "font.size": 8,
    "axes.labelsize": 8, "axes.titlesize": 8, "legend.fontsize": 6.3,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "lines.linewidth": 1.0,
    "lines.markersize": 3.5, "axes.linewidth": 0.6,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True, "legend.frameon": False,
    "savefig.bbox": "tight", "savefig.pad_inches": 0.02, "pdf.fonttype": 42,
})


def table(name):
    return list(csv.DictReader(open(DATA / name)))


def line_fit(x, y, s):
    w = 1 / np.asarray(s) ** 2
    A = np.vstack([x, np.ones_like(x)]).T
    cov = np.linalg.inv(A.T @ (A * w[:, None]))
    slope, icpt = cov @ (A.T @ (w * y))
    return slope, icpt, float(np.sum(w * (y - slope * x - icpt) ** 2)), cov


def main():
    if "--copy" in sys.argv:
        DATA.mkdir(parents=True, exist_ok=True)
        shutil.copy(SRC / "front_eta_front.csv", DATA / "front.csv")
        shutil.copy(SRC / "bulk_eta_bulk.csv", DATA / "bulk.csv")
        # series eta3: L = 2048, four runs, 2e6 steps at the two eta nearest the reversal
        shutil.copy(SRC.parent / "eta3" / "bulk_eta_bulk.csv", DATA / "bulk_L2048.csv")
    front = table("front.csv")
    bulk = table("bulk.csv")

    fr = [r for r in front if (float(r["t0"]), float(r["t1"])) == WINDOW]
    pts = [(float(r["param"]), float(r["v"]), float(r["sem"]), int(r["n"]), int(r["n_total"])) for r in fr if r["param"] != "zero"]
    zero = [r for r in fr if r["param"] == "zero"][0]
    eta_star, eta_star_sd = float(zero["v"]), float(zero["sem"])
    zeros = {f"{float(r['t0']):.0f}-{float(r['t1']):.0f}": (float(r["v"]), float(r["sem"])) for r in front if r["param"] == "zero"}

    b = [(float(r["param"]), int(r["n"]), int(r["alive"]), int(r["events"]), float(r["rho"]), float(r["rho_sem"]),
          float(r["chi"]), float(r["chi_sem"])) for r in bulk]
    stat = [x for x in b if x[2] == x[1]]                     # every run alive at T
    eta = np.array([x[0] for x in stat]); chi = np.array([x[6] for x in stat]); chis = np.array([x[7] for x in stat])
    inv, invs = 1 / chi, chis / chi ** 2
    fits = {}
    for name, mask in (("all stationary points", np.ones(len(eta), bool)),
                       ("without the lowest", eta > eta.min()),
                       ("without the highest", eta < eta.max())):
        if mask.sum() >= 3:
            slope, icpt, c2, _ = line_fit(eta[mask], inv[mask], invs[mask])
            fits[name] = dict(eta_s=-icpt / slope, amplitude=1 / slope, chi2=c2, dof=int(mask.sum() - 2))
    best = None                      # free exponent: ln chi = ln A - gamma ln(eta - eta0), scanned in eta0
    for e0 in np.arange(0.01250, eta.min() - 2e-6, 1e-6):
        xx_ = np.log(eta - e0)
        w_ = (chi / chis) ** 2
        A_ = np.vstack([xx_, np.ones_like(xx_)]).T
        cov_ = np.linalg.inv(A_.T @ (A_ * w_[:, None]))
        b_ = cov_ @ (A_.T @ (w_ * np.log(chi)))
        c2_ = float(np.sum(w_ * (np.log(chi) - A_ @ b_) ** 2))
        if best is None or c2_ < best[0]:
            best = (c2_, float(e0), float(-b_[0]))
    main_fit = fits["all stationary points"]
    eta_s = main_fit["eta_s"]
    summary = dict(eta_star=eta_star, eta_star_boot_sd=eta_star_sd, eta_star_by_window=zeros, curie_weiss=fits,
                   eta_s=eta_s, eta_s_range=[min(f["eta_s"] for f in fits.values()), max(f["eta_s"] for f in fits.values())],
                   one_minus_etas_over_etastar=1 - eta_s / eta_star,
                   free_exponent_fit=dict(eta0=best[1], gamma=best[2], chi2=best[0], dof=len(eta) - 3),
                   stationary_points=[dict(eta=float(e), rho=float(x[4]), rho_sem=float(x[5]), chi=float(x[6]), chi_sem=float(x[7]))
                                      for e, x in zip(eta, stat)],
                   decaying_points=[dict(eta=x[0], n=x[1], alive=x[2], events=x[3]) for x in b if x[2] != x[1]])
    (DATA / "fit_summary.json").write_text(json.dumps(summary, indent=1) + "\n")

    fig, (a, c, d) = plt.subplots(1, 3, figsize=(7.0, 2.2), gridspec_kw=dict(wspace=0.38))
    x = np.array([p[0] for p in pts]); v = np.array([p[1] for p in pts]); s = np.array([p[2] for p in pts])
    full = np.array([p[3] == p[4] for p in pts])
    a.axhline(0, color="0.4", lw=0.5)
    a.errorbar(1e3 * x[full], 1e4 * v[full], 1e4 * s[full], fmt="o", color="C0", ms=3.5, capsize=1.2)
    if (~full).any():
        a.errorbar(1e3 * x[~full], 1e4 * v[~full], 1e4 * np.nan_to_num(s[~full]), fmt="o", color="C0", mfc="w", ms=3.5, capsize=1.2)
    a.set(xlabel=r"$\eta$ ($10^{-3}$)", ylabel=r"front velocity $v$ ($10^{-4}$)")

    alive = np.array([x_[2] == x_[1] for x_ in b])
    be = np.array([x_[0] for x_ in b]); br = np.array([x_[4] for x_ in b]); bs = np.array([x_[5] for x_ in b])
    c.errorbar(1e3 * be[alive], br[alive], bs[alive], fmt="s", color="C3", ms=3.5, capsize=1.2)
    part = (~alive) & np.isfinite(br)
    if part.any():
        c.errorbar(1e3 * be[part], br[part], np.nan_to_num(bs[part]), fmt="s", color="C3", mfc="w", ms=3.5, capsize=1.2)
    dead = np.array([x_[2] == 0 and x_[3] == x_[1] for x_ in b])
    if dead.any():
        c.plot(1e3 * be[dead], np.zeros(dead.sum()), "s", color="C3", mfc="w", ms=3.5)
    c.set(xlabel=r"$\eta$ ($10^{-3}$)", ylabel=r"late-window $\rho$", ylim=(-0.012, 0.31), xlim=(12.62, 14.6))

    d.errorbar(1e3 * eta, 1e3 * inv, 1e3 * invs, fmt="o", color="C0", ms=3.5, capsize=1.2)
    xx = np.linspace(eta_s, eta.max() * 1.01, 30)
    d.plot(1e3 * xx, 1e3 * (xx - eta_s) / main_fit["amplitude"], "k-", lw=0.8)
    d.set(xlabel=r"$\eta$ ($10^{-3}$)", ylabel=r"$10^3/\chi_L$", ylim=(0, None))
    ins = d.inset_axes([0.50, 0.12, 0.44, 0.40])
    near = eta <= 0.013001
    ins.errorbar(1e3 * eta[near], 1e3 * inv[near], 1e3 * invs[near], fmt="o", color="C0", ms=2.8, capsize=1.0)
    xn = np.linspace(eta_s, 0.01301, 20)
    ins.plot(1e3 * xn, 1e3 * (xn - eta_s) / main_fit["amplitude"], "k-", lw=0.7)
    ins.axvspan(1e3 * (eta_star - 1e-5), 1e3 * (eta_star + 1e-5), color="0.8", lw=0)
    ins.axvline(1e3 * eta_s, color="0.3", ls="--", lw=0.6)
    if (DATA / "bulk_L2048.csv").exists():      # not part of the fit
        big = table("bulk_L2048.csv")
        be2 = np.array([float(r["param"]) for r in big]); ch2 = np.array([float(r["chi"]) for r in big])
        ce2 = np.array([float(r["chi_sem"]) for r in big])
        ins.errorbar(1e3 * be2 + 0.006, 1e3 / ch2, 1e3 * ce2 / ch2 ** 2, fmt="s", color="C1", mfc="w", ms=2.8, mew=0.7, capsize=1.0)
    ins.set(xlim=(12.78, 13.01), ylim=(0, 1.15))
    ins.tick_params(labelsize=5.5, length=2)
    for ax, tag in ((a, "(a)"), (c, "(b)"), (d, "(c)")):
        ax.axvspan(1e3 * (eta_star - 1e-5), 1e3 * (eta_star + 1e-5), color="0.8", lw=0, zorder=0)
        ax.axvline(1e3 * eta_s, color="0.3", ls="--", lw=0.6, zorder=0)
        ax.text(0.05, 0.94, tag, transform=ax.transAxes, ha="left", va="top")
    for ext in ("pdf", "png"):
        fig.savefig(BASE / "figs" / f"fig_eta_rule.{ext}", **({"dpi": 220} if ext == "png" else {}))
    print(json.dumps({k: summary[k] for k in ("eta_star", "eta_star_boot_sd", "eta_star_by_window", "eta_s", "eta_s_range",
                                             "one_minus_etas_over_etastar", "free_exponent_fit")}, indent=1))
    for name, f in fits.items():
        print(name, {k: round(v_, 6) if isinstance(v_, float) else v_ for k, v_ in f.items()})


if __name__ == "__main__":
    main()
