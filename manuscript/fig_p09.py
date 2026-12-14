"""Voter weight p = 0.9, alpha = 1/2, parallel update: fronts and active branch.

    python3 fig_p09.py            plot from figure_data/p09/*.csv
    python3 fig_p09.py --copy     first copy the reduced tables and reduce the decaying runs

Tables (made by campaign/strengthen/analyze.py from the workstation series "p09" and "p09b"):
  front.csv        strip-front velocities (Lx 2048, Ly 4096, 1e6 steps, four runs) per window
  bulk.csv         late-window interface density and chi = L^2 <m^2> (L 1024, 1e6 steps, eight runs);
                   a run whose density falls below half its value at t = 5000 counts as decayed
  bulk_L2048.csv   the same for L 2048, four runs, 2e6 steps (if present)
  decay.csv        per run below the reversal: density before the decay, half-density time, |m| there
Outputs: figs/fig_p09.{pdf,png}, figure_data/p09/fit_summary.json.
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
DATA = BASE / "figure_data" / "p09"
SRC = Path.home() / "Desktop" / "dn" / "campaign" / "strengthen"
FULL = (250000.0, 1000000.0)        # front window that defines q*
FIRST = (250000.0, 500000.0)        # window in which all four probabilities keep two fronts
SECOND = (500000.0, 1000000.0)
REL_FLOOR = 0.05                    # minimum relative error of chi used as a fit weight (as in fig_lazy.py)
TREF, HALF = 5000.0, 0.5            # half-density event, as in the reduction of bulk.csv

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
    x, y, s = map(np.asarray, (x, y, s))
    w = 1 / s ** 2
    A = np.vstack([x, np.ones_like(x)]).T
    cov = np.linalg.inv(A.T @ (A * w[:, None]))
    slope, icpt = cov @ (A.T @ (w * y))
    J = np.array([icpt / slope ** 2, -1 / slope])
    return slope, icpt, float(np.sqrt(J @ cov @ J)), float(np.sum(w * (y - slope * x - icpt) ** 2))


def reduce_decay():
    """Runs at the probabilities below the reversal: plateau, half-density time and |m| at that time."""
    rows = []
    for q in ("0.01192", "0.01196", "0.01200"):
        for path in sorted((SRC / "p09" / "out").glob(f"p09_bulk_q{q}_L1024_s*.txt")):
            d = np.loadtxt(path)
            t, n, rho = d[:, 0], d[:, 1], d[:, 2]
            ref = float(np.interp(TREF, t, rho))
            hit = np.flatnonzero((t >= TREF) & (rho < HALF * ref))
            pl = (t >= 2e4) & (t <= 5e4)
            row = dict(q=q, run=path.stem.split("_")[-1], plateau=f"{rho[pl].mean():.5f}", t_last=f"{t[-1]:.0f}")
            if len(hit):
                i = hit[0]
                row.update(event=1, half_time=f"{t[i]:.0f}", abs_m=f"{abs(2 * n[i] - 1):.4f}")
            else:
                row.update(event=0, half_time="", abs_m="")
            rows.append(row)
    with open(DATA / "decay.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def sem(x):
    return float(np.std(x, ddof=1) / np.sqrt(len(x))) if len(x) > 1 else float("nan")


def main():
    if "--copy" in sys.argv:
        DATA.mkdir(parents=True, exist_ok=True)
        shutil.copy(SRC / "p09" / "front_p09_front.csv", DATA / "front.csv")
        shutil.copy(SRC / "p09" / "bulk_p09_bulk.csv", DATA / "bulk.csv")
        if (SRC / "p09b" / "bulk_p09_bulk.csv").exists():
            shutil.copy(SRC / "p09b" / "bulk_p09_bulk.csv", DATA / "bulk_L2048.csv")
        reduce_decay()
    front, bulk = table("front.csv"), table("bulk.csv")

    def window(w):
        return [r for r in front if (float(r["t0"]), float(r["t1"])) == w]

    zeros = {f"{float(r['t0']):.0f}-{float(r['t1']):.0f}": (float(r["v"]), float(r["sem"])) for r in front if r["param"] == "zero"}
    key = f"{FULL[0]:.0f}-{FULL[1]:.0f}"
    q_star = zeros[key][0]
    # the zero of the full window is bracketed by two probabilities; propagate their errors
    br = [(float(r["param"]), float(r["v"]), float(r["sem"])) for r in window(FULL) if r["param"] != "zero" and r["n"] == r["n_total"]]
    (q1, v1, s1), (q2, v2, s2) = br[0], br[-1]
    q_star_prop = (q2 - q1) * float(np.hypot(v2 * s1, v1 * s2)) / (v2 - v1) ** 2

    b = [(float(r["param"]), int(r["n"]), int(r["alive"]), int(r["events"]), float(r["rho"]), float(r["rho_sem"]),
          float(r["chi"]), float(r["chi_sem"]), r["half_times"]) for r in bulk]
    stat = [x for x in b if x[2] == x[1]]                     # every run alive at T
    above = [x for x in stat if x[0] > q_star]                # advancing side of the reversal: used in the fit
    q = np.array([x[0] for x in above]); chi = np.array([x[6] for x in above])
    ce = np.maximum(np.array([x[7] for x in above]), REL_FLOOR * chi)
    inv, invs = 1 / chi, ce / chi ** 2
    fits = {}
    for name, mask in (("all points above the reversal", np.ones(len(q), bool)),
                       ("without the lowest", q > q.min()), ("without the highest", q < q.max()),
                       ("without the two highest", q < np.sort(q)[-2])):
        slope, icpt, err, c2 = line_fit(q[mask], inv[mask], invs[mask])
        fits[name] = dict(q_s=-icpt / slope, err=err, amplitude=1 / slope, chi2=c2, dof=int(mask.sum() - 2))
    main_fit = fits["all points above the reversal"]
    q_s = main_fit["q_s"]
    scan = []                        # free exponent: ln chi = ln A - gamma ln(q - q0), scanned in q0
    for q0 in np.arange(0.01150, q.min() - 2e-6, 1e-6):
        xx_ = np.log(q - q0)
        w_ = (chi / ce) ** 2
        A_ = np.vstack([xx_, np.ones_like(xx_)]).T
        cov_ = np.linalg.inv(A_.T @ (A_ * w_[:, None]))
        b_ = cov_ @ (A_.T @ (w_ * np.log(chi)))
        scan.append((float(np.sum(w_ * (np.log(chi) - A_ @ b_) ** 2)), float(q0), float(-b_[0])))
    scan = np.array(scan)
    best = scan[scan[:, 0].argmin()]
    ok = scan[scan[:, 0] <= best[0] + 1]

    summary = dict(q_star=q_star, q_star_propagated_error=q_star_prop, q_star_bracket=[q1, q2],
                   q_star_by_window=zeros, curie_weiss=fits, q_s=q_s,
                   q_s_range=[min(f["q_s"] for f in fits.values()), max(f["q_s"] for f in fits.values())],
                   one_minus_qs_over_qstar=1 - q_s / q_star, chi_fit_at_q_star=main_fit["amplitude"] / (q_star - q_s),
                   free_exponent_fit=dict(q0=best[1], gamma=best[2], chi2=best[0], dof=len(q) - 3,
                                          q0_range=[float(ok[:, 1].min()), float(ok[:, 1].max())],
                                          gamma_range=[float(ok[:, 2].min()), float(ok[:, 2].max())],
                                          one_minus_q0_over_qstar=1 - best[1] / q_star),
                   stationary_points=[dict(q=x[0], rho=x[4], rho_sem=x[5], chi=x[6], chi_sem=x[7],
                                           chi_fit=main_fit["amplitude"] / (x[0] - q_s)) for x in stat],
                   decaying_points=[dict(q=x[0], n=x[1], alive=x[2], events=x[3], half_times=x[8]) for x in b if x[2] != x[1]])
    if (DATA / "decay.csv").exists():
        dec = table("decay.csv")
        summary["decay"] = {}
        for qq in sorted({r["q"] for r in dec}):
            g = [r for r in dec if r["q"] == qq]
            ev = [r for r in g if r["event"] == "1"]
            ht = [float(r["half_time"]) for r in ev]; am = [float(r["abs_m"]) for r in ev]
            pl = [float(r["plateau"]) for r in g]
            summary["decay"][qq] = dict(n=len(g), events=len(ev), plateau_mean=float(np.mean(pl)), plateau_sem=sem(pl),
                                        half_time_mean=float(np.mean(ht)) if ht else None, half_time_sem=sem(ht) if ht else None,
                                        half_time_range=[min(ht), max(ht)] if ht else None,
                                        abs_m_mean=float(np.mean(am)) if am else None, abs_m_sem=sem(am) if am else None)
    big = table("bulk_L2048.csv") if (DATA / "bulk_L2048.csv").exists() else []
    if big:
        summary["L2048"] = [dict(q=float(r["param"]), n=int(r["n"]), alive=int(r["alive"]), events=int(r["events"]),
                                 rho=float(r["rho"]), rho_sem=float(r["rho_sem"]), chi=float(r["chi"]), chi_sem=float(r["chi_sem"]),
                                 drift=float(r["drift"]), drift_sem=float(r["drift_sem"]), half_times=r["half_times"]) for r in big]
        # the straight-line fit repeated with the active L = 2048 points added, and for those points alone
        act = [r for r in big if r["alive"] == r["n"]]
        q2 = np.array([float(r["param"]) for r in act]); c2_ = np.array([float(r["chi"]) for r in act])
        e2 = np.maximum(np.array([float(r["chi_sem"]) for r in act]), REL_FLOOR * c2_)
        summary["L2048_fits"] = {}
        for name, (qq_, cc_, ee_) in (("L1024 above the reversal plus L2048", (np.r_[q, q2], np.r_[chi, c2_], np.r_[ce, e2])),
                                      ("L2048 alone", (q2, c2_, e2))):
            if len(qq_) >= 3:
                slope, icpt, err, chi2 = line_fit(qq_, 1 / cc_, ee_ / cc_ ** 2)
                summary["L2048_fits"][name] = dict(q_s=-icpt / slope, err=err, amplitude=1 / slope, chi2=chi2, dof=int(len(qq_) - 2),
                                                   one_minus_qs_over_qstar=1 + icpt / slope / q_star)
    (DATA / "fit_summary.json").write_text(json.dumps(summary, indent=1) + "\n")

    fig, (a, c, d) = plt.subplots(1, 3, figsize=(7.0, 2.2), gridspec_kw=dict(wspace=0.38))
    a.axhline(0, color="0.4", lw=0.5)
    for w, style, lab in ((FIRST, dict(fmt="o", color="C0"), "$2.5$\u2013$5\\times10^5$"),
                          (SECOND, dict(fmt="s", color="C3", mfc="w"), "$5$\u2013$10\\times10^5$")):
        pts = [(float(r["param"]), float(r["v"]), float(r["sem"])) for r in window(w) if r["param"] != "zero" and r["n"] == r["n_total"]]
        x, v, s = map(np.array, zip(*pts))
        off = 0.0 if w == FIRST else 0.004
        a.errorbar(1e3 * x + off, 1e4 * v, 1e4 * s, ms=3.5, capsize=1.2, label=lab, **style)
    a.legend(loc="lower right", handletextpad=0.2, borderaxespad=0.3, title="steps", title_fontsize=6.3)
    a.set(xlabel=r"$q$ ($10^{-3}$)", ylabel=r"front velocity $v$ ($10^{-4}$)", xlim=(11.93, 12.11))

    alive = np.array([x_[2] == x_[1] for x_ in b])
    bq = np.array([x_[0] for x_ in b]); brho = np.array([x_[4] for x_ in b]); bs = np.array([x_[5] for x_ in b])
    c.errorbar(1e3 * bq[alive], brho[alive], bs[alive], fmt="s", color="C3", ms=3.5, capsize=1.2)
    part = (~alive) & np.isfinite(brho)
    if part.any():
        c.errorbar(1e3 * bq[part], brho[part], np.nan_to_num(bs[part]), fmt="s", color="C3", mfc="w", ms=3.5, capsize=1.2)
    dead = np.array([x_[2] == 0 and x_[3] == x_[1] for x_ in b])
    if dead.any():
        c.plot(1e3 * bq[dead], np.zeros(dead.sum()), "s", color="C3", mfc="w", ms=3.5)
    c.set(xlabel=r"$q$ ($10^{-3}$)", ylabel=r"late-window $\rho$", ylim=(-0.012, 0.34), xlim=(11.84, 13.4))

    sq = np.array([x_[0] for x_ in stat]); schi = np.array([x_[6] for x_ in stat]); sce = np.array([x_[7] for x_ in stat])
    fitted = sq > q_star
    d.errorbar(1e3 * sq[fitted], 1e3 / schi[fitted], 1e3 * sce[fitted] / schi[fitted] ** 2, fmt="o", color="C0", ms=3.5, capsize=1.2)
    d.errorbar(1e3 * sq[~fitted], 1e3 / schi[~fitted], 1e3 * sce[~fitted] / schi[~fitted] ** 2, fmt="o", color="C0", mfc="w", ms=3.5, capsize=1.2)
    xx = np.linspace(q_s, sq.max() * 1.004, 30)
    d.plot(1e3 * xx, 1e3 * (xx - q_s) / main_fit["amplitude"], "k-", lw=0.8)
    d.set(xlabel=r"$q$ ($10^{-3}$)", ylabel=r"$10^3/\chi_L$", ylim=(0, None), xlim=(11.84, 13.4))
    ins = d.inset_axes([0.50, 0.12, 0.44, 0.40])
    near = sq <= 0.012225
    ins.errorbar(1e3 * sq[near & fitted], 1e3 / schi[near & fitted], 1e3 * (sce / schi ** 2)[near & fitted], fmt="o", color="C0", ms=2.8, capsize=1.0)
    ins.errorbar(1e3 * sq[near & ~fitted], 1e3 / schi[near & ~fitted], 1e3 * (sce / schi ** 2)[near & ~fitted], fmt="o", color="C0", mfc="w", ms=2.8, capsize=1.0)
    xn = np.linspace(q_s, 0.01224, 20)
    ins.plot(1e3 * xn, 1e3 * (xn - q_s) / main_fit["amplitude"], "k-", lw=0.7)
    ins.axvspan(1e3 * (q_star - 2e-5), 1e3 * (q_star + 2e-5), color="0.8", lw=0)
    ins.axvline(1e3 * q_s, color="0.3", ls="--", lw=0.6)
    live = [r for r in big if r["alive"] == r["n"]]
    if live:                                    # larger lattice, not part of the fit
        q2_ = np.array([float(r["param"]) for r in live]); ch2 = np.array([float(r["chi"]) for r in live])
        ce2 = np.array([float(r["chi_sem"]) for r in live])
        ins.errorbar(1e3 * q2_ + 0.008, 1e3 / ch2, 1e3 * ce2 / ch2 ** 2, fmt="s", color="C1", mfc="w", ms=2.8, mew=0.7, capsize=1.0)
    ins.set(xlim=(11.87, 12.24), ylim=(0, 0.72))
    ins.tick_params(labelsize=5.5, length=2)
    for ax, tag in ((a, "(a)"), (c, "(b)"), (d, "(c)")):
        ax.axvspan(1e3 * (q_star - 2e-5), 1e3 * (q_star + 2e-5), color="0.8", lw=0, zorder=0)
        ax.axvline(1e3 * q_s, color="0.3", ls="--", lw=0.6, zorder=0)
        ax.text(0.05, 0.94, tag, transform=ax.transAxes, ha="left", va="top")
    for ext in ("pdf", "png"):
        fig.savefig(BASE / "figs" / f"fig_p09.{ext}", **({"dpi": 220} if ext == "png" else {}))
    print(json.dumps({k: summary[k] for k in ("q_star", "q_star_propagated_error", "q_star_by_window", "q_s", "q_s_range",
                                             "one_minus_qs_over_qstar", "chi_fit_at_q_star", "free_exponent_fit")}, indent=1))
    for name, f in fits.items():
        print(name, {k: round(v_, 6) if isinstance(v_, float) else v_ for k, v_ in f.items()})
    for k in ("decay", "L2048", "L2048_fits"):
        if k in summary:
            print(k, json.dumps(summary[k], indent=1))


if __name__ == "__main__":
    main()
