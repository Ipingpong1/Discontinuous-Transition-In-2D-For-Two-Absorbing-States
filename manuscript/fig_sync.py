"""Dependence on the update probability r at p = alpha = 1/2 (r = 1: the parallel rule): the active phase at the
front reversal and the separation of the extrapolated divergence of chi from the reversal.

    python3 fig_sync.py --copy     reduce the tables of figure_data/{large_r025,lazy,active_branch}, then plot
    python3 fig_sync.py            plot from figure_data/sync/points.json

A reduced version of fig_large.py, panel (d), and fig_lazy.py, panel (d); those scripts and their data are
not changed.  points.json holds
  at_reversal   correlation length xi and susceptibility chi of the stationary active phase (Ornstein-Zernike
                fit of the structure factor, L = 8192, four runs, second half of the runs) at the front reversal
                for r = 1, 3/4, 1/2 and 0.02% above it for r = 1/4 (figure_data/large_r025/oz_table.csv)
  separation    1 - q_s / q* from the straight-line fit of 1/chi and from the fit with a free exponent
                (figure_data/lazy/summary.json; r = 1: figure_data/active_branch/fit_summary.json)
  near_reversal r = 1, fits restricted to the points next to q* (scan of campaign/firstorder): zero of the
                straight line through 1/chi at q = 0.04594 ... 0.04600 and q0 of the free-exponent fit at
                q = 0.04592 ... 0.04600 (figure_data/active_branch/fit_summary.json, keys oz_*)
Version of 2026-12-08: panel (a) shows xi and chi, panel (b) the interface density at the reversal; filled symbols
and the shaded range mark the update probabilities at which the seeded-droplet test was made.  The value at r = 3/4
is replaced by the one at the reversal 0.043493 from the runs of campaign/final (constant R075 below).  The
separation of the extrapolated divergence, panel (b) of the earlier version, is no longer drawn here (the
earlier figure is kept as figs/fig_sync_separation.{pdf,png} and the series is in fig_lazy.py).
Outputs: figs/fig_sync.{pdf,png}.
Run fig_active_branch.py before --copy: it writes the keys oz_* of fit_summary.json.
"""
import csv
import hashlib
import json
import os
import sys
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/dn-v3-matplotlib")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np
from matplotlib.lines import Line2D

BASE = Path(__file__).resolve().parent
DATA = BASE / "figure_data" / "sync"
# probability closest to the reversal at which the active phase is stationary, per r (as in fig_large.py)
AT_REVERSAL = {1.0: "0.04594", 0.75: "0.04350", 0.5: "0.04138", 0.25: "0.03972"}
SYNC_GAP_ERR = 0.10e-2    # error of 1 - q_s / q* at r = 1 as drawn in fig_lazy.py, panel (d)
CHI_SCALE = 1000.0        # right-hand scale of panel (a): chi = CHI_SCALE x the left-hand scale
NEAR_COLOR = "C3"         # colour of the scan next to q* in fig_active_branch.py

plt.rcParams.update({
    "font.family": "serif", "mathtext.fontset": "cm", "font.size": 8,
    "axes.labelsize": 8, "axes.titlesize": 8, "legend.fontsize": 6.3,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "lines.linewidth": 1.0,
    "lines.markersize": 3.5, "axes.linewidth": 0.6,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True, "legend.frameon": False,
    "savefig.bbox": "tight", "savefig.pad_inches": 0.02, "pdf.fonttype": 42,
})


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def reduce():
    """Collect the numbers of the figure from the existing reduced tables of the manuscript folder."""
    fd = BASE / "figure_data"
    src = dict(oz=fd / "large_r025" / "oz_table.csv", lazy=fd / "lazy" / "summary.json", act=fd / "active_branch" / "fit_summary.json")
    rows = list(csv.DictReader(open(src["oz"])))
    lazy = json.loads(src["lazy"].read_text())
    act = json.loads(src["act"].read_text())
    sync, long_res = lazy["synchronous_long_runs"], lazy["long_protocol"]

    qstar = {1.0: sync["q_star"], **{float(r): o["q_star"] for r, o in long_res.items()}}
    at = []
    for r, q in AT_REVERSAL.items():
        x = [x for x in rows if abs(float(x["r"]) - r) < 1e-9 and x["q"] == q and int(x["L"]) == 8192][0]
        at.append(dict(r=r, q=q, L=8192, runs=int(x["runs"]), q_star=qstar[r], q_over_q_star_minus_1=float(q) / qstar[r] - 1,
                       rho=float(x["rho"]), rho_sem=float(x["rho_sem"]), xi=float(x["xi"]), xi_sem=float(x["xi_sem"]),
                       chi=float(x["chi"]), chi_sem=float(x["chi_sem"])))

    sep = [dict(r=1.0, q_star=sync["q_star"], line=1 - sync["q_s"] / sync["q_star"], line_err=SYNC_GAP_ERR,
                free=1 - act["free_exponent_fit"]["q0"] / sync["q_star"], free_range=None,
                q_s=sync["q_s"], q0=act["free_exponent_fit"]["q0"],
                note="as in fig_lazy.py (d): rounded q_s and q* of the parallel rule, error 0.10%; the range q_s_lo ... q_s_hi "
                     f"and the error of q* give {100 * np.hypot((sync['q_s_hi'] - sync['q_s_lo']) / 2, sync['q_star_err']) / sync['q_star']:.3f}%; "
                     "free exponent: wide-range fit of fig_active_branch.py, no range given")]
    for r, o in sorted(long_res.items(), key=lambda kv: -float(kv[0])):
        fe = o["free_exponent"]
        sep.append(dict(r=float(r), q_star=o["q_star"], line=o["gap"], line_err=o["gap_err"], free=fe["gap"], free_range=fe["gap_range"],
                        q_s=o["q_s"], q0=fe["q0"]))

    line, free = act["oz_line_fit"], act["oz_free_exponent_fit"]
    near = dict(r=1.0, q_star=act["q_star"],
                line=dict(q_s=line["q_s"], q_s_err=line["q_s_err"], q_fitted=line["q_fitted"], chi2=line["chi2"], dof=line["dof"],
                          separation=1 - line["q_s"] / act["q_star"]),
                free=dict(q0=free["q0"], q0_range=free["q0_range"], exponent=free["exponent"], q_fitted=free["q_fitted"],
                          chi2=free["chi2"], dof=free["dof"], separation=1 - free["q0"] / act["q_star"]))
    near["range"] = sorted([near["free"]["separation"], near["line"]["separation"]])

    DATA.mkdir(parents=True, exist_ok=True)
    (DATA / "points.json").write_text(json.dumps(dict(at_reversal=at, separation=sep, near_reversal=near), indent=1) + "\n")
    what = dict(oz="rows of family xi_r (r = 1, 3/4, 1/2) and r025_L8192 (r = 1/4) at L = 8192 and q = "
                   + ", ".join(AT_REVERSAL.values()) + ": runs, rho, xi, chi with standard errors over runs",
                lazy="synchronous_long_runs (q*, q_s at r = 1); long_protocol for r = 3/4, 1/2, 1/4: q_star, q_s, gap, gap_err, "
                     "free_exponent (q0, gap, gap_range)",
                act="q_star; free_exponent_fit.q0 (wide-range fit, r = 1); oz_line_fit and oz_free_exponent_fit (scan next to q*)")
    (DATA / "provenance.json").write_text(json.dumps(dict(
        description="Numbers of fig_sync.py, reduced from existing reduced tables of the manuscript folder; no simulation or "
                    "fit is rerun.  The upstream sources of those tables are listed in their own folders and scripts "
                    "(fig_large.py, fig_lazy.py, fig_active_branch.py).",
        sources=[dict(path=str(p), sha256=sha256(p), extracted=what[k]) for k, p in src.items()],
        local_data=[dict(path="figure_data/sync/points.json", sha256=sha256(DATA / "points.json"))]), indent=2) + "\n")


# r = 3/4 at the reversal 0.043493 (campaign/final, eight runs per value; section8/RESULTS.md, items 1 and 10 and Section 4):
# xi = 130(12) at q = 0.04349 and 103(5) at 0.04350 on 8192^2, 102.6(2.0) at 0.04350 on 16384^2, 113(6) to 109(3) in the
# unseeded lattices at 0.043495; chi = 7000(560) and 5190(210); rho = 0.2353 and 0.2372.
R075 = dict(q_star=0.043493, xi=115.0, xi_err=10.0, chi=5900.0, chi_err=500.0, rho=0.2360, rho_err=0.0010)
DROPLET_TEST = (1.0, 0.75)      # update probabilities at which the seeded-droplet test was made


def main():
    if "--copy" in sys.argv:
        reduce()
    d = json.loads((DATA / "points.json").read_text())
    at = d["at_reversal"]
    for x in at:
        if abs(x["r"] - 0.75) < 1e-9:
            x.update(xi=R075["xi"], xi_sem=R075["xi_err"], chi=R075["chi"], chi_sem=R075["chi_err"], rho=R075["rho"],
                     rho_sem=R075["rho_err"], q_star=R075["q_star"], q="interpolated to 0.043493")

    fig, (a, b) = plt.subplots(2, 1, figsize=(3.3, 3.5), sharex=True, gridspec_kw=dict(hspace=0.07, height_ratios=[1.25, 1]))
    for ax in (a, b):
        ax.axvspan(0.66, 1.08, color="0.90", lw=0, zorder=0)
    for x in at:
        tested = x["r"] in DROPLET_TEST
        a.errorbar([x["r"]], [x["xi"]], [x["xi_sem"]], fmt="o", color="k", mfc="k" if tested else "w", ms=3.5, mew=0.7, capsize=1.2, lw=0.6,
                   zorder=3)
        a.errorbar([x["r"]], [x["chi"] / CHI_SCALE], [x["chi_sem"] / CHI_SCALE], fmt="s", color="C0", mfc="C0" if tested else "w",
                   ms=3.3, mew=0.7, capsize=1.2, lw=0.6, zorder=3)
        b.errorbar([x["r"]], [x["rho"]], [x["rho_sem"]], fmt="o", color="k", mfc="k" if tested else "w", ms=3.5, mew=0.7, capsize=1.2,
                   lw=0.6, zorder=3)
    a.set(yscale="log", ylim=(0.7, 900), ylabel=r"$\xi$ (lattice spacings)")
    a.tick_params(axis="y", which="both", right=False)
    a2 = a.secondary_yaxis("right", functions=(lambda y: y * CHI_SCALE, lambda y: y / CHI_SCALE))
    a2.set_ylabel(r"$\chi$")
    a2.tick_params(axis="y", which="both", direction="in")
    for axis in (a.yaxis, a2.yaxis):
        axis.set_major_locator(matplotlib.ticker.LogLocator(base=10, numticks=10))
        axis.set_minor_locator(matplotlib.ticker.LogLocator(base=10, subs=np.arange(2, 10), numticks=40))
        axis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    a.legend([Line2D([], [], marker="o", color="k", ms=3.5, lw=0), Line2D([], [], marker="s", color="C0", ms=3.3, lw=0)],
             [r"$\xi$ (left scale)", r"$\chi$ (right scale)"], loc="lower left", handletextpad=0.2, borderaxespad=0.6)
    a.text(0.87, 420, "droplet test", fontsize=6.3, color="0.3", ha="center", va="center")
    b.set(xlabel=r"update probability $r$", ylabel=r"$\rho$ at the reversal", xlim=(0, 1.08), ylim=(0, 0.33))
    b.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    b.set_xticklabels(["0", "1/4", "1/2", "3/4", "1"])
    b.yaxis.set_minor_locator(matplotlib.ticker.MultipleLocator(0.05))
    a.text(0.03, 0.96, "(a)", transform=a.transAxes, ha="left", va="top")
    b.text(0.03, 0.94, "(b)", transform=b.transAxes, ha="left", va="top")
    for ext in ("pdf", "png"):
        fig.savefig(BASE / "figs" / f"fig_sync.{ext}", **({"dpi": 220} if ext == "png" else {}))

    for x in at:
        print(f"r = {x['r']:<4g} q = {x['q']} (q* = {x['q_star']:.6f})  "
              f"xi = {x['xi']:.1f}({x['xi_sem']:.1f})  chi = {x['chi']:.5g}({x['chi_sem']:.3g})  rho = {x['rho']:.4f}({x['rho_sem']:.4f})")


if __name__ == "__main__":
    main()
