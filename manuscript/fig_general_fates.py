"""Seeded droplets at the three further conditions: fraction that grows against the seeded radius.

    python3 fig_general_fates.py            plot from figure_data/general_fates
    python3 fig_general_fates.py --rebuild  first rebuild that folder from campaign/final/analysis/section8, then plot

Columns: rule V at p = 0.9; rule U; rule V at p = 1/2 with update probability r = 3/4.
Top row: discs of an absorbing state cut into the stationary active phase, at three values of the
control parameter g below the reversal g* and at two values at or above it (gray squares).  Bottom row: patches of the
active phase in an absorbing background at two values above the reversal.  A droplet has grown if its
radius at the end of the run exceeds that at t_min (3e5 steps; 4e5 at r = 3/4).  Bars: 68% binomial
(Wilson) intervals.  Curves: logistic fits in ln R_0, whose midpoint is R_50.  Vertical ticks at the
top: the critical radius D / (s |g* - g|) of the growth law fitted to the absorbing droplets.  Open
symbols: the value of g at which the unseeded lattices lose 2.6% of their density during the run.

Data folder: counts.csv, law.json, provenance.json.  Outputs: figs/fig_general_fates.{pdf,png}.
"""
import json
import math
import sys

import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np

from figcommon import BASE, CONDITIONS, S8, provenance, read_csv, save, write_csv

DATA = BASE / "figure_data" / "general_fates"
CONDS = ("p09", "eta", "r075")
FAILED = {("eta", "0.012835")}          # fails the control with unseeded lattices
XLIM = {"p09": (150, 4600), "eta": (130, 6600), "r075": (170, 3800)}


def rebuild():
    DATA.mkdir(parents=True, exist_ok=True)
    src = S8 / "s8_1_growth_law.json"
    res = json.loads(src.read_text())
    rows, law = [], {}
    for c in CONDS:
        r = res[c]
        gs = r["absorbing"]["gstar"]
        for kind, key in (("absorbing", "counts"), ("active", "counts_active")):
            for k, (n, grew, gone) in r[key].items():
                g, R0 = k.split("_")
                rows.append(dict(condition=c, kind=kind, g=g, R0=R0, n=n, grew=grew, gone=gone))
        law[c] = dict(s=r["absorbing"]["s"], gstar=gs, D=r["absorbing"]["D"], n=r["absorbing"]["n"], lattices=r["absorbing"]["lattices"],
                      R50={g: v for g, v in r["R50"].items() if v}, R50_active={g: v for g, v in r["R50_active"].items() if v})
    rows.sort(key=lambda x: (x["condition"], x["kind"], x["g"], float(x["R0"])))
    write_csv(DATA / "counts.csv", rows)
    (DATA / "law.json").write_text(json.dumps(law, indent=1) + "\n")
    provenance(DATA, "Reduced inputs of fig_general_fates.py (python3 fig_general_fates.py --rebuild); no new simulations.",
               [(src, "p09, eta, r075: counts and counts_active (droplets, grown, vanished per g and seeded radius), R50, R50_active, "
                      "pooled fit of the absorbing droplets")], ("counts.csv", "law.json"))
    print("rebuilt", DATA)


def wilson(k, n, z=1.0):
    p = k / n
    den = 1 + z * z / n
    mid = (p + z * z / (2 * n)) / den
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return mid - half, mid + half


def main():
    if "--rebuild" in sys.argv:
        rebuild()
    rows = read_csv(DATA / "counts.csv")
    law = json.loads((DATA / "law.json").read_text())
    fig, axes = plt.subplots(2, 3, figsize=(7.0, 3.55), sharey=True, gridspec_kw=dict(wspace=0.07, hspace=0.42))
    cm = plt.get_cmap("viridis")
    for j, c in enumerate(CONDS):
        L = law[c]
        gsym = CONDITIONS[c]["g"]
        for i, kind in enumerate(("absorbing", "active")):
            ax = axes[i, j]
            sub = [r for r in rows if r["condition"] == c and r["kind"] == kind]
            gl = sorted({r["g"] for r in sub}, key=float)
            inside = [g for g in gl if (float(g) < L["gstar"] - 1.5e-6) == (kind == "absorbing")]      # the side with a critical radius
            for g in gl:
                pts = sorted((float(r["R0"]), int(r["n"]), int(r["grew"])) for r in sub if r["g"] == g)
                R = np.array([p[0] for p in pts]); n = np.array([p[1] for p in pts]); k = np.array([p[2] for p in pts])
                lo, hi = np.array([wilson(a, b) for a, b in zip(k, n)]).T
                if g in inside:
                    col = cm(0.85 * inside.index(g) / max(1, len(inside) - 1))
                    open_ = (c, g) in FAILED
                    ax.errorbar(R, k / n, [k / n - lo, hi - k / n], fmt="o", color=col, mfc="w" if open_ else col, ms=3.0, mew=0.7,
                                capsize=1.1, lw=0.6, zorder=4, label=fr"${g}$")
                    h = L["R50" if kind == "absorbing" else "R50_active"].get(g)
                    if h:
                        rr = np.geomspace(XLIM[c][0], XLIM[c][1], 200)
                        ax.plot(rr, 1 / (1 + np.exp(-h["width"] * (np.log(rr) - math.log(h["R50"])))), color=col, lw=0.8,
                                ls="--" if open_ else "-", zorder=3)
                    Rc = L["D"] / (L["s"] * abs(L["gstar"] - float(g)))
                    ax.plot([Rc, Rc], [1.045, 1.10], color=col, lw=1.3, zorder=5, solid_capstyle="butt", clip_on=False)
                else:
                    ax.plot(R, k / n, "s", color="0.45", mfc="w", ms=2.8, mew=0.6, zorder=2)
            ax.axhline(0.5, color="0.6", lw=0.5, zorder=1)
            ax.set(xscale="log", xlim=XLIM[c], ylim=(-0.05, 1.10))
            ax.xaxis.set_major_locator(matplotlib.ticker.FixedLocator([200, 500, 1000, 2000, 5000]))
            ax.xaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%d"))
            ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
            ax.legend(loc="upper left", bbox_to_anchor=(0.0, 0.94),
                      title=fr"${gsym}$", title_fontsize=6.3, handlelength=0.9, labelspacing=0.15, borderpad=0.2, handletextpad=0.3,
                      fontsize=5.6)
            ax.text(0.97, 0.06, f"({'abcdef'[3 * i + j]})", transform=ax.transAxes, ha="right", va="bottom")
            if i == 0:
                ax.set_title(CONDITIONS[c]["label"], fontsize=8, pad=9)
            ax.set_xlabel(r"seeded radius $R_0$", labelpad=1.5)
        print(f"{c}: g* = {L['gstar']:.7f}; R50 " + ", ".join(f"{g}: {v['R50']:.0f}" for g, v in L["R50"].items())
              + "; active " + ", ".join(f"{g}: {v['R50']:.0f}" for g, v in L["R50_active"].items()))
    axes[0, 0].set_ylabel("fraction that grew\n(absorbing droplets)")
    axes[1, 0].set_ylabel("fraction that grew\n(active patches)")
    save(fig, "fig_general_fates")


if __name__ == "__main__":
    main()
