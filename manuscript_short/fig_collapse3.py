"""Growth law of seeded droplets at the three conditions of the main text, in scaled variables.

    python3 fig_collapse3.py

Same construction as ../manuscript/fig_collapse.py, without rule U: it reads the reduced tables in
../manuscript/figure_data/collapse (droplets.csv, law.json) and writes figs/fig_collapse3.{pdf,png} here.
Nothing is refitted; the three parameters of each condition are those of law.json.

(a) y / D against u = +- s (q* - q) R / D, y = (dA/dt) / 2 pi, upper sign for absorbing droplets and
lower sign for active patches.  The law is the line y / D = u - 1.  Means over bins of u that hold
equal numbers of droplets (40 absorbing, 24 active), with standard errors.
(b) R_50 from the counts against the critical radius D / (s |q* - q|) of the fit.
"""
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / "manuscript"
sys.dont_write_bytecode = True
sys.path.insert(0, str(OLD))

import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

from figcommon import CONDITIONS, read_csv  # noqa: E402

DATA = OLD / "figure_data" / "collapse"
PER_BIN = {"absorbing": 40, "active": 24}
KEEP = ("r1", "p09", "r075")
LABEL = {"r1": r"$p=1/2$, $r=1$", "p09": r"$p=0.9$, $r=1$", "r075": r"$p=1/2$, $r=3/4$"}


def main():
    rows = read_csv(DATA / "droplets.csv")
    law = json.loads((DATA / "law.json").read_text())
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.0, 2.75), gridspec_kw=dict(wspace=0.27, width_ratios=[1.35, 1]))

    uu = np.linspace(-6.2, 6.2, 10)
    a.plot(uu, uu - 1, "k-", lw=0.8, zorder=1)
    a.axhline(0, color="0.6", lw=0.5, zorder=0)
    a.axvline(1, color="0.6", lw=0.5, ls=":", zorder=0)
    for c in KEEP:
        st, L = CONDITIONS[c], law[c]
        for kind, sign in (("absorbing", 1.0), ("active", -1.0)):
            sub = [r for r in rows if r["condition"] == c and r["kind"] == kind]
            g = np.array([float(r["g"]) for r in sub])
            R = np.array([float(r["R_mean"]) for r in sub])
            y = np.array([float(r["dAdt_2pi"]) for r in sub]) / L["D"]
            u = sign * L["s"] * (L["gstar"] - g) * R / L["D"]
            order = np.argsort(u)
            nb = max(3, len(sub) // PER_BIN[kind])
            pts = np.array([(u[i].mean(), y[i].mean(), y[i].std(ddof=1) / math.sqrt(len(i))) for i in np.array_split(order, nb)])
            a.errorbar(pts[:, 0], pts[:, 1], pts[:, 2], fmt=st["marker"], color=st["color"],
                       mfc=st["color"] if kind == "absorbing" else "w", ms=3.0, mew=0.7, capsize=1.0, lw=0.5,
                       zorder=3 if kind == "absorbing" else 4)
            print(f"{c} {kind}: n = {len(sub)}, bins = {nb}")
    a.set(xlim=(-3.3, 4.9), ylim=(-4.5, 3.9), xlabel=r"$u=\pm s\,(q^*-q)\,R/D$", ylabel=r"$(\mathrm{d}A/\mathrm{d}t)/2\pi D$")
    a.xaxis.set_minor_locator(matplotlib.ticker.MultipleLocator(1))
    a.yaxis.set_minor_locator(matplotlib.ticker.MultipleLocator(1))
    handles = [Line2D([], [], marker=CONDITIONS[c]["marker"], ls="", color=CONDITIONS[c]["color"], ms=3.2, label=LABEL[c]) for c in KEEP]
    leg = a.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.0, 0.90), handlelength=1.0, labelspacing=0.25,
                   borderpad=0.2, handletextpad=0.4)
    a.add_artist(leg)
    handles = [Line2D([], [], marker="o", ls="", color="0.3", ms=3.2, label="absorbing droplets"),
               Line2D([], [], marker="o", ls="", color="0.3", mfc="w", mew=0.7, ms=3.2, label="active patches"),
               Line2D([], [], color="k", lw=0.8, label=r"$u-1$")]
    a.legend(handles=handles, loc="lower right", handlelength=1.2, labelspacing=0.25, borderpad=0.2, handletextpad=0.4)
    a.text(0.03, 0.97, "(a)", transform=a.transAxes, ha="left", va="top")

    xx = np.geomspace(200, 2600, 10)
    b.plot(xx, xx, "k-", lw=0.8, zorder=1)
    for c in KEEP:
        st, L = CONDITIONS[c], law[c]
        for key, fill in (("R50", True), ("R50_active", False)):
            for g, v in L[key].items():
                Rc = L["D"] / (L["s"] * abs(L["gstar"] - float(g)))
                b.errorbar([Rc], [v["R50"]], [[v["R50"] - v["lo"]], [v["hi"] - v["R50"]]], fmt=st["marker"], color=st["color"],
                           mfc=st["color"] if fill else "w", ms=3.2, mew=0.7, capsize=1.1, lw=0.6, zorder=3)
                print(f"   {c} {key} {g}: {v['R50']:.0f} / {Rc:.0f} = {v['R50'] / Rc:.2f}")
    b.set(xscale="log", yscale="log", xlim=(220, 2400), ylim=(220, 2400), xlabel=r"$R_c=D/(s\,|q^*-q|)$ of the growth law",
          ylabel=r"$R_{50}$ from the counts")
    for ax in (b.xaxis, b.yaxis):
        ax.set_major_locator(matplotlib.ticker.FixedLocator([300, 500, 1000, 2000]))
        ax.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%d"))
        ax.set_minor_formatter(matplotlib.ticker.NullFormatter())
    b.text(0.05, 0.96, "(b)", transform=b.transAxes, ha="left", va="top")

    (HERE / "figs").mkdir(exist_ok=True)
    fig.savefig(HERE / "figs" / "fig_collapse3.pdf")
    fig.savefig(HERE / "figs" / "fig_collapse3.png", dpi=220)
    print("wrote figs/fig_collapse3")


if __name__ == "__main__":
    main()
