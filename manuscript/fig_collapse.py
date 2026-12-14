"""Growth law of seeded droplets at the four conditions, in scaled variables.

    python3 fig_collapse.py            plot from figure_data/collapse
    python3 fig_collapse.py --rebuild  first rebuild that folder from campaign/final, then plot

For each condition the absorbing droplets give one fit y = s (g* - g) R - D, y = (dA/dt) / 2 pi.
(a) y / D against u = +- s (g* - g) R / D, with the upper sign for absorbing droplets and the lower for
active patches, so that u = R / R_c where the flat front favours the droplet and u < 0 where it does
not.  The law is the line y / D = u - 1 for every condition.  Filled symbols: absorbing droplets
(the data the three parameters were fitted to); open symbols: active patches, scaled with the
parameters of the absorbing droplets of the same condition (no further parameter).  Means over bins
of u that hold equal numbers of droplets, with standard errors.
(b) Radius R_50 at which half of the seeded droplets grow (counts, no rate) against the critical radius
D / (s |g* - g|) of the fit.

Data folder: droplets.csv, law.json, provenance.json; the plot writes summary.json.
Outputs: figs/fig_collapse.{pdf,png}.
"""
import json
import math
import sys

import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np
from matplotlib.lines import Line2D

from figcommon import BASE, CONDITIONS, S8, provenance, read_csv, save, write_csv

DATA = BASE / "figure_data" / "collapse"
PER_BIN = {"absorbing": 40, "active": 24}
FAILED = {("eta", "0.012835")}


def rebuild():
    DATA.mkdir(parents=True, exist_ok=True)
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(S8))
    import s8_common as C
    src = S8 / "s8_1_growth_law.json"
    res = json.loads(src.read_text())
    rows, law, sources = [], {}, [(src, "pooled fit of the absorbing droplets, R50 and R50_active of each condition")]
    for c in CONDITIONS:
        files = C.COND[c]["files"]
        for kind in ("absorbing", "active"):
            for x in C.load(files, kind):
                rows.append(dict(condition=c, kind=kind, g=x["gs"], run=x["name"], R_mean=f"{x['R']:.3f}", dAdt_2pi=f"{x['y']:.6f}"))
        for f in files:
            sources.append((f, "droplets and patches with a fitted rate and mean radius of at least 200: mean radius, slope of the area"))
        r = res[c]
        law[c] = dict(s=r["absorbing"]["s"], gstar=r["absorbing"]["gstar"], D=r["absorbing"]["D"], intervals=r["absorbing"]["intervals"],
                      n=r["absorbing"]["n"], lattices=r["absorbing"]["lattices"],
                      active=dict(s=r["active"]["s"], gstar=r["active"]["gstar"], D=r["active"]["D"], n=r["active"]["n"],
                                  intervals=r["active"]["intervals"]),
                      R50={g: v for g, v in r["R50"].items() if v and float(g) < r["absorbing"]["gstar"] - 1.5e-6},
                      R50_active={g: v for g, v in r["R50_active"].items() if v})
    write_csv(DATA / "droplets.csv", rows)
    (DATA / "law.json").write_text(json.dumps(law, indent=1) + "\n")
    provenance(DATA, "Reduced inputs of fig_collapse.py (python3 fig_collapse.py --rebuild); no new simulations.", sources,
               ("droplets.csv", "law.json"))
    print("rebuilt", DATA)


def main():
    if "--rebuild" in sys.argv:
        rebuild()
    rows = read_csv(DATA / "droplets.csv")
    law = json.loads((DATA / "law.json").read_text())
    summary = {}
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.0, 2.75), gridspec_kw=dict(wspace=0.27, width_ratios=[1.35, 1]))

    uu = np.linspace(-6.2, 6.2, 10)
    a.plot(uu, uu - 1, "k-", lw=0.8, zorder=1)
    a.axhline(0, color="0.6", lw=0.5, zorder=0)
    a.axvline(1, color="0.6", lw=0.5, ls=":", zorder=0)
    for c, st in CONDITIONS.items():
        L = law[c]
        summary[c] = {}
        for kind, sign in (("absorbing", 1.0), ("active", -1.0)):
            sub = [r for r in rows if r["condition"] == c and r["kind"] == kind]
            g = np.array([float(r["g"]) for r in sub]); R = np.array([float(r["R_mean"]) for r in sub])
            y = np.array([float(r["dAdt_2pi"]) for r in sub]) / L["D"]
            u = sign * L["s"] * (L["gstar"] - g) * R / L["D"]
            order = np.argsort(u)
            nb = max(3, len(sub) // PER_BIN[kind])
            pts = []
            for idx in np.array_split(order, nb):
                pts.append((u[idx].mean(), y[idx].mean(), y[idx].std(ddof=1) / math.sqrt(len(idx)), len(idx)))
            pts = np.array(pts)
            a.errorbar(pts[:, 0], pts[:, 1], pts[:, 2], fmt=st["marker"], color=st["color"], mfc=st["color"] if kind == "absorbing" else "w",
                       ms=3.0, mew=0.7, capsize=1.0, lw=0.5, zorder=3 if kind == "absorbing" else 4)
            resid = y - (u - 1)
            summary[c][kind] = dict(n=len(sub), mean_residual_over_D=float(resid.mean()),
                                    sem=float(resid.std(ddof=1) / math.sqrt(len(sub))),
                                    bins=[dict(u=float(p[0]), y_over_D=float(p[1]), sem=float(p[2]), n=int(p[3])) for p in pts])
    a.set(xlim=(-3.3, 4.9), ylim=(-4.5, 3.9), xlabel=r"$u=\pm s\,(g^*-g)\,R/D$", ylabel=r"$(\mathrm{d}A/\mathrm{d}t)/2\pi D$")
    a.xaxis.set_minor_locator(matplotlib.ticker.MultipleLocator(1))
    a.yaxis.set_minor_locator(matplotlib.ticker.MultipleLocator(1))
    handles = [Line2D([], [], marker=st["marker"], ls="", color=st["color"], ms=3.2, label=st["label"]) for st in CONDITIONS.values()]
    leg = a.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.0, 0.90), handlelength=1.0, labelspacing=0.25, borderpad=0.2,
                   handletextpad=0.4)
    a.add_artist(leg)
    handles = [Line2D([], [], marker="o", ls="", color="0.3", ms=3.2, label="absorbing droplets"),
               Line2D([], [], marker="o", ls="", color="0.3", mfc="w", mew=0.7, ms=3.2, label="active patches"),
               Line2D([], [], color="k", lw=0.8, label=r"$u-1$")]
    a.legend(handles=handles, loc="lower right", handlelength=1.2, labelspacing=0.25, borderpad=0.2, handletextpad=0.4)
    a.text(0.03, 0.97, "(a)", transform=a.transAxes, ha="left", va="top")

    xx = np.geomspace(200, 2600, 10)
    b.plot(xx, xx, "k-", lw=0.8, zorder=1)
    for c, st in CONDITIONS.items():
        L = law[c]
        for key, fill in (("R50", True), ("R50_active", False)):
            for g, v in L[key].items():
                Rc = L["D"] / (L["s"] * abs(L["gstar"] - float(g)))
                failed = (c, g) in FAILED
                b.errorbar([Rc], [v["R50"]], [[v["R50"] - v["lo"]], [v["hi"] - v["R50"]]], fmt=st["marker"], color=st["color"],
                           mfc=st["color"] if fill else "w", ms=3.2, mew=0.7, capsize=1.1, lw=0.6, zorder=3, alpha=0.45 if failed else 1.0)
                summary[c].setdefault(key, {})[g] = dict(R50=v["R50"], lo=v["lo"], hi=v["hi"], law=Rc, ratio=v["R50"] / Rc)
    b.set(xscale="log", yscale="log", xlim=(220, 2400), ylim=(220, 2400), xlabel=r"$R_c=D/(s\,|g^*-g|)$ of the growth law",
          ylabel=r"$R_{50}$ from the counts")
    for ax in (b.xaxis, b.yaxis):
        ax.set_major_locator(matplotlib.ticker.FixedLocator([300, 500, 1000, 2000]))
        ax.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%d"))
        ax.set_minor_formatter(matplotlib.ticker.NullFormatter())
    b.text(0.05, 0.96, "(b)", transform=b.transAxes, ha="left", va="top")

    save(fig, "fig_collapse")
    (DATA / "summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    for c in CONDITIONS:
        L = law[c]
        print(f"{c}: s = {L['s']:.2f}, g* = {L['gstar']:.7f}, D = {L['D']:.3f}; mean residual (y / D - u + 1): absorbing "
              f"{summary[c]['absorbing']['mean_residual_over_D']:+.3f}({summary[c]['absorbing']['sem']:.3f}), active "
              f"{summary[c]['active']['mean_residual_over_D']:+.3f}({summary[c]['active']['sem']:.3f})")
        for key in ("R50", "R50_active"):
            print(f"   {key}: " + ", ".join(f"{g}: {v['R50']:.0f} / {v['law']:.0f} = {v['ratio']:.2f}" for g, v in summary[c].get(key, {}).items()))


if __name__ == "__main__":
    main()
