"""Growth law of seeded droplets at p = alpha = 1/2, r = 1, flat fronts, and the critical radius.

    python3 fig_drop_law.py            plot from figure_data/drop_law
    python3 fig_drop_law.py --rebuild  first rebuild that folder from the campaign directories, then plot

(a) (dA/dt) / 2 pi of the 388 absorbing droplets (one per lattice) against their mean radius, per q, in
bins of the radius (droplets of one q sorted by mean radius; a new bin starts when the radius exceeds
1.18 times the first radius of the bin and the bin holds at least four droplets; a last bin of fewer
than four joins the one before), with the pooled fit s (q* - q) R - D.
(b) Speed of flat fronts: bands of an absorbing state cut into the stationary active phase (the 24
bands of the earlier series) and axial bands of the active phase prepared from random initial
conditions (L = 8192, fitted over 1e6-2e6 steps), with the line s (q* - q) of the droplet fit.  The
fronts do not enter that fit.
(c) Critical radius against 1 / |q* - q|: D / a of the fits per q, the radius R_50 at which half of the
droplets grow, and R_50 of the active patches, with the line (D / s) / |q* - q|.

Data folder: droplets.csv, bands.csv, strip_fronts.csv, law.json, provenance.json; the plot writes
summary.json.  Outputs: figs/fig_drop_law.{pdf,png}.
"""
import json
import math
import sys
from collections import defaultdict

import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np
from matplotlib.lines import Line2D

from figcommon import BASE, CAMPAIGN, FINAL, S8, provenance, read_csv, save, write_csv

DATA = BASE / "figure_data" / "drop_law"
H2 = [FINAL / "analysis" / "h2_drop_summary.json", FINAL / "analysis" / "h2_drop16_summary.json"]
OLD = [CAMPAIGN / "firstorder" / "drop" / n for n in ("drop_summary.json", "dropbig_summary.json")]
RMIN = 200.0


def rebuild():
    DATA.mkdir(parents=True, exist_ok=True)
    sources, drops, bands = [], [], []
    for path in H2:
        d = json.loads(path.read_text())
        for x in d["droplets"]:
            if x.get("kind", "absorbing") == "absorbing" and "dAdt" in x and x["R_mean"] >= RMIN:
                drops.append(dict(run=x["name"], q=x["q"], R0=f"{x['R0']:.0f}", state=x["state"], R_mean=f"{x['R_mean']:.3f}",
                                  dAdt_2pi=f"{x['dAdt'] / (2 * math.pi):.6f}"))
        sources.append((path, "absorbing droplets with a fitted rate and mean radius of at least 200: mean radius and slope of the area"))
    for path in OLD:
        d = json.loads(path.read_text())
        for q, v in d["flat"].items():
            for i, x in enumerate(v["values"]):
                bands.append(dict(q=q, band=i, speed=f"{x:.6e}"))
        sources.append((path, "`flat`: speed of each cut band (half the slope of its width)"))
    write_csv(DATA / "droplets.csv", drops)
    write_csv(DATA / "bands.csv", bands)
    s8 = S8 / "s8_1_growth_law.json"
    r1 = json.loads(s8.read_text())["r1"]
    fit = r1["absorbing"]
    gs = fit["gstar"]
    law = dict(s=fit["s"], qstar=gs, D=fit["D"], intervals=fit["intervals"], n=fit["n"], lattices=fit["lattices"],
               perq={q: v for q, v in r1["perq"].items()},
               R50={q: v for q, v in r1["R50"].items() if v and float(q) < gs - 1.5e-6},
               R50_active={q: v for q, v in r1["R50_active"].items() if v},
               active=dict(s=r1["active"]["s"], qstar=r1["active"]["gstar"], D=r1["active"]["D"]))
    (DATA / "law.json").write_text(json.dumps(law, indent=1) + "\n")
    sources.append((s8, "r1: pooled fit of the absorbing droplets, fits per q, R50 of the droplets and of the active patches"))
    # strip fronts near q*: L = 8192, axial bands from random initial conditions (kept from the earlier version of this figure)
    path = CAMPAIGN / "v2" / "results" / "gpu" / "front_points.csv"
    rows = [r for r in read_csv(path)
            if float(r["p"]) == 0.5 and r["L"] == "8192" and float(r["T"]) == 2e6 and r["ab"] == "1-0"
            and float(r["threshold"]) == 0.3 and r["estimator"] == "envelope" and float(r["t0"]) == 1e6 and float(r["t1"]) == 2e6]
    rows.sort(key=lambda r: float(r["q"]))
    write_csv(DATA / "strip_fronts.csv", [dict(q=r["q"], n=r["n"], v=r["v"], sem=r["sem"]) for r in rows])
    sources.append((path, "rows p = 0.5, L = 8192, T = 2e6, ab = 1-0, threshold = 0.3, estimator = envelope, t0 = 1e6, t1 = 2e6"))
    for n in ("critical_radius_far.csv", "planar_fronts_far.csv", "fates.csv", "fit_drop.json"):      # files of the earlier version
        (DATA / n).unlink(missing_ok=True)
    provenance(DATA, "Reduced inputs of fig_drop_law.py (python3 fig_drop_law.py --rebuild); no new simulations.", sources,
               ("droplets.csv", "bands.csv", "strip_fronts.csv", "law.json"))
    print("rebuilt", DATA)


def bins(pts, nmin=4):
    pts = pts[np.argsort(pts[:, 0])]
    edges = [0]
    for k in range(1, len(pts)):
        if pts[k, 0] > 1.18 * pts[edges[-1], 0] and k - edges[-1] >= nmin:
            edges.append(k)
    edges.append(len(pts))
    if len(edges) > 2 and edges[-1] - edges[-2] < nmin:
        del edges[-2]
    out = []
    for u, v in zip(edges[:-1], edges[1:]):
        g = pts[u:v]
        out.append((g[:, 0].mean(), g[:, 1].mean(), g[:, 1].std(ddof=1) / math.sqrt(len(g)) if len(g) > 1 else 0.0, len(g)))
    return out


def main():
    if "--rebuild" in sys.argv:
        rebuild()
    law = json.loads((DATA / "law.json").read_text())
    s, qs, D = law["s"], law["qstar"], law["D"]
    drops = read_csv(DATA / "droplets.csv")
    summary = dict(fit=dict(s=s, qstar=qs, D=D, intervals=law["intervals"], n=law["n"]), droplets_plotted=len(drops))

    fig, (a, b, c) = plt.subplots(1, 3, figsize=(7.0, 2.3), gridspec_kw=dict(wspace=0.42, width_ratios=[1.10, 0.86, 1.10]))

    # (a) growth rate against radius
    qsu = sorted(set(r["q"] for r in drops))
    cm = plt.get_cmap("viridis")
    summary["growth_bins"] = {}
    handles = []
    for i, q in enumerate(qsu):
        col = cm(0.90 * i / (len(qsu) - 1))
        pts = np.array([(float(r["R_mean"]), float(r["dAdt_2pi"])) for r in drops if r["q"] == q])
        bb = bins(pts)
        summary["growth_bins"][q] = [dict(R=x, rate=y, sem=e, n=n) for x, y, e, n in bb]
        a.errorbar([x[0] for x in bb], [x[1] for x in bb], [x[2] for x in bb], fmt="o", color=col, ms=2.6, capsize=1.1, lw=0.6,
                   mew=0.5, zorder=3)
        rr = np.geomspace(180, pts[:, 0].max() * 1.08, 60)
        a.plot(rr, s * (qs - float(q)) * rr - D, color=col, lw=0.8, zorder=2)
        handles.append(Line2D([], [], color=col, marker="o", ms=2.6, lw=0.8, label=q))
    a.axhline(0, color="0.4", lw=0.5, zorder=1)
    a.set(xscale="log", xlim=(170, 5200), ylim=(-0.68, 0.47), xlabel=r"droplet radius $R$",
          ylabel=r"$(\mathrm{d}A/\mathrm{d}t)/2\pi$")
    a.set_xticks([200, 500, 1000, 2000, 5000])
    a.set_xticklabels(["200", "500", "1000", "2000", "5000"])
    a.xaxis.set_minor_locator(matplotlib.ticker.FixedLocator([300, 400, 600, 700, 800, 900, 3000, 4000]))
    a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    a.legend(handles=handles, loc="lower left", title=r"$q$", title_fontsize=6.3, handlelength=1.3, labelspacing=0.15, borderpad=0.2,
             handletextpad=0.4, fontsize=5.8)
    a.text(0.05, 0.96, "(a)", transform=a.transAxes, ha="left", va="top")

    # (b) flat fronts
    bands = defaultdict(list)
    for r in read_csv(DATA / "bands.csv"):
        bands[r["q"]].append(float(r["speed"]))
    qq = np.linspace(0.04586, 0.04602, 50)
    b.plot(qq, 1e4 * s * (qs - qq), "k-", lw=0.8, zorder=2, label="droplet fit")
    summary["bands"] = []
    for q in sorted(bands):
        v = np.array(bands[q])
        summary["bands"].append(dict(q=q, n=len(v), speed=float(v.mean()), sem=float(v.std(ddof=1) / math.sqrt(len(v)))))
    b.errorbar([float(x["q"]) for x in summary["bands"]], [1e4 * x["speed"] for x in summary["bands"]],
               [1e4 * x["sem"] for x in summary["bands"]], fmt="o", color="k", ms=3.0, capsize=1.2, lw=0.6, zorder=4, label="cut bands")
    strips = read_csv(DATA / "strip_fronts.csv")
    sq = np.array([float(r["q"]) for r in strips]); sv = -np.array([float(r["v"]) for r in strips])
    se = np.array([float(r["sem"]) for r in strips])
    b.errorbar(sq, 1e4 * sv, 1e4 * se, fmt="s", color="C1", mfc="w", ms=3.0, mew=0.6, capsize=1.2, lw=0.6, zorder=3, label="strips")
    summary["strips"] = [dict(q=float(x), speed=float(y), sem=float(z)) for x, y, z in zip(sq, sv, se)]
    b.axhline(0, color="0.4", lw=0.5, zorder=1)
    b.axvline(qs, color="0.45", ls="--", lw=0.7, zorder=1)
    b.text(qs + 2.5e-6, 5.6, r"$q^*$", fontsize=8, ha="left", va="center")
    b.set(xlim=(0.045866, 0.046014), ylim=(-5.9, 6.4), xlabel=r"$q$", ylabel=r"front speed $-v$ ($10^{-4}$)")
    b.xaxis.set_major_locator(matplotlib.ticker.FixedLocator([0.04588, 0.04594, 0.04600]))
    b.xaxis.set_minor_locator(matplotlib.ticker.MultipleLocator(1e-5))
    b.xaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%.5f"))
    h, l = b.get_legend_handles_labels()
    order = [1, 2, 0]
    b.legend([h[i] for i in order], [l[i] for i in order], loc="lower left", handlelength=1.4, labelspacing=0.25, borderpad=0.2)
    b.text(0.95, 0.96, "(b)", transform=b.transAxes, ha="right", va="top")

    # (c) critical radius against 1 / |q* - q|
    xx = np.geomspace(1.2e4, 1.3e5, 50)
    c.plot(xx / 1e4, (D / s) * xx, "k-", lw=0.8, zorder=1, label=fr"$({D / s:.4f})/|q^*-q|$")
    summary["critical"] = []
    for q, v in law["perq"].items():
        if v["a"] <= 2 * v["a_err"]:
            continue
        x = 1 / (qs - float(q))
        err = v["Rc"] * math.hypot(v["a_err"] / v["a"], v["D_err"] / v["D"])       # a and D are positively correlated: an upper bound
        c.errorbar([x / 1e4 / 1.035], [v["Rc"]], [err], fmt="o", color="C3", ms=3.0, capsize=1.2, lw=0.6, zorder=3)
        summary["critical"].append(dict(q=q, kind="absorbing, rates", Rc=v["Rc"], err=err, product=v["Rc"] * (qs - float(q))))
    for key, mk, col, sign in (("R50", "D", "k", 1.0), ("R50_active", "s", "C0", -1.0)):
        for q, v in law[key].items():
            x = 1 / (sign * (qs - float(q)))
            c.errorbar([x / 1e4 * (1.035 if key == "R50" else 1.0)], [v["R50"]], [[v["R50"] - v["lo"]], [v["hi"] - v["R50"]]], fmt=mk,
                       color=col, mfc="w", ms=3.0, mew=0.7, capsize=1.2, lw=0.6, zorder=4)
            summary["critical"].append(dict(q=q, kind=key, Rc=v["R50"], lo=v["lo"], hi=v["hi"], product=v["R50"] / x,
                                            law=(D / s) * x))
    c.set(xscale="log", yscale="log", xlim=(1.3, 12), ylim=(220, 2700), xlabel=r"$1/|q^*-q|$ ($10^4$)",
          ylabel=r"critical radius $R_c$")
    c.set_xticks([2, 5, 10]); c.set_xticklabels(["2", "5", "10"])
    c.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    c.set_yticks([300, 500, 1000, 2000]); c.set_yticklabels(["300", "500", "1000", "2000"])
    c.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    handles = [Line2D([], [], marker="o", ls="", color="C3", ms=3.0, label=r"droplets, $D/a$ per $q$"),
               Line2D([], [], marker="D", ls="", color="k", mfc="w", mew=0.7, ms=3.0, label=r"droplets, $R_{50}$"),
               Line2D([], [], marker="s", ls="", color="C0", mfc="w", mew=0.7, ms=3.0, label=r"active patches, $R_{50}$"),
               Line2D([], [], color="k", lw=0.8, label=r"$(D/s)/|q^*-q|$")]
    c.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.0, 0.90), handlelength=1.3, labelspacing=0.25, borderpad=0.2,
             handletextpad=0.4)
    c.text(0.05, 0.96, "(c)", transform=c.transAxes, ha="left", va="top")

    save(fig, "fig_drop_law")
    (DATA / "summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(f"pooled fit: s = {s:.3f}, q* = {qs:.7f}, D = {D:.4f}, D/s = {D / s:.5f}; {len(drops)} droplets")
    for q, bb in summary["growth_bins"].items():
        print(f"(a) q = {q}: " + "  ".join(f"R={x['R']:.0f} {x['rate']:+.3f}({x['sem']:.3f}) n={x['n']}" for x in bb))
    for x in summary["bands"]:
        print(f"(b) bands q = {x['q']}: {1e4 * x['speed']:+.2f}({1e4 * x['sem']:.2f})e-4, n = {x['n']};  line {1e4 * s * (qs - float(x['q'])):+.2f}e-4")
    for x in summary["strips"]:
        print(f"(b) strips q = {x['q']:.5f}: {1e4 * x['speed']:+.2f}({1e4 * x['sem']:.2f})e-4;  line {1e4 * s * (qs - x['q']):+.2f}e-4")
    for x in summary["critical"]:
        print(f"(c) {x['kind']:18s} q = {x['q']}: R_c = {x['Rc']:.0f}, R_c |q* - q| = {x['product']:.4f}" + (f", law {x['law']:.0f}" if "law" in x else ""))


if __name__ == "__main__":
    main()
