"""Growth law of seeded droplets at p = alpha = 1/2, r = 1, and the critical radius against the front speed.

    python3 fig_drop_law.py            plot from figure_data/drop_law
    python3 fig_drop_law.py --rebuild  first rebuild that folder from the campaign directories, then plot

(a) (dA/dt) / 2 pi of the absorbing droplets against their mean radius, per q, binned as in
campaign/firstorder/drop/fit_drop.py (droplets of one q sorted by mean radius; a new bin starts when
the radius exceeds 1.18 times the first radius of the bin and the bin holds at least three droplets;
a last bin of fewer than three droplets is merged into the one before), with the pooled fit
s (q* - q) R - D.
(b) Speed of flat fronts (bands cut into the stationary active phase, speed of the absorbing phase)
with the line s (q* - q), and the planar fronts of the strip series (campaign/v2, L = 8192, axial,
T = 2e6, fitted over 1e6-2e6 steps, profile threshold 0.3, envelope estimator; sign reversed).
(c) Critical radius against the inverse front speed: active discs far above q* (campaign/v2,
R_c at P_grow = 1/2, velocity of a planar front at the same q) and, near q*, the bracket of the
seeded radii between which the fraction of growing droplets passes one half, at 1 / (s |q* - q|).

Data folder (written by --rebuild): droplets.csv, bands.csv, fates.csv, fit_drop.json,
strip_fronts.csv, critical_radius_far.csv, planar_fronts_far.csv, provenance.json; the plot writes
summary.json there.  Outputs: figs/fig_drop_law.{pdf,png}.
"""
import csv
import hashlib
import json
import math
import os
import shutil
import sys
from collections import defaultdict
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/dn-v3-matplotlib")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.offsetbox import AnnotationBbox, DrawingArea, HPacker, TextArea

BASE = Path(__file__).resolve().parent
DATA = BASE / "figure_data" / "drop_law"
ROOT = Path.home() / "Desktop" / "dn" / "campaign"
SRC = ROOT / "firstorder"
SUMMARIES = ("drop/drop_summary.json", "drop/dropbig_summary.json")
RMIN = 200.0                       # smallest mean radius used in the pooled fit (fit_drop.py --rmin)
D_FAR, OFFSET_FAR = 0.207, 1.4     # R_c = D / v + offset of the active discs far above q* (manuscript, Sec. on critical droplets)
DODGE = 1.10                       # panel (c): brackets of the two kinds are drawn at x / DODGE and x * DODGE
# panel (a): position of the label of each curve (radius, rate, alignment)
Q_LABEL = {"0.04588": (640, 0.335, "right"), "0.04590": (1730, 0.372, "left"), "0.04592": (1730, 0.170, "left"),
           "0.04593": (5500, 0.298, "right"), "0.04594": (3150, -0.205, "right"), "0.04596": (930, -0.275, "left"),
           "0.04600": (930, -0.53, "left")}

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
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def write_csv(name, rows):
    with open(DATA / name, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def rebuild():
    DATA.mkdir(parents=True, exist_ok=True)
    sources, drops, bands, fates = [], [], [], []
    for rel in SUMMARIES:
        d = json.loads((SRC / rel).read_text())
        for x in d["droplets"]:
            drops.append(dict(run=x["name"], q=x["q"], kind=x.get("kind", "absorbing"), R0=f"{x['R0']:.0f}", disc=x["i"],
                              state=x["state"], t_min=f"{d['tmin']:.0f}", t_end=f"{x['t_end']:.0f}", R_tmin=f"{x['R_tmin']:.2f}",
                              R_end=f"{x['R_end']:.2f}", vanished_at="" if x["vanished_at"] is None else f"{x['vanished_at']:.0f}",
                              R_mean=f"{x['R_mean']:.3f}" if "R_mean" in x else "",
                              dAdt_2pi=f"{x['dAdt'] / (2 * math.pi):.6f}" if "dAdt" in x else ""))
        for q, v in d["flat"].items():
            for i, x in enumerate(v["values"]):
                bands.append(dict(q=q, band=i, speed=f"{x:.6e}"))
        for g in d["groups"]:
            fates.append(dict(q=g["q"], kind=g.get("kind", "absorbing"), R0=f"{g['R0']:.0f}", n=g["n"], grew=g["grew"],
                              gone=g["vanished"], t_end=f"{g['t_end']:.0f}", source=Path(rel).name))
        sources.append(dict(path=str(SRC / rel), sha256=sha256(SRC / rel),
                            extracted="`droplets` (per droplet: mean radius and slope of the area for t >= t_min), `flat` (speed of "
                                      "each band, half the slope of its width) and `groups` (counts per q and seeded radius)"))
    write_csv("droplets.csv", drops)
    write_csv("bands.csv", bands)
    write_csv("fates.csv", fates)
    shutil.copy(SRC / "drop/fit_drop.json", DATA / "fit_drop.json")
    sources.append(dict(path=str(SRC / "drop/fit_drop.json"), sha256=sha256(SRC / "drop/fit_drop.json"),
                        extracted="copied whole; s, qstar, D of the pooled fit and their bootstrap intervals are used"))
    # strip fronts near q*: the points of the manuscript figure fig_gpu_fronts for L = 8192, axial bands
    path = ROOT / "v2/results/gpu/front_points.csv"
    rows = [r for r in csv.DictReader(open(path))
            if float(r["p"]) == 0.5 and r["L"] == "8192" and float(r["T"]) == 2e6 and r["ab"] == "1-0"
            and float(r["threshold"]) == 0.3 and r["estimator"] == "envelope" and float(r["t0"]) == 1e6 and float(r["t1"]) == 2e6]
    rows.sort(key=lambda r: float(r["q"]))
    write_csv("strip_fronts.csv", [dict(q=r["q"], n=r["n"], v=r["v"], sem=r["sem"]) for r in rows])
    sources.append(dict(path=str(path), sha256=sha256(path),
                        extracted="rows p = 0.5, L = 8192, T = 2e6, ab = 1-0, threshold = 0.3, estimator = envelope, t0 = 1e6, "
                                  "t1 = 2e6: mean velocity of the active phase over four bands and its standard error"))
    # active discs far above q*: critical radius and the planar-front velocity at the same q
    path = ROOT / "v2/results/droplets/critical_radius.json"
    crit = json.loads(path.read_text())
    sources.append(dict(path=str(path), sha256=sha256(path),
                        extracted="`radius_results` (q, radius at P_grow = 1/2, bootstrap interval) and `curvature` (D, offset)"))
    path = ROOT / "v2/results/drop_fronts/points.csv"
    rows = [r for r in csv.DictReader(open(path))
            if float(r["p"]) == 0.5 and float(r["threshold"]) == 0.3 and float(r["t0"]) == 2000.0 and r["t1"] == "inf"
            and r["estimator"] == "envelope"]
    rows.sort(key=lambda r: float(r["q"]))
    write_csv("planar_fronts_far.csv", [dict(q=r["q"], L=r["L"], Ly=r["Ly"], T=r["T"], n=r["n"], v=r["v"], sem=r["sem"]) for r in rows])
    sources.append(dict(path=str(path), sha256=sha256(path),
                        extracted="rows p = 0.5, threshold = 0.3, t0 = 2000, t1 = inf, estimator = envelope: planar-front velocity "
                                  "per q; interpolated linearly in q to the q of the discs, as in paper/v3/figs/fig_drop.py"))
    xv = np.array([float(r["q"]) for r in rows]); vv = np.array([float(r["v"]) for r in rows])
    out = []
    for r in sorted(crit["radius_results"], key=lambda r: r["q"]):
        inside = r["q"] <= xv.max()
        out.append(dict(q=f"{r['q']:.6f}", R_c=f"{r['radius']:.4f}", ci_low=f"{r['ci_low']:.4f}", ci_high=f"{r['ci_high']:.4f}",
                        v=f"{np.interp(r['q'], xv, vv):.6e}" if inside else "",
                        v_from="" if not inside else "measured at this q" if np.any(np.isclose(xv, r["q"], atol=1e-9)) else "interpolated",
                        D_fit=f"{crit['curvature']['D']:.5f}", offset_fit=f"{crit['curvature']['offset']:.5f}"))
    write_csv("critical_radius_far.csv", out)
    names = ("droplets.csv", "bands.csv", "fates.csv", "fit_drop.json", "strip_fronts.csv", "planar_fronts_far.csv", "critical_radius_far.csv")
    (DATA / "provenance.json").write_text(json.dumps(dict(
        description="Reduced inputs of fig_drop_law.py (python3 fig_drop_law.py --rebuild); no new simulations.",
        sources=sources, local_data=[dict(path=f"figure_data/drop_law/{n}", sha256=sha256(DATA / n)) for n in names]), indent=1) + "\n")
    print("rebuilt", DATA)


def bins(pts):
    """Bins of fit_drop.py: pts = array of (mean radius, rate), returns (R, rate, standard error, n) per bin.

    One change: fit_drop.py leaves a last bin with fewer than three droplets (one droplet of radius 5063 at
    q = 0.04593, drawn there without an error); here it is merged into the bin before it."""
    pts = pts[np.argsort(pts[:, 0])]
    edges = [0]
    for k in range(1, len(pts)):
        if pts[k, 0] > 1.18 * pts[edges[-1], 0] and k - edges[-1] >= 3:
            edges.append(k)
    edges.append(len(pts))
    if len(edges) > 2 and edges[-1] - edges[-2] < 3:      # a last bin of one or two droplets joins the bin before it
        del edges[-2]
    out = []
    for u, v in zip(edges[:-1], edges[1:]):
        g = pts[u:v]
        out.append((g[:, 0].mean(), g[:, 1].mean(), g[:, 1].std(ddof=1) / math.sqrt(len(g)) if len(g) > 1 else 0.0, len(g)))
    return out


def bracket(groups):
    """groups: (seeded radius, grew, n).  Largest radius with fewer than half growing, smallest with more than half."""
    groups = sorted(groups)
    below = [R for R, g, n in groups if 2 * g < n]
    above = [R for R, g, n in groups if 2 * g > n]
    frac = [g / n for _, g, n in groups]
    # smallest radius from which on every seeded radius has more than half growing
    clear = None
    for R, g, n in reversed(groups):
        if 2 * g > n:
            clear = R
        else:
            break
    return dict(lo=max(below) if below else None, hi=min(above) if above else None, hi_all=clear,
                half=[R for R, g, n in groups if 2 * g == n], monotonic=all(b >= a for a, b in zip(frac, frac[1:])),
                counts=[f"{R:.0f}: {g}/{n}" for R, g, n in groups])


def main():
    if "--rebuild" in sys.argv:
        rebuild()
    fit = json.loads((DATA / "fit_drop.json").read_text())
    s, qs, D = fit["s"], fit["qstar"], fit["D"]
    drops = [r for r in csv.DictReader(open(DATA / "droplets.csv"))
             if r["kind"] == "absorbing" and r["dAdt_2pi"] and float(r["R_mean"]) >= RMIN]
    summary = dict(fit=dict(s=s, qstar=qs, D=D, s_68=[fit["boot"]["lo"][0], fit["boot"]["hi"][0]],
                            qstar_68=[fit["boot"]["lo"][1], fit["boot"]["hi"][1]], D_68=[fit["boot"]["lo"][2], fit["boot"]["hi"][2]],
                            n_droplets=fit["n_droplets"], n_bands=fit["n_bands"]),
                   droplets_plotted=len(drops))

    fig, (a, b, c) = plt.subplots(1, 3, figsize=(7.0, 2.3), gridspec_kw=dict(wspace=0.42, width_ratios=[1.10, 0.86, 1.18]))

    # (a) growth rate against radius
    qsu = sorted(set(r["q"] for r in drops))
    cm = plt.get_cmap("viridis")
    summary["growth_bins"] = {}
    for i, q in enumerate(qsu):
        col = cm(0.90 * i / (len(qsu) - 1))
        pts = np.array([(float(r["R_mean"]), float(r["dAdt_2pi"])) for r in drops if r["q"] == q])
        bb = bins(pts)
        summary["growth_bins"][q] = [dict(R=x, rate=y, sem=e, n=n) for x, y, e, n in bb]
        a.errorbar([x[0] for x in bb], [x[1] for x in bb], [x[2] for x in bb], fmt="o", color=col, ms=2.6, capsize=1.1, lw=0.6,
                   mew=0.5, zorder=3)
        rr = np.geomspace(150, pts[:, 0].max() * 1.08, 60)
        a.plot(rr, s * (qs - float(q)) * rr - D, color=col, lw=0.8, zorder=2)
        x, y, ha = Q_LABEL[q]       # label with a short line in the colour of the curve
        key = DrawingArea(7, 4, 0, 0)
        key.add_artist(Line2D([0, 7], [2, 2], color=col, lw=1.3))
        box = HPacker(children=[key, TextArea(("$q=$" if q == qsu[-1] else "") + q, textprops=dict(size=6.3))], align="center",
                      pad=0, sep=1.5)
        a.add_artist(AnnotationBbox(box, (x, y), box_alignment=(0.0 if ha == "left" else 1.0, 0.5), frameon=False, pad=0, zorder=5))
    a.axhline(0, color="0.4", lw=0.5, zorder=1)
    a.set(xscale="log", xlim=(150, 7000), ylim=(-0.60, 0.44), xlabel=r"droplet radius $R$",
          ylabel=r"$(\mathrm{d}A/\mathrm{d}t)/2\pi$")
    a.set_xticks([200, 500, 1000, 2000, 5000])
    a.set_xticklabels(["200", "500", "1000", "2000", "5000"])
    a.xaxis.set_minor_locator(matplotlib.ticker.FixedLocator([300, 400, 600, 700, 800, 900, 3000, 4000, 6000, 7000]))
    a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    a.text(0.05, 0.04, "(a)", transform=a.transAxes, ha="left", va="bottom")

    # (b) flat fronts
    bands = defaultdict(list)
    for r in csv.DictReader(open(DATA / "bands.csv")):
        bands[r["q"]].append(float(r["speed"]))
    qq = np.linspace(0.04586, 0.04602, 50)
    b.plot(qq, 1e4 * s * (qs - qq), "k-", lw=0.8, zorder=2, label=r"$s(q^*-q)$")
    summary["bands"] = []
    for q in sorted(bands):
        v = np.array(bands[q])
        e = v.std(ddof=1) / math.sqrt(len(v))
        summary["bands"].append(dict(q=q, n=len(v), speed=float(v.mean()), sem=float(e)))
    b.errorbar([float(x["q"]) for x in summary["bands"]], [1e4 * x["speed"] for x in summary["bands"]],
               [1e4 * x["sem"] for x in summary["bands"]], fmt="o", color="k", ms=3.0, capsize=1.2, lw=0.6, zorder=4,
               label="bands")
    strips = list(csv.DictReader(open(DATA / "strip_fronts.csv")))
    sq = np.array([float(r["q"]) for r in strips]); sv = -np.array([float(r["v"]) for r in strips])
    se = np.array([float(r["sem"]) for r in strips])
    b.errorbar(sq, 1e4 * sv, 1e4 * se, fmt="s", color="C1", mfc="w", ms=3.0, mew=0.6, capsize=1.2, lw=0.6, zorder=3,
               label="strips")
    w = 1 / se ** 2
    A = np.vstack([sq - 0.04594, np.ones(len(sq))]).T
    cov = np.linalg.inv(A.T @ (A * w[:, None]))
    sl, ic = cov @ (A.T @ (w * sv))
    summary["strips"] = dict(points=[dict(q=float(x), speed=float(y), sem=float(z), n=int(r["n"])) for x, y, z, r in zip(sq, sv, se, strips)],
                             weighted_line=dict(slope=float(-sl), zero=float(0.04594 - ic / sl),
                                                chi2=float((w * (sv - A @ np.array([sl, ic])) ** 2).sum()), dof=len(sq) - 2))
    b.axhline(0, color="0.4", lw=0.5, zorder=1)
    b.axvline(qs, color="0.45", ls="--", lw=0.7, zorder=1)
    b.text(qs + 2.5e-6, 5.6, r"$q^*$", fontsize=8, ha="left", va="center")
    b.set(xlim=(0.045866, 0.046014), ylim=(-5.9, 6.4), xlabel=r"$q$", ylabel=r"front velocity $-v$ ($10^{-4}$)")
    b.xaxis.set_major_locator(matplotlib.ticker.FixedLocator([0.04588, 0.04594, 0.04600]))
    b.xaxis.set_minor_locator(matplotlib.ticker.MultipleLocator(1e-5))
    b.xaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%.5f"))
    h, l = b.get_legend_handles_labels()
    order = [1, 2, 0]
    b.legend([h[i] for i in order], [l[i] for i in order], loc="upper right", handlelength=1.4, labelspacing=0.25, borderpad=0.2,
             bbox_to_anchor=(1.0, 0.88))
    b.text(0.95, 0.96, "(b)", transform=b.transAxes, ha="right", va="top")

    # (c) critical radius against the inverse front speed
    far = [r for r in csv.DictReader(open(DATA / "critical_radius_far.csv")) if r["v"]]
    fx = np.array([1 / float(r["v"]) for r in far]); fy = np.array([float(r["R_c"]) for r in far])
    lo = np.array([float(r["ci_low"]) for r in far]); hi = np.array([float(r["ci_high"]) for r in far])
    A = np.vstack([fx, np.ones(len(fx))]).T
    coef = np.linalg.lstsq(A, fy, rcond=None)[0]
    summary["far"] = dict(points=[dict(q=float(r["q"]), R_c=float(r["R_c"]), ci=[float(r["ci_low"]), float(r["ci_high"])],
                                       v=float(r["v"]), inverse_v=1 / float(r["v"]), R_c_times_v=float(r["R_c"]) * float(r["v"]),
                                       v_from=r["v_from"]) for r in far],
                          refit=dict(D=float(coef[0]), offset=float(coef[1])), line_drawn=dict(D=D_FAR, offset=OFFSET_FAR))
    xx = np.geomspace(8, 4e4, 200)
    c.plot(xx, D_FAR * xx + OFFSET_FAR, "k--", lw=0.8, zorder=1)
    c.plot(xx, D * xx, "k-", lw=0.8, zorder=1)
    c.errorbar(fx, fy, [fy - lo, hi - fy], fmt="D", color="C0", ms=2.6, capsize=1.2, lw=0.6, zorder=3)
    groups = defaultdict(list)
    for r in csv.DictReader(open(DATA / "fates.csv")):
        groups[(r["kind"], r["q"])].append((float(r["R0"]), int(r["grew"]), int(r["n"])))
    summary["brackets"] = []
    for (kind, q), g in sorted(groups.items()):
        br = bracket(g)
        speed = s * (qs - float(q))
        favoured = speed > 0 if kind == "absorbing" else speed < 0      # a critical radius exists on this side only
        x = 1 / abs(speed)
        row = dict(kind=kind, q=q, inverse_speed=x, R_c_law=D * x if favoured else None, **br)
        summary["brackets"].append(row)
        if not favoured or br["lo"] is None:
            continue
        col, mk, xd = ("C3", "o", x / DODGE) if kind == "absorbing" else ("C0", "s", x * DODGE)
        row["x_drawn"] = xd
        if br["hi"] is None:      # only a lower bound
            c.plot([xd], [br["lo"]], mk, color=col, mfc="w", ms=2.5, mew=0.6, zorder=4)
            c.annotate("", xy=(xd, br["lo"] * 2.0), xytext=(xd, br["lo"] * 1.10),
                       arrowprops=dict(arrowstyle="-|>", color=col, lw=0.6, mutation_scale=4.5, shrinkA=0, shrinkB=0), zorder=4)
            continue
        mid = math.sqrt(br["lo"] * br["hi"])
        c.errorbar([xd], [mid], [[mid - br["lo"]], [br["hi"] - mid]], fmt=mk, color=col, mfc="w", ms=2.5, mew=0.6, capsize=1.1,
                   lw=0.8, zorder=4)
        if br["hi_all"] is not None and br["hi_all"] > br["hi"]:
            c.plot([xd, xd], [br["hi"], br["hi_all"]], color=col, lw=0.5, ls=(0, (1.2, 1.2)), zorder=3)
    c.set(xscale="log", yscale="log", xlim=(11, 2.4e4), ylim=(3, 6000), xlabel=r"$1/|v|$ (steps per lattice spacing)",
          ylabel=r"critical radius $R_c$")
    handles = [Line2D([], [], marker="D", ls="", color="C0", ms=2.8, label="active disks"),
               Line2D([], [], marker="s", ls="", color="C0", mfc="w", mew=0.6, ms=3.0, label="active patches"),
               Line2D([], [], marker="o", ls="", color="C3", mfc="w", mew=0.6, ms=3.0, label="absorbing droplets")]
    leg = c.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.0, 0.89), handlelength=1.2, labelspacing=0.25, borderpad=0.2,
                   handletextpad=0.3)
    c.add_artist(leg)
    handles = [Line2D([], [], color="k", ls="--", lw=0.8, label=fr"${D_FAR}/|v|+{OFFSET_FAR}$"),
               Line2D([], [], color="k", ls="-", lw=0.8, label=fr"${D:.3f}/|v|$")]
    c.legend(handles=handles, loc="lower right", handlelength=1.6, labelspacing=0.25, borderpad=0.2)
    c.text(0.05, 0.96, "(c)", transform=c.transAxes, ha="left", va="top")

    (BASE / "figs").mkdir(exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(BASE / "figs" / f"fig_drop_law.{ext}", **({"dpi": 220} if ext == "png" else {}))
    (DATA / "summary.json").write_text(json.dumps(summary, indent=1) + "\n")

    print(f"pooled fit: s = {s:.3f} ({fit['boot']['lo'][0]:.2f} .. {fit['boot']['hi'][0]:.2f}), q* = {qs:.6f} "
          f"({fit['boot']['lo'][1]:.6f} .. {fit['boot']['hi'][1]:.6f}), D = {D:.4f} ({fit['boot']['lo'][2]:.3f} .. {fit['boot']['hi'][2]:.3f}); "
          f"{len(drops)} droplets plotted in (a), fit used {fit['n_droplets']} droplets and {fit['n_bands']} bands")
    for q, bb in summary["growth_bins"].items():
        print(f"(a) q = {q}: " + "  ".join(f"R={x['R']:.0f} {x['rate']:+.3f}({x['sem']:.3f}) n={x['n']}" for x in bb))
    for x in summary["bands"]:
        print(f"(b) bands q = {x['q']}: {1e4 * x['speed']:+.2f}({1e4 * x['sem']:.2f})e-4, n = {x['n']};  line {1e4 * s * (qs - float(x['q'])):+.2f}e-4")
    for x in summary["strips"]["points"]:
        print(f"(b) strips q = {x['q']:.5f}: {1e4 * x['speed']:+.2f}({1e4 * x['sem']:.2f})e-4, n = {x['n']}")
    wl = summary["strips"]["weighted_line"]
    print(f"(b) strips, weighted straight line: slope {wl['slope']:.2f}, zero {wl['zero']:.6f}, chi2 {wl['chi2']:.1f} / {wl['dof']}")
    for x in summary["far"]["points"]:
        print(f"(c) active discs q = {x['q']:.6f}: R_c = {x['R_c']:.2f} [{x['ci'][0]:.2f}, {x['ci'][1]:.2f}], v = {x['v']:.5f} ({x['v_from']}), "
              f"1/v = {x['inverse_v']:.1f}, R_c v = {x['R_c_times_v']:.3f}")
    print(f"(c) refit of the five discs: R_c = {coef[0]:.4f} / v + {coef[1]:.3f}; line drawn: {D_FAR} / |v| + {OFFSET_FAR}")
    for x in summary["brackets"]:
        print(f"(c) {x['kind']:9s} q = {x['q']}: 1/|v| = {x['inverse_speed']:.0f}, bracket [{x['lo']}, {x['hi']}], exactly half at {x['half']}, "
              f"more than half from {x['hi_all']} on, monotonic {x['monotonic']}, law {x['R_c_law'] and round(x['R_c_law'])};  " + ", ".join(x["counts"]))


if __name__ == "__main__":
    main()
