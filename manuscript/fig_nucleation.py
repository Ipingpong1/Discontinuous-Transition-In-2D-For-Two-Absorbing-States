"""Nucleation of the absorbing phase after a quench at p = alpha = 1/2, r = 1 (16384^2 sites).

    python3 fig_nucleation.py            plot from figure_data/nucleation
    python3 fig_nucleation.py --rebuild  first rebuild that folder from campaign/final (series h1_quench), then plot

Stationary states of q = 0.04596 are continued at nine lower values of q (84 runs).
(a) Block map (32 x 32 sites) of one run at one time: interface density of the blocks that hold unlike
pairs, and the state of the blocks that hold none.
(b) Interface density of the whole lattice and of the active phase outside the droplets against time
(campaign/firstorder/drop/analyze_quench.py: a block is absorbed if it holds no unlike pair; droplets
are connected sets of absorbed blocks of radius above 200; the active phase is the lattice farther
than 8 blocks from them).
(c) Rate at which absorbed regions of radius above 500 appear, per site and step, against 1 / (q* - q)
with q* of the seeded droplets: every run with a rate (small symbols), the weighted mean per q, and the
fits of s8_5_h1.py with the end point held at q*: ln J = c - B / (q* - q) (solid), the inverse-square
form (dashed) and a power law (dotted).

Data folder (written by --rebuild): traces.csv, quench_summary.json and rate_fits.json, snapshot.npz,
provenance.json.  Outputs: figs/fig_nucleation.{pdf,png}.
"""
import csv
import hashlib
import json
import math
import os
import re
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
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D

BASE = Path(__file__).resolve().parent
DATA = BASE / "figure_data" / "nucleation"
SRC = Path.home() / "Desktop" / "dn" / "campaign" / "firstorder"
FINAL = Path.home() / "Desktop" / "dn" / "campaign" / "final"
PICTURE = ("quench_q0.04587_s2", 2500000)      # run and time of panel (a)
QSTAR_KEY = "H2 droplets 0.0459406"            # reversal point of the seeded droplets, the end point of the fits
RMIN = "500"                                   # radius threshold of the droplet count used for the rate
X_MAX = 0.7                                    # the density of the active phase is drawn while less than this is absorbed
RHO_RANGE = (0.0, 0.45)
STATE_COLOURS = ("0.80", "0.10")               # absorbing state 0, absorbing state 1
DENSITY_CMAP = ListedColormap(plt.get_cmap("YlOrRd")(np.linspace(0.05, 0.80, 256)))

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


def _one(path):
    sys.dont_write_bytecode = True            # the campaign directory is read-only for this script
    sys.path.insert(0, str(SRC / "drop"))
    import analyze_quench
    return analyze_quench.analyse(path, [200.0, 300.0, 500.0])


def rebuild():
    from concurrent.futures import ProcessPoolExecutor
    DATA.mkdir(parents=True, exist_ok=True)
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(SRC / "drop"))
    import analyze_quench
    sources, rows = [], []
    paths = sorted((FINAL / "out").glob("h1_quench_r1_g*_L16384_s*.blk.npz"))
    with ProcessPoolExecutor(12) as ex:
        results = list(ex.map(_one, paths))
    for path, r in zip(paths, results):
        q, state = re.match(r"h1_quench_r1_g([0-9.]+)_L16384_s(\d+)", path.name).groups()
        name = f"quench_q{q}_s{state}"
        for k in range(len(r["t"])):
            rows.append(dict(run=name, q=q, state=state, t=f"{r['t'][k]:.0f}", rho_all=f"{r['rho_all'][k]:.6f}",
                             rho_act="" if not np.isfinite(r["rho_act"][k]) else f"{r['rho_act'][k]:.6f}",
                             X=f"{r['X'][k]:.6f}", X_big=f"{r['Xbig'][k]:.6f}", N200=int(r["N"][200.0][k]),
                             N300=int(r["N"][300.0][k]), N500=int(r["N"][500.0][k]), R_max=f"{r['Rmax'][k]:.1f}"))
        extracted = ("per record: interface density of the lattice and of the active phase outside the droplets, absorbed "
                     "fraction, number of droplets above three radii (analyze_quench.analyse)")
        if name == PICTURE[0]:
            d = np.load(path)
            k = int(np.flatnonzero(d["t"] == PICTURE[1])[0])
            bond, ones, b, L = d["bond"][k], d["ones"][k], int(d["block"]), int(d["L"])
            lab = analyze_quench.periodic_label(bond == 0)
            ids, cnt = np.unique(lab[lab > 0], return_counts=True)
            rad = np.sqrt(cnt * b * b / math.pi)
            big = [(float(rad[i]), int(ones[lab == ids[i]][0] > 0)) for i in np.argsort(-rad) if rad[i] > 200]
            np.savez_compressed(DATA / "snapshot.npz", bond=bond, ones=ones, block=b, L=L, t=PICTURE[1], q=float(q), run=name,
                                droplet_radius=np.array([x[0] for x in big]), droplet_state=np.array([x[1] for x in big]))
            extracted += f"; bond and ones counts per block of {b} x {b} sites of the whole lattice at t = {PICTURE[1]}"
        sources.append(dict(path=str(path), sha256=sha256(path), extracted=extracted))
    with open(DATA / "traces.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    p = FINAL / "analysis" / "h1_quench_summary.json"
    shutil.copy(p, DATA / "quench_summary.json")
    sources.append(dict(path=str(p), sha256=sha256(p), extracted="copied whole; rates of regions above three radii with their counts, "
                        "half times, density of the active phase during the decay"))
    p = FINAL / "analysis" / "section8" / "s8_5_h1.json"
    h1 = json.loads(p.read_text())
    fx = h1[RMIN]["fixed"]
    fits = dict(threshold=int(RMIN), n=h1[RMIN]["n"], qstar=float(QSTAR_KEY.split()[-1]),
                **{form.replace(" ", "_"): fx[f"{form}, {QSTAR_KEY}"] for form in ("exponential", "inverse square", "power law")},
                free=h1[RMIN]["free"], observed=h1["observed"])
    (DATA / "rate_fits.json").write_text(json.dumps(fits, indent=1) + "\n")
    sources.append(dict(path=str(p), sha256=sha256(p), extracted=f"fits of the rates above radius {RMIN} with the end point held at "
                        f"the reversal of the seeded droplets, and with a free end point"))
    sources.append(dict(path=str(SRC / "drop/analyze_quench.py"), sha256=sha256(SRC / "drop/analyze_quench.py"),
                        extracted="code imported by --rebuild"))
    (DATA / "rate_fit.json").unlink(missing_ok=True)
    names = ("traces.csv", "quench_summary.json", "rate_fits.json", "snapshot.npz")
    (DATA / "provenance.json").write_text(json.dumps(dict(
        description="Reduced inputs of fig_nucleation.py (python3 fig_nucleation.py --rebuild); no new simulations.",
        sources=sources, local_data=[dict(path=f"figure_data/nucleation/{n}", sha256=sha256(DATA / n)) for n in names]), indent=1) + "\n")
    print("rebuilt", DATA)


def main():
    if "--rebuild" in sys.argv:
        rebuild()
    snap = np.load(DATA / "snapshot.npz")
    runs = defaultdict(list)
    for r in csv.DictReader(open(DATA / "traces.csv")):
        runs[(r["q"], r["state"])].append(r)
    qsum = json.loads((DATA / "quench_summary.json").read_text())
    fits = json.loads((DATA / "rate_fits.json").read_text())
    qstar = fits["qstar"]
    fit = dict(c=fits["exponential"]["c"], B=fits["exponential"]["slope"], B_err=fits["exponential"]["slope_err"],
               chi2=fits["exponential"]["chi2"], dof=fits["exponential"]["dof"])
    qs_all = sorted(set(q for q, _ in runs))
    qs_rate = sorted(set(r["q"] for r in qsum if r["rates"].get(RMIN)))
    cm = plt.get_cmap("viridis")
    colour = {q: cm(0.88 * i / (len(qs_rate) - 1)) for i, q in enumerate(qs_rate)}
    for q in qs_all:
        colour.setdefault(q, "0.35")           # no decay within the run: grey

    # layout in inches; content width 5.95 in as in the other full-width figures (see fig_drop_fates.py)
    W, H, XL = 7.0, 2.62, 0.52
    side = 2.02
    yb = 0.36
    fig = plt.figure(figsize=(W, H))

    # (a) picture
    ax = fig.add_axes([XL / W, yb / H, side / W, side / H])
    bond, ones, b, L = snap["bond"], snap["ones"], int(snap["block"]), int(snap["L"])
    absorbed = bond == 0
    rgba = DENSITY_CMAP(plt.Normalize(*RHO_RANGE)(bond / (2.0 * b * b)))
    rgba[absorbed & (ones == 0)] = matplotlib.colors.to_rgba(STATE_COLOURS[0])
    rgba[absorbed & (ones > 0)] = matplotlib.colors.to_rgba(STATE_COLOURS[1])
    im = ax.imshow(rgba, interpolation="none", origin="lower", extent=(0, L, 0, L))
    ax.set(xticks=[], yticks=[], xlim=(0, L), ylim=(0, L))
    for sp in ax.spines.values():
        sp.set_linewidth(0.4)
    bar = 4000
    ybar = -0.055 * L
    ax.plot([0, bar], [ybar, ybar], color="k", lw=1.4, solid_capstyle="butt", clip_on=False)
    ax.text(bar + 0.025 * L, ybar, f"{bar} lattice spacings", fontsize=6.3, ha="left", va="center", clip_on=False)
    # above the picture: panel letter, density scale, the two absorbing states
    ytop = yb + side + 0.05
    fig.text(XL / W, (ytop - 0.01) / H, "(a)", ha="left", va="bottom")
    cax = fig.add_axes([(XL + 0.50) / W, ytop / H, 0.62 / W, 0.06 / H])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=plt.Normalize(*RHO_RANGE), cmap=DENSITY_CMAP), cax=cax, orientation="horizontal",
                      ticks=[0, 0.2, 0.4])
    cb.outline.set_linewidth(0.4)
    cax.tick_params(labelsize=6.3, length=2, pad=1.0, bottom=False, top=True, labelbottom=False, labeltop=True)
    cax.set_xticklabels(["0", "0.2", "0.4"])
    fig.text((XL + 0.39) / W, (ytop + 0.03) / H, r"$\rho$", fontsize=8, ha="center", va="center")
    for i, lab in enumerate(("all 0", "all 1")):
        x = XL + 1.24 + 0.42 * i
        kax = fig.add_axes([x / W, (ytop - 0.012) / H, 0.11 / W, 0.085 / H])
        kax.set_facecolor(STATE_COLOURS[i])
        kax.set(xticks=[], yticks=[])
        for sp in kax.spines.values():
            sp.set_linewidth(0.4)
        fig.text((x + 0.145) / W, (ytop + 0.03) / H, lab, fontsize=7, ha="left", va="center")

    # (b) densities against time: the active phase outside the droplets (top) and the whole lattice (bottom)
    wb = 1.40
    xb = XL + side + 0.52
    h_top = 0.80
    bx = fig.add_axes([xb / W, yb / H, wb / W, (side - h_top - 0.06) / H])
    tx = fig.add_axes([xb / W, (yb + side - h_top) / H, wb / W, h_top / H])
    for (q, state), rr in sorted(runs.items()):
        t = np.array([float(r["t"]) for r in rr]) / 1e6
        X = np.array([float(r["X"]) for r in rr])
        rho = np.array([float(r["rho_all"]) for r in rr])
        act = np.array([float(r["rho_act"]) if r["rho_act"] else np.nan for r in rr])
        bx.plot(t, rho, color=colour[q], lw=0.45, zorder=3)
        ok = (X < X_MAX) & np.isfinite(act) & (t > 0)
        tx.plot(t[ok], act[ok], color=colour[q], lw=0.4, zorder=3)
    bx.set(xlim=(0, 10.2), ylim=(0, 0.31), xlabel=r"$t$ ($10^6$ steps)")
    bx.set_ylabel(r"$\rho$, whole lattice", labelpad=7.0)
    tx.set(xlim=(0, 10.2), ylim=(0.2515, 0.2885))
    tx.set_ylabel(r"$\rho_{\rm out}$, active phase", fontsize=7.4)
    tx.set_yticks([0.26, 0.27, 0.28])
    tx.yaxis.set_minor_locator(matplotlib.ticker.MultipleLocator(0.005))
    bx.set_yticks([0, 0.1, 0.2, 0.3])
    bx.yaxis.set_minor_locator(matplotlib.ticker.MultipleLocator(0.05))
    for axx in (bx, tx):
        axx.xaxis.set_major_locator(matplotlib.ticker.MultipleLocator(2))
        axx.xaxis.set_minor_locator(matplotlib.ticker.MultipleLocator(1))
    tx.tick_params(labelbottom=False)
    tx.text(0.95, 0.07, "(b)", transform=tx.transAxes, ha="right", va="bottom")

    # (c) nucleation rate
    hc = side - 0.30
    xc = xb + wb + 0.60
    cx = fig.add_axes([xc / W, yb / H, (XL + 5.95 - xc) / W, hc / H])
    pts = []
    for r in qsum:
        v = r["rates"].get(RMIN)
        if v and v["rate"] > 0 and float(r["q"]) <= 0.04589 + 1e-9:
            pts.append(dict(run=r["name"], q=r["q"], x=1 / (qstar - float(r["q"])), rate=v["rate"], n=v["n_max"],
                            fit=math.exp(fit["c"] - fit["B"] / (qstar - float(r["q"])))))
    means = []
    for q in sorted(set(p["q"] for p in pts)):
        sub = [p for p in pts if p["q"] == q]
        w = np.array([p["n"] for p in sub], float); y = np.log([p["rate"] for p in sub])
        m = float((w * y).sum() / w.sum())
        means.append(dict(q=q, x=sub[0]["x"], lnJ=m, err=1 / math.sqrt(w.sum()), runs=len(sub)))
        cx.plot([p["x"] / 1e4 for p in sub], [p["rate"] for p in sub], ".", color=colour[q], ms=2.2, alpha=0.55, zorder=2, mew=0)
    cx.errorbar([m["x"] / 1e4 for m in means], [math.exp(m["lnJ"]) for m in means],
                [math.exp(m["lnJ"]) * m["err"] for m in means], fmt="none", ecolor="k", capsize=1.3, lw=0.6, zorder=3)
    for m in means:
        cx.plot([m["x"] / 1e4], [math.exp(m["lnJ"])], "o", color=colour[m["q"]], mec="k", mew=0.35, ms=3.4, zorder=4)
    xx = np.linspace(0.66e4, 2.05e4, 200)
    cx.plot(xx / 1e4, np.exp(fit["c"] - fit["B"] * xx), "k-", lw=0.8, zorder=2)
    f2 = fits["inverse_square"]
    cx.plot(xx / 1e4, np.exp(f2["c"] - f2["slope"] * xx ** 2), "k--", lw=0.7, zorder=1)
    f3 = fits["power_law"]
    cx.plot(xx / 1e4, np.exp(f3["c"] - f3["slope"] * np.log(xx)), "k:", lw=0.9, zorder=1)
    cx.set(yscale="log", xlim=(0.66, 2.05), ylim=(7e-16, 9e-13), xlabel=r"$1/(q^*-q)$ ($10^4$)",
           ylabel=r"nucleation rate $J$ (per site and step)")
    cx.xaxis.set_major_locator(matplotlib.ticker.MultipleLocator(0.4))
    cx.xaxis.set_minor_locator(matplotlib.ticker.MultipleLocator(0.1))
    cx.tick_params(axis="x", which="both", top=False)
    top = cx.secondary_xaxis("top", functions=(lambda x: x, lambda x: x))
    qt = np.array([0.04580, 0.04586, 0.04589])
    top.set_xticks(1e-4 / (qstar - qt))
    top.set_xticklabels([f"{x:.5f}" for x in qt])
    top.set_xticks(1e-4 / (qstar - np.arange(0.04580, 0.045896, 1e-5)), minor=True)
    top.tick_params(axis="x", which="both", direction="in", labelsize=7)
    top.set_xlabel(r"$q$", labelpad=3)
    cx.text(0.95, 0.96, "(c)", transform=cx.transAxes, ha="right", va="top")
    handles = [Line2D([], [], color="k", ls="-", lw=0.8, label=r"$\exp[-B/(q^*-q)]$"),
               Line2D([], [], color="k", ls="--", lw=0.7, label=r"$\exp[-B'/(q^*-q)^2]$"),
               Line2D([], [], color="k", ls=":", lw=0.9, label=r"$(q^*-q)^{x}$")]
    cx.legend(handles=handles, loc="lower left", handlelength=1.7, labelspacing=0.2, borderpad=0.2, handletextpad=0.5, fontsize=5.8)
    # colour key of q, under panel (b)
    handles = [Line2D([], [], color=colour[q], lw=1.3, label=q) for q in qs_all]
    tx.legend(handles=handles, loc="upper left", bbox_to_anchor=(-0.02, 1.34), ncol=5, handlelength=0.9, labelspacing=0.1, borderpad=0.0,
              handletextpad=0.3, columnspacing=0.7, fontsize=5.3)

    (BASE / "figs").mkdir(exist_ok=True)
    for ext in ("pdf", "png"):
        im.set_interpolation("none" if ext == "pdf" else "antialiased")
        fig.savefig(BASE / "figs" / f"fig_nucleation.{ext}", **({"dpi": 220} if ext == "png" else {}))

    X = float(absorbed.mean())
    print(f"(a) run {snap['run']}, q = {float(snap['q']):.5f}, t = {int(snap['t'])}: absorbed fraction {X:.4f} "
          f"(state 0: {float((absorbed & (ones == 0)).mean()):.4f}, state 1: {float((absorbed & (ones > 0)).mean()):.4f}), "
          f"interface density of the lattice {bond.mean() / (2.0 * b * b):.4f}; droplets of radius above 200: "
          + ", ".join(f"{r:.0f}({s})" for r, s in zip(snap["droplet_radius"], snap["droplet_state"])))
    for r in qsum:
        d = r.get("rho_act_during")
        print(f"(b) {r['name']}: steps {r['t_end']:.1e}, half time {r['t_half']}, absorbed at the end {r['X_end']:.3f}, "
              f"density at the first record after the quench {r['rho_first']:.4f}, active phase during the decay "
              + (f"{d[0]:.4f}({d[1]:.4f}) over {d[2]} records" if d else "-"))
    for m in means:
        print(f"(c) q = {m['q']}: {m['runs']} rates, weighted mean J = {math.exp(m['lnJ']):.3e} (relative error {m['err']:.3f}), "
              f"fit {math.exp(fit['c'] - fit['B'] * m['x']):.3e}")
    print(f"(c) fit: ln J = c - B / (q* - q), c = {fit['c']:.3f}, B = {fit['B']:.4e} +- {fit['B_err']:.1e}, chi2 = {fit['chi2']:.2f} / {fit['dof']}, "
          f"q* = {qstar:.7f}; {len(pts)} rates; inverse square chi2 {f2['chi2']:.1f}, power law chi2 {f3['chi2']:.1f} (x = {f3['slope']:.2f})")


if __name__ == "__main__":
    main()
