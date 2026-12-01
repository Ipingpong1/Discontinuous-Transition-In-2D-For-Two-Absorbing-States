"""Seeded droplets at p = alpha = 1/2, r = 1: fate against q and seeded radius, and pictures of two droplets.

    python3 fig_drop_fates.py            plot from figure_data/drop_fates
    python3 fig_drop_fates.py --rebuild  first rebuild that folder from campaign/firstorder, then plot

(a) One marker per q and seeded radius: fraction of the droplets that are larger at the end of the run
than at t = 1e5 (2e5 on the 16384^2 lattices), with the counts grew/n.  Circles: discs of an absorbing
state cut into the stationary active phase; squares: patches of the active phase kept in an absorbing
background.  Curves: critical radius D / (s |q* - q|) of the pooled growth law (fit_drop.json).
(b) Block maps (16 x 16 sites) around two droplets of the runs drop_q0.04590_R350 and
drop_q0.04590_R1000 at four times.

Data folder (written by --rebuild): fates.csv (the `groups` of drop_summary.json and
dropbig_summary.json), fit_drop.json (copy), snapshots.npz (windows of the block maps and the radius
of the two droplets against time), provenance.json.  Outputs: figs/fig_drop_fates.{pdf,png}.
"""
import csv
import hashlib
import json
import os
import shutil
import sys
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
DATA = BASE / "figure_data" / "drop_fates"
SRC = Path.home() / "Desktop" / "dn" / "campaign" / "firstorder"
SUMMARIES = ("drop/drop_summary.json", "drop/dropbig_summary.json")
# pictures: run, task list, index of the disc in the run, half width of the window in sites
PICTURES = {"heal": ("drop_q0.04590_R350", "drop/tasks_drop.tsv", 3, 960),
            "grow": ("drop_q0.04590_R1000", "drop/tasks_drop.tsv", 3, 1920)}
TIMES = (0, 500000, 1000000, 1500000)
RHO_RANGE = (0.0, 0.45)            # colour scale of the block bond density
ABSORBED = "0.10"                  # flat colour of blocks without any unlike pair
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


def rebuild():
    DATA.mkdir(parents=True, exist_ok=True)
    sources = []
    rows = []
    for rel in SUMMARIES:
        d = json.loads((SRC / rel).read_text())
        for g in d["groups"]:
            rows.append(dict(q=g["q"], kind=g.get("kind", "absorbing"), R0=f"{g['R0']:.0f}", n=g["n"], grew=g["grew"],
                             gone=g["vanished"], R_tmin=f"{g['R_tmin']:.1f}", R_end=f"{g['R_end']:.1f}",
                             t_min=f"{d['tmin']:.0f}", t_end=f"{g['t_end']:.0f}",
                             L=16384 if "dropbig" in rel else 8192, source=Path(rel).name))
        sources.append(dict(path=str(SRC / rel), sha256=sha256(SRC / rel),
                            extracted="`groups`: per q, kind and seeded radius the number of droplets, of droplets larger "
                                      "at the end than at t_min (grew) and of droplets that fell below radius 100 (gone)"))
    with open(DATA / "fates.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    shutil.copy(SRC / "drop/fit_drop.json", DATA / "fit_drop.json")
    sources.append(dict(path=str(SRC / "drop/fit_drop.json"), sha256=sha256(SRC / "drop/fit_drop.json"),
                        extracted="copied whole; s, qstar, D of the pooled fit are used"))
    # pictures: windows of the block maps around one seeded disc, and the radius of that droplet against time
    sys.dont_write_bytecode = True            # the campaign directory is read-only for this script
    sys.path.insert(0, str(SRC / "drop"))
    import analyze_drop
    import carve
    out = dict(times=np.array(TIMES))
    for key, (name, tasks, idx, half) in PICTURES.items():
        discs = None
        for line in open(SRC / tasks):
            w = line.rstrip("\n").split("\t")
            if w[0] == name:
                q, discs = w[1], carve.parse_discs(w[7])
        x0, y0, R0, state = discs[idx]
        path = SRC / "drop" / "out" / f"{name}.blk.npz"
        d = np.load(path)
        t, bond, ones, b, L = d["t"], d["bond"], d["ones"], int(d["block"]), int(d["L"])
        h = half // b
        ix = (np.arange(-h, h) + int(x0 // b)) % bond.shape[2]
        iy = (np.arange(-h, h) + int(y0 // b)) % bond.shape[1]
        ks = [int(np.flatnonzero(t == tt)[0]) for tt in TIMES]
        tr, R, Rcomp, rho_bulk = analyze_drop.radii(path, discs)
        out.update({f"{key}_bond": np.array([bond[k][np.ix_(iy, ix)] for k in ks]),
                    f"{key}_ones": np.array([ones[k][np.ix_(iy, ix)] for k in ks]),
                    f"{key}_block": b, f"{key}_half": half, f"{key}_centre": np.array([x0, y0]), f"{key}_R0": R0,
                    f"{key}_state": state, f"{key}_q": float(q), f"{key}_run": name, f"{key}_disc": idx,
                    f"{key}_t": tr, f"{key}_R": R[:, idx], f"{key}_Rcomp": Rcomp[:, idx], f"{key}_rho_bulk": rho_bulk})
        sources.append(dict(path=str(path), sha256=sha256(path),
                            extracted=f"bond and ones counts per block of {b} x {b} sites in the window of {2 * half} x {2 * half} "
                                      f"sites centred on disc {idx} at ({x0:.0f}, {y0:.0f}), at t = {', '.join(str(x) for x in TIMES)}; "
                                      "deficit and component radius of that droplet at every record (analyze_drop.radii)"))
    for rel in sorted(set(p[1] for p in PICTURES.values())) + ["drop/analyze_drop.py", "drop/carve.py"]:
        sources.append(dict(path=str(SRC / rel), sha256=sha256(SRC / rel),
                            extracted="disc centres of the two runs" if rel.endswith(".tsv") else "code imported by --rebuild"))
    np.savez_compressed(DATA / "snapshots.npz", **out)
    local = [dict(path=f"figure_data/drop_fates/{n}", sha256=sha256(DATA / n)) for n in ("fates.csv", "fit_drop.json", "snapshots.npz")]
    (DATA / "provenance.json").write_text(json.dumps(dict(
        description="Reduced inputs of fig_drop_fates.py (python3 fig_drop_fates.py --rebuild); no new simulations.",
        sources=sources, local_data=local), indent=1) + "\n")
    print("rebuilt", DATA)


# Count labels.  Default: to the left of the marker for q <= 0.04592, to the right for the other columns.
# Exceptions keep the labels clear of the two curves, of the line at q* and of each other:
# (side, vertical shift in points), side = L, R (beside), A, B (centred above, below), BL, BR (below, to one side).
PLACE = {("0.04588", "absorbing", 250): ("B", 0.0), ("0.04588", "absorbing", 350): ("L", -0.6),
         ("0.04588", "absorbing", 400): ("L", 0.9),
         ("0.04590", "absorbing", 350): ("B", 0.0), ("0.04590", "absorbing", 450): ("R", -1.5),
         ("0.04590", "absorbing", 500): ("L", 1.0),
         ("0.04592", "absorbing", 700): ("B", 0.0), ("0.04592", "absorbing", 1100): ("L", -1.7),
         ("0.04592", "absorbing", 1200): ("L", 1.7),
         ("0.04593", "absorbing", 3000): ("L", 0.0), ("0.04593", "absorbing", 4000): ("L", 0.0),
         ("0.04593", "absorbing", 5000): ("L", 0.0),
         ("0.04594", "absorbing", 3000): ("BR", -2.6),
         ("0.04596", "absorbing", 500): ("A", 0.0),
         ("0.04598", "active", 450): ("R", 1.6), ("0.04600", "active", 300): ("BL", 0.0)}
# the absorbing droplets and the active patches of radius 500 at q = 0.04596 share one position: drawn side by side
DODGE = {("0.04596", "absorbing", 500): -2.6e-6, ("0.04596", "active", 500): 2.6e-6}
COUNT_SIZE = 5.5                   # points in the figure; 6.4 pt when the figure is set 7 in wide


def area(n):
    """Marker area in points^2 for n droplets."""
    return 2.5 + 0.85 * n


def main():
    if "--rebuild" in sys.argv:
        rebuild()
    rows = list(csv.DictReader(open(DATA / "fates.csv")))
    fit = json.loads((DATA / "fit_drop.json").read_text())
    s, qs, D = fit["s"], fit["qstar"], fit["D"]
    snap = np.load(DATA / "snapshots.npz")
    images = []

    # Layout in inches.  The canvas is 7.0 in wide as in the other full-width figures; the content spans
    # 5.95 in of it (the width the tight bounding box leaves in those figures), so that the type has the
    # same size as theirs when the figure is set to the text width.
    W, H, XL = 7.0, 2.50, 0.52
    fig = plt.figure(figsize=(W, H))
    a = fig.add_axes([(XL + 0.44) / W, 0.34 / H, 3.10 / W, (H - 0.34 - 0.05) / H])
    cmap = plt.get_cmap("coolwarm_r")
    sc = None
    for kind, marker in (("absorbing", "o"), ("active", "s")):
        for r in rows:
            if r["kind"] != kind:
                continue
            key = (r["q"], kind, int(r["R0"]))
            x, y, n, grew = float(r["q"]) + DODGE.get(key, 0.0), float(r["R0"]), int(r["n"]), int(r["grew"])
            sc = a.scatter([x], [y], c=[grew / n], s=area(n), cmap=cmap, vmin=0, vmax=1, marker=marker,
                           edgecolor="k", linewidth=0.35, zorder=3)
            off = 0.5 * np.sqrt(area(n)) * (1.13 if marker == "o" else 1.0) + 1.0
            side_, dy = PLACE.get(key, ("L" if float(r["q"]) < 0.045925 else "R", 0.0))
            xy, ha, va = {"L": ((-off, dy), "right", "center_baseline"), "R": ((off, dy), "left", "center_baseline"),
                          "A": ((0.0, off + 0.3), "center", "bottom"), "B": ((0.0, -off - 0.3), "center", "top"),
                          "BL": ((1.5, -off - 0.3 + dy), "right", "top"), "BR": ((0.3, -off - 0.3 + dy), "left", "top")}[side_]
            a.annotate(f"{grew}/{n}", (x, y), textcoords="offset points", xytext=xy, ha=ha, va=va, fontsize=COUNT_SIZE, zorder=4)
    qq = np.linspace(0.04586, qs - 1e-7, 600)
    a.plot(qq, D / (s * (qs - qq)), "k-", lw=0.9, zorder=2)
    qq = np.linspace(qs + 1e-7, 0.04602, 600)
    a.plot(qq, D / (s * (qq - qs)), "k:", lw=0.9, zorder=2)
    a.axvline(qs, color="0.45", ls="--", lw=0.7, zorder=1)
    a.set(yscale="log", xlim=(0.045867, 0.046013), ylim=(165, 7400), xlabel=r"$q$", ylabel=r"seeded radius $R$")
    a.xaxis.set_major_locator(matplotlib.ticker.MultipleLocator(4e-5))
    a.xaxis.set_minor_locator(matplotlib.ticker.MultipleLocator(1e-5))
    a.xaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%.5f"))
    a.set_yticks([200, 500, 1000, 2000, 5000])
    a.set_yticklabels(["200", "500", "1000", "2000", "5000"])
    a.yaxis.set_minor_locator(matplotlib.ticker.FixedLocator([300, 400, 600, 700, 800, 900, 3000, 4000, 6000, 7000]))
    a.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    a.text(qs + 1.3e-6, 196, r"$q^*$", fontsize=8, ha="left", va="center")
    handles = [Line2D([], [], marker="o", ls="", mfc="0.8", mec="k", mew=0.35, ms=3.8, label="absorbing droplet"),
               Line2D([], [], marker="s", ls="", mfc="0.8", mec="k", mew=0.35, ms=3.5, label="active patch")]
    leg = a.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.085, 1.005), handlelength=1.5, labelspacing=0.2,
                   borderpad=0.3, handletextpad=0.5)
    a.add_artist(leg)
    handles = [Line2D([], [], color="k", ls="-", lw=0.9, label=r"$R_c=D/[s(q^*-q)]$"),
               Line2D([], [], color="k", ls=":", lw=0.9, label=r"$R_c=D/[s(q-q^*)]$")]
    a.legend(handles=handles, loc="upper right", bbox_to_anchor=(1.0, 0.80), handlelength=1.6, labelspacing=0.25,
             borderpad=0.3, handletextpad=0.5)
    cax = a.inset_axes([0.665, 0.915, 0.30, 0.032])
    cb = fig.colorbar(sc, cax=cax, orientation="horizontal", ticks=[0, 0.5, 1])
    cb.outline.set_linewidth(0.4)
    cax.tick_params(labelsize=6.3, length=2, pad=1.5, top=False)
    cax.set_xticklabels(["0", "0.5", "1"])
    cax.set_xlabel("fraction that grew", fontsize=7, labelpad=1.5)
    a.text(0.022, 0.97, "(a)", transform=a.transAxes, ha="left", va="top")

    # (b) pictures
    gap = 0.022
    x0 = XL + 0.44 + 3.10 + 0.31
    side = (XL + 5.95 - x0 - 3 * gap) / 4
    ytop = H - 0.05 - 0.17
    rowgap = 0.20
    cm = DENSITY_CMAP.copy()
    cm.set_bad(ABSORBED)
    axes = {}
    for r, key in enumerate(("heal", "grow")):
        bond, b, half = snap[f"{key}_bond"], int(snap[f"{key}_block"]), int(snap[f"{key}_half"])
        yb = ytop - side - r * (side + rowgap)
        for c in range(len(TIMES)):
            ax = fig.add_axes([(x0 + c * (side + gap)) / W, yb / H, side / W, side / H])
            rho = bond[c] / (2.0 * b * b)
            im = ax.imshow(np.ma.masked_where(bond[c] == 0, rho), cmap=cm, vmin=RHO_RANGE[0], vmax=RHO_RANGE[1],
                           interpolation="none", origin="lower", extent=(-half, half, -half, half))
            images.append(im)
            ax.set(xticks=[], yticks=[])
            for sp in ax.spines.values():
                sp.set_linewidth(0.4)
            axes[(r, c)] = ax
            if r == 0:
                tt = TIMES[c] / 1e6
                ax.set_title(r"$t=0$" if c == 0 else fr"${tt:.1f}\times10^6$", fontsize=7, pad=2.5)
        axes[(r, 0)].set_ylabel(fr"$R={float(snap[f'{key}_R0']):.0f}$", fontsize=7, labelpad=2)
        # scale bar under the first picture of the row
        bar = 500 if half < 1500 else 1000
        ax = axes[(r, 0)]
        yb_ = -half - 0.135 * 2 * half
        ax.plot([-half, -half + bar], [yb_, yb_], color="k", lw=1.4, solid_capstyle="butt", clip_on=False)
        ax.text(-half + bar + 0.06 * 2 * half, yb_, f"{bar} lattice spacings", fontsize=6.3, ha="left", va="center", clip_on=False)
        ax.set(xlim=(-half, half), ylim=(-half, half))
    fig.text((x0 - 0.19) / W, (ytop + 0.045) / H, "(b)", ha="left", va="bottom")
    # colour key of the pictures
    yk = 0.34 + 0.28
    cax = fig.add_axes([x0 / W, yk / H, 1.05 / W, 0.06 / H])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=plt.Normalize(*RHO_RANGE), cmap=DENSITY_CMAP), cax=cax, orientation="horizontal",
                      ticks=[0, 0.2, 0.4])
    cb.outline.set_linewidth(0.4)
    cax.tick_params(labelsize=6.3, length=2, pad=1.5, top=False)
    cax.set_xticklabels(["0", "0.2", "0.4"])
    cax.set_xlabel(r"interface density $\rho$", fontsize=7, labelpad=1.5)
    kax = fig.add_axes([(x0 + 1.30) / W, yk / H, 0.12 / W, 0.06 / H])
    kax.set_facecolor(ABSORBED)
    kax.set(xticks=[], yticks=[])
    for sp in kax.spines.values():
        sp.set_linewidth(0.4)
    fig.text((x0 + 1.47) / W, (yk + 0.03) / H, "absorbed", fontsize=7, ha="left", va="center")

    (BASE / "figs").mkdir(exist_ok=True)
    for ext in ("pdf", "png"):
        for im in images:       # pdf: the block maps are embedded as they are; png: resampled to the pixel grid
            im.set_interpolation("none" if ext == "pdf" else "antialiased")
        fig.savefig(BASE / "figs" / f"fig_drop_fates.{ext}", **({"dpi": 220} if ext == "png" else {}))

    print(f"pooled fit: s = {s:.3f}, q* = {qs:.6f}, D = {D:.4f}")
    for kind in ("absorbing", "active"):
        print(f"{kind}: " + "; ".join(f"q={r['q']} R={r['R0']} {r['grew']}/{r['n']}" for r in rows if r["kind"] == kind))
    for key in ("heal", "grow"):
        t, R, Rc = snap[f"{key}_t"], snap[f"{key}_R"], snap[f"{key}_Rcomp"]
        ks = [int(np.flatnonzero(t == tt)[0]) for tt in TIMES]
        print(f"{key}: run {snap[f'{key}_run']} disc {int(snap[f'{key}_disc'])} (state {int(snap[f'{key}_state'])}), q = {float(snap[f'{key}_q']):.5f}, "
              f"window {2 * int(snap[f'{key}_half'])} sites, blocks of {int(snap[f'{key}_block'])}; deficit radius at t = "
              + ", ".join(f"{t[k]:.0f}: {R[k]:.0f}" for k in ks) + "; component radius "
              + ", ".join(f"{Rc[k]:.0f}" for k in ks)
              + "; absorbed fraction of the window " + ", ".join(f"{(snap[f'{key}_bond'][i] == 0).mean():.3f}" for i in range(len(ks))))


if __name__ == "__main__":
    main()
