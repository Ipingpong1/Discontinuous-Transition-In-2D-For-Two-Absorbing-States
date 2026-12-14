"""Active branch at p = alpha = 1/2: density, inverse susceptibility, front velocity.

    python3 fig_active_branch.py --copy     copy oz_late.json from the campaign directory, then plot
    python3 fig_active_branch.py            plot from figure_data/active_branch

Run from any directory.  Outputs: figs/fig_pretrans.{pdf,png} (density, inverse susceptibility, front velocity;
Supplemental Material), figs/fig_active_branch.{pdf,png} (main text: density, the bulk trace at q = 0.04594 from
figure_data/bulk_active_curves.csv as in fig_bulk_traces.py, front velocity) and
figure_data/active_branch/fit_summary.json.

The CSVs in figure_data/active_branch are row subsets (p = 0.5) of the existing
reduced tables of the simulation archive; see provenance.json there.  No
simulation is rerun.  The only new reductions are (i) window-length-weighted
pooling of the per-run susceptibility over sizes L >= 1024 and (ii) a weighted
straight-line fit of 1/chi against q.

Scan next to q* (campaign/firstorder, tests 1 and 2): oz_late.json is a verbatim copy of the table of
gpu/analyze_oz.py --from 1.5e6, the susceptibility chi and correlation length xi from Ornstein-Zernike
fits of the structure factor over t >= 1.5e6 steps (errors over runs).  From its stationary points the
script computes (iii) the weighted straight line through 1/chi at q = 0.04594 ... 0.04600 and (iv) a fit
chi ~ (q - q0)^-x with a free exponent at q = 0.04592 ... 0.04600, both with the two lattice sizes pooled
per q.  The extrapolated divergence of chi is shown as a band from q_s of the wide-range fit (ii) to q0
of (iv).  fit_summary.json keeps its earlier keys; the keys oz_* and q_s_band* are new.
"""
import csv
import hashlib
import json
import os
import shutil
import sys
from collections import defaultdict
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/dn-v3-matplotlib")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

BASE = Path(__file__).resolve().parent
DATA = BASE / "figure_data" / "active_branch"
QSTAR, QLO, QHI = 0.04594, 0.04592, 0.04596
LMIN = 1024
OZ_SRC = Path.home() / "Desktop" / "dn" / "campaign" / "firstorder" / "oz_late.json"
# Stationary points of the scan next to q* (campaign/firstorder/README.md).  q = 0.04590 passes the density test of
# oz_late.json ("stationary") but its chi and xi still grow during the window, and at q <= 0.04588 the active phase
# ends by droplets; those rows are not used.
OZ_STATIONARY = {8192: ("0.04592", "0.04594", "0.04596", "0.04598", "0.04600"), 16384: ("0.04592", "0.04596")}
OZ_LINE = ("0.04594", "0.04596", "0.04598", "0.04600")      # range of the straight line through 1/chi
OZ_MARK = {8192: "D", 16384: "x"}
OZ_COLOR = "C3"
BAND_FACE, BAND_HATCH = "#fbe7c6", "#c9943a"                # band of the extrapolated divergence (q* band: gray)

plt.rcParams.update({
    "font.family": "serif", "mathtext.fontset": "cm", "font.size": 8,
    "axes.labelsize": 8, "axes.titlesize": 8, "legend.fontsize": 6.3,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "lines.linewidth": 1.0,
    "lines.markersize": 3.5, "axes.linewidth": 0.6,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True, "legend.frameon": False,
    "savefig.bbox": "tight", "savefig.pad_inches": 0.02, "pdf.fonttype": 42,
})
plt.rcParams["hatch.linewidth"] = 0.35


def read(name):
    with (DATA / name).open(newline="") as stream:
        return list(csv.DictReader(stream))


def load_bulk():
    runs = []
    for name, source in (("bulk_runs_cpu.csv", "survey"), ("bulk_runs_gpu.csv", "extended")):
        for r in read(name):
            runs.append(dict(source=source, q=float(r["q"]), L=int(r["Lx"]),
                             w=float(r["T"]) - float(r["late_start"]),
                             rho=float(r["rho_all"]), chi=float(r["chi_all"]),
                             absorbed=r["absorption_event"] == "True"))
    return runs


def wmean(values, weights):
    values, weights = np.asarray(values, float), np.asarray(weights, float)
    return float(np.sum(values * weights) / np.sum(weights))


def pooled_chi(runs, rng=None):
    """Window-length-weighted chi per q over all runs with L >= LMIN."""
    groups = defaultdict(list)
    for r in runs:
        if r["L"] >= LMIN and r["q"] >= QLO - 1e-12:
            groups[r["q"]].append(r)
    out = {}
    for q, rs in groups.items():
        if rng is not None:
            rs = [rs[i] for i in rng.integers(0, len(rs), len(rs))]
        out[q] = wmean([r["chi"] for r in rs], [r["w"] for r in rs])
    return out


def line_fit(q, y, sigma):
    w = 1.0 / np.asarray(sigma) ** 2
    A = np.vstack([q, np.ones_like(q)]).T
    cov = np.linalg.inv(A.T @ (A * w[:, None]))
    slope, icpt = cov @ (A.T @ (w * y))
    chi2 = float(np.sum(w * (y - slope * q - icpt) ** 2))
    return slope, icpt, chi2


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def copy_oz():
    """Copy the Ornstein-Zernike table of the scan next to q* and record it in provenance.json."""
    shutil.copy(OZ_SRC, DATA / "oz_late.json")
    prov = json.loads((DATA / "provenance.json").read_text())
    prov["sources"] = [s for s in prov["sources"] if s["path"] != str(OZ_SRC)] + [dict(
        path=str(OZ_SRC), sha256=sha256(OZ_SRC),
        selection="verbatim copy; used: chi and xi (mean and standard error over runs) of the stationary rows "
                  + "; ".join(f"L = {L}: q = " + ", ".join(qs) for L, qs in OZ_STATIONARY.items()))]
    local = "figure_data/active_branch/oz_late.json"
    prov["local_data"] = [s for s in prov["local_data"] if s["path"] != local] + [dict(path=local, sha256=sha256(DATA / "oz_late.json"))]
    (DATA / "provenance.json").write_text(json.dumps(prov, indent=2) + "\n")


def zero_fit(pts):
    """Weighted straight line through 1/chi of the points (q, chi, error): zero, its error, amplitude."""
    q, chi, err = (np.array(v, float) for v in zip(*pts))
    w = chi ** 4 / err ** 2
    A = np.vstack([q, np.ones_like(q)]).T
    cov = np.linalg.inv(A.T @ (A * w[:, None]))
    slope, icpt = cov @ (A.T @ (w / chi))
    J = np.array([icpt / slope ** 2, -1 / slope])
    return dict(q_s=float(-icpt / slope), q_s_err=float(np.sqrt(J @ cov @ J)), slope=float(slope), amplitude=float(1 / slope),
                chi2=float(np.sum(w * (1 / chi - slope * q - icpt) ** 2)), dof=len(q) - 2, q_fitted=[float(x) for x in q])


def free_exponent(pts, span=6.0e-4, step=1.0e-7):
    """ln y = ln A - x ln(q - q0), scanned in q0; ranges: chi2 within 1 of the minimum."""
    q, y, err = (np.array(v, float) for v in zip(*pts))
    w = (y / err) ** 2
    scan = []
    for q0 in np.arange(q.min() - span, q.min() - 2.0e-6, step):
        A = np.vstack([np.log(q - q0), np.ones_like(q)]).T
        b = np.linalg.solve(A.T @ (A * w[:, None]), A.T @ (w * np.log(y)))
        scan.append((float(np.sum(w * (np.log(y) - A @ b) ** 2)), q0, -b[0], b[1]))
    scan = np.array(scan)
    i = scan[:, 0].argmin()
    ok = scan[scan[:, 0] < scan[i, 0] + 1]
    return dict(q0=float(scan[i, 1]), q0_range=[float(ok[0, 1]), float(ok[-1, 1])], exponent=float(scan[i, 2]),
                exponent_range=[float(ok[:, 2].min()), float(ok[:, 2].max())], ln_amplitude=float(scan[i, 3]),
                chi2=float(scan[i, 0]), dof=len(q) - 3, q_fitted=[float(x) for x in q])


def pool(rows, key):
    """Inverse-variance mean over lattice sizes of rows[L] = (value, error)."""
    v, e = (np.array(x, float) for x in zip(*[r[key] for r in rows]))
    return float(np.sum(v / e ** 2) / np.sum(1 / e ** 2)), float(1 / np.sqrt(np.sum(1 / e ** 2)))


if "--copy" in sys.argv:
    copy_oz()
runs = load_bulk()
rng = np.random.default_rng(20261113)

# ---- susceptibility: pooled values, run-bootstrap errors, Curie-Weiss fit -------------
chi0 = pooled_chi(runs)
qs_all = np.array(sorted(chi0))
boot = np.array([[pooled_chi(runs, rng)[q] for q in qs_all] for _ in range(4000)])
chi_val = np.array([chi0[q] for q in qs_all])
chi_err = boot.std(axis=0, ddof=1)
inv, inv_err = 1.0 / chi_val, chi_err / chi_val ** 2

ranges = {
    "all q >= 0.04592": qs_all >= QLO - 1e-12,
    "q >= 0.04594": qs_all >= QSTAR - 1e-12,
    "q >= 0.04600": qs_all >= 0.0460 - 1e-12,
    "q <= 0.046818": qs_all <= 0.046818 + 1e-12,
}
fits = {}
for name, mask in ranges.items():
    slope, icpt, chi2 = line_fit(qs_all[mask], inv[mask], inv_err[mask])
    bq = []
    for b in boot:
        s, i, _ = line_fit(qs_all[mask], 1.0 / b[mask], inv_err[mask])
        bq.append(-i / s)
    fits[name] = dict(q_s=-icpt / slope, q_s_boot_sd=float(np.std(bq, ddof=1)),
                      slope=slope, amplitude=1.0 / slope, chi2=chi2, dof=int(mask.sum() - 2))
main = fits["all q >= 0.04592"]
q_s = main["q_s"]
q_s_lo = min(f["q_s"] for f in fits.values())
q_s_hi = max(f["q_s"] for f in fits.values())

# free exponent: ln chi = ln A - gamma ln(q - q0), scanned in q0
best = None
for q0 in np.arange(0.04520, 0.04590, 1e-6):
    x = np.log(qs_all - q0)
    w = (chi_val / chi_err) ** 2
    A = np.vstack([x, np.ones_like(x)]).T
    cov = np.linalg.inv(A.T @ (A * w[:, None]))
    b = cov @ (A.T @ (w * np.log(chi_val)))
    c2 = float(np.sum(w * (np.log(chi_val) - A @ b) ** 2))
    if best is None or c2 < best[0]:
        best = (c2, q0, -b[0])

# ---- density ---------------------------------------------------------------------------
dens = defaultdict(list)
for r in runs:
    if r["L"] >= LMIN:
        dens[(r["source"], r["L"], r["q"])].append(r)
rho_pts = []
for (source, L, q), rs in sorted(dens.items()):
    v = np.array([r["rho"] for r in rs])
    rho_pts.append(dict(source=source, L=L, q=q, n=len(rs), rho=float(v.mean()),
                        sem=float(v.std(ddof=1) / np.sqrt(len(v))) if len(v) > 1 else 0.0))
branch = {}
for q in qs_all:
    rs = [r for r in runs if r["q"] == q and r["L"] >= LMIN]
    Lmax = max(r["L"] for r in rs)
    branch[q] = float(np.mean([r["rho"] for r in rs if r["L"] == Lmax]))
bq = np.array(sorted(branch))
brho = np.array([branch[q] for q in bq])
slopes = [dict(q_lo=float(bq[i]), q_hi=float(bq[i + 1]),
               drho_dq=float((brho[i + 1] - brho[i]) / (bq[i + 1] - bq[i])))
          for i in range(len(bq) - 1)]

# ---- planar-front velocities ------------------------------------------------------------
fr = sorted((float(r["q"]), float(r["v"]), float(r["sem"]), int(r["n"])) for r in read("front_points.csv"))
fr = np.array([f for f in fr if 0.0438 <= f[0] <= 0.0489])

# metastable active phase below q* (Sec. IV E): runs that stay active to the horizon, not part of the fit
meta_file = BASE / "figure_data" / "window_lifetimes" / "summary.json"
meta = [m for m in json.loads(meta_file.read_text()).get("active_to_horizon", [])
        if not m["quench"] and m["L"] == 1024 and m["q"] == "0.04586" and m["left_plateau"] == 0] if meta_file.exists() else []

# ---- scan next to q*: Ornstein-Zernike susceptibilities, straight line and free exponent ------------------
oz_rows = {(r["L"], r["q"]): r for r in json.loads((DATA / "oz_late.json").read_text())["rows"]}
oz = [dict(L=L, q=q, runs=oz_rows[(L, q)]["n"], chi=oz_rows[(L, q)]["chi"][0], chi_sem=oz_rows[(L, q)]["chi"][1],
           xi=oz_rows[(L, q)]["xi"][0], xi_sem=oz_rows[(L, q)]["xi"][1]) for L, qs in OZ_STATIONARY.items() for q in qs]
oz_pool = []
for q in OZ_STATIONARY[8192]:
    rs = [oz_rows[(L, q)] for L in OZ_STATIONARY if q in OZ_STATIONARY[L]]
    (cv, ce), (xv, xe) = pool(rs, "chi"), pool(rs, "xi")
    oz_pool.append(dict(q=q, sizes=[L for L in OZ_STATIONARY if q in OZ_STATIONARY[L]], chi=cv, chi_sem=ce, xi=xv, xi_sem=xe))
chi_pts = lambda sel: [(float(x["q"]), x["chi"], x["chi_sem"]) for x in sel]
oz_line = zero_fit(chi_pts([x for x in oz_pool if x["q"] in OZ_LINE]))
oz_line_8192 = zero_fit(chi_pts([x for x in oz if x["L"] == 8192 and x["q"] in OZ_LINE]))
oz_line_wide = zero_fit(chi_pts(oz_pool))                    # with q = 0.04592: the straight line fails
oz_free = free_exponent(chi_pts(oz_pool))
oz_free_xi = free_exponent([(float(x["q"]), x["xi"], x["xi_sem"]) for x in oz_pool])
band = [q_s, oz_free["q0"]]                                  # range of the extrapolated divergence of chi

summary = dict(
    q_star=QSTAR, q_star_range=[QLO, QHI], L_min=LMIN,
    chi_points=[dict(q=float(q), chi=float(c), boot_sd=float(e)) for q, c, e in zip(qs_all, chi_val, chi_err)],
    curie_weiss_fits=fits,
    q_s=q_s, q_s_fit_range_spread=[q_s_lo, q_s_hi],
    one_minus_qs_over_qstar=1 - q_s / QSTAR,
    free_exponent_fit=dict(q0=float(best[1]), gamma=float(best[2]), chi2=best[0], dof=len(qs_all) - 3),
    density_branch=[dict(q=float(q), rho=float(r)) for q, r in zip(bq, brho)],
    density_slopes=slopes,
    metastable_point=meta,
)
# new keys (scan next to q*); the keys above are unchanged
summary.update(
    oz_window="t >= 1.5e6 steps (runs of 5e6 steps); errors over runs",
    oz_points=oz, oz_points_pooled=oz_pool,
    oz_line_fit=dict(oz_line, one_minus_qs_over_qstar=1 - oz_line["q_s"] / QSTAR, sizes="pooled per q"),
    oz_line_fit_L8192=dict(oz_line_8192, one_minus_qs_over_qstar=1 - oz_line_8192["q_s"] / QSTAR),
    oz_line_fit_with_0p04592=dict(oz_line_wide, sizes="pooled per q"),
    oz_free_exponent_fit=dict(oz_free, one_minus_q0_over_qstar=1 - oz_free["q0"] / QSTAR, sizes="pooled per q"),
    oz_free_exponent_fit_xi=dict(oz_free_xi, sizes="pooled per q"),
    q_s_band=band, q_s_band_one_minus_over_qstar=[1 - band[1] / QSTAR, 1 - band[0] / QSTAR],
)
(DATA / "fit_summary.json").write_text(json.dumps(summary, indent=2) + "\n")

# ---- figure -----------------------------------------------------------------------------
fig, (a, b, c) = plt.subplots(1, 3, figsize=(7.0, 2.25), gridspec_kw=dict(wspace=0.36))
style = {("survey", 1024): ("o", "C0"), ("survey", 2048): ("s", "C1"), ("survey", 4096): ("^", "C2"),
         ("extended", 2048): ("s", "C1"), ("extended", 4096): ("^", "C2"),
         ("extended", 8192): ("D", "C3"), ("extended", 16384): ("v", "C4")}
handles = {}
for pt in rho_pts:
    marker, color = style[(pt["source"], pt["L"])]
    stable = pt["q"] >= 0.0459 - 1e-12  # still on the active branch in its window
    h = a.errorbar(pt["q"], pt["rho"], pt["sem"], fmt=marker, color=color, ms=3.3, capsize=1.0,
                   mfc=color if stable else "w", mew=0.7)
    if stable:
        handles.setdefault(pt["L"], h)
a.set(xlabel=r"$q$", ylabel=r"late-window $\rho$", xlim=(0.0409, 0.0509), ylim=(-0.01, 0.36))
a.legend([handles[L] for L in sorted(handles)], [fr"$L={L}$" for L in sorted(handles)],
         loc="lower right", bbox_to_anchor=(0.985, 0.10), handletextpad=0.2, borderpad=0.1)
a.text(0.0412, 0.075, "after decay\n(finite window)", fontsize=6, color="0.3")
a.text(0.0468, 0.262, "active branch", fontsize=6, color="0.3")

def qs_band(ax, zorder=0):
    """Range of the extrapolated divergence of chi: hatched band, to be told from the gray band of q*."""
    ax.axvspan(band[0], band[1], facecolor=BAND_FACE, edgecolor=BAND_HATCH, hatch="//////", lw=0, zorder=zorder)


def oz_points(ax, ms):
    """Ornstein-Zernike susceptibilities of the scan next to q*, one marker per lattice size."""
    out = []
    for L, marker in OZ_MARK.items():
        sub = [x for x in oz if x["L"] == L]
        qv, cv, ce = (np.array([x[k] for x in sub], float) for k in ("q", "chi", "chi_sem"))
        out.append(ax.errorbar(qv, 1e3 / cv, 1e3 * ce / cv ** 2, fmt=marker, color=OZ_COLOR, mfc="none", ms=ms, mew=0.6,
                               capsize=0.9, lw=0.6, zorder=4 if L == 8192 else 5))
    return out


h_pool = b.errorbar(qs_all, 1e3 * inv, 1e3 * inv_err, fmt="o", color="C0", ms=3.3, capsize=1.0)
qq = np.linspace(q_s, 0.0509, 50)
b.plot(qq, 1e3 * (main["slope"] * (qq - q_s)), "k-", lw=0.8)
h_oz = oz_points(b, 3.3)
qo = np.array([oz_line["q_s"], 0.04603])
b.plot(qo, 1e3 * oz_line["slope"] * (qo - oz_line["q_s"]), "--", color=OZ_COLOR, lw=0.8, zorder=3)
b.set(xlabel=r"$q$", ylabel=r"$10^3/\chi_L$, $10^3/\chi$", xlim=(0.0452, 0.0539), ylim=(0, 17))
b.legend([h_pool] + h_oz, [r"$\chi_L$", r"$\chi$, $L=8192$", r"$\chi$, $L=16384$"], loc="upper right",
         bbox_to_anchor=(0.962, 0.845), handlelength=0.9, handletextpad=0.25, borderpad=0, labelspacing=0.3, borderaxespad=0,
         fontsize=6.0)
ins = b.inset_axes([0.505, 0.115, 0.465, 0.50])
near = qs_all <= 0.04601
ins.errorbar(qs_all[near], 1e3 * inv[near], 1e3 * inv_err[near], fmt="o", color="C0", ms=2.8, capsize=1.0)
qn = np.linspace(q_s, 0.04603, 20)
ins.plot(qn, 1e3 * main["slope"] * (qn - q_s), "k-", lw=0.7)
ins.plot(qo, 1e3 * oz_line["slope"] * (qo - oz_line["q_s"]), "--", color=OZ_COLOR, lw=0.7, zorder=3)
oz_points(ins, 2.6)
ins.axvspan(QLO, QHI, color="0.85", lw=0)
qs_band(ins, zorder=1)
for m in meta:
    ins.errorbar(float(m["q"]), 1e3 / m["chi"], 1e3 * m["chi_sem"] / m["chi"] ** 2, fmt="s", color="C0", mfc="w",
                 ms=2.8, mew=0.7, capsize=1.0)
ins.set(xlim=(0.04566, 0.04603), ylim=(0, 1.25))
ins.set_xticks([0.0457, 0.0458, 0.0459, 0.0460])
ins.set_xticklabels(["0.0457", "", "0.0459", ""])
ins.set_yticks([0, 0.5, 1.0])
ins.set_yticklabels(["0", "0.5", "1"])
ins.tick_params(labelsize=6.0, length=2, pad=2)

c.axhline(0, color="0.4", lw=0.5)
c.errorbar(fr[:, 0], 1e3 * fr[:, 1], 1e3 * fr[:, 2], fmt="o", color="C0", ms=3.3, capsize=1.0)
c.set(xlabel=r"$q$", ylabel=r"front velocity $v$ ($10^{-3}$)", xlim=(0.0438, 0.0489), ylim=(-12.5, 12.5))

c.text(q_s - 0.00008, 10.3, r"$q_s$", fontsize=7, ha="right")
c.text(QHI + 0.00008, -11.3, r"$q^*$", fontsize=7, ha="left")
for ax, tag, x in ((a, "(a)", 0.04), (b, "(b)", 0.16), (c, "(c)", 0.04)):
    ax.axvspan(QLO, QHI, color="0.80", lw=0, zorder=0)
    qs_band(ax)
    ax.text(x, 0.95, tag, transform=ax.transAxes, ha="left", va="top", fontsize=8)
    ax.ticklabel_format(axis="x", style="plain")
    ax.tick_params(axis="x", labelsize=6.3)
for extension in ("pdf", "png"):       # the three panels with the inverse susceptibility: Supplemental Material
    fig.savefig(BASE / "figs" / f"fig_pretrans.{extension}",
                **({"dpi": 220} if extension == "png" else {}))

# ---- main-text figure: density, bulk trace at the reversal, front velocity ---------------
QS_MAIN, QS_ERR = 0.045940, 4e-6            # q* of the main text
import fig_bulk_traces as _bt
fig, (a, b, c) = plt.subplots(1, 3, figsize=(7.0, 2.25), gridspec_kw=dict(wspace=0.36))
handles = {}
for pt in rho_pts:
    marker, color = style[(pt["source"], pt["L"])]
    stable = pt["q"] >= 0.0459 - 1e-12
    h = a.errorbar(pt["q"], pt["rho"], pt["sem"], fmt=marker, color=color, ms=3.3, capsize=1.0, mfc=color if stable else "w", mew=0.7)
    if stable:
        handles.setdefault(pt["L"], h)
a.set(xlabel=r"$q$", ylabel=r"late-window $\rho$", xlim=(0.0409, 0.0509), ylim=(-0.01, 0.36))
a.legend([handles[L] for L in sorted(handles)], [fr"$L={L}$" for L in sorted(handles)], loc="lower right",
         bbox_to_anchor=(0.985, 0.10), handletextpad=0.2, borderpad=0.1)
a.text(0.0412, 0.075, "after decay\n(finite window)", fontsize=6, color="0.3")
a.text(0.0468, 0.262, "active branch", fontsize=6, color="0.3")
active = _bt.read_rows("bulk_active_curves.csv")
for length, color in ((8192, "C3"), (16384, "C4")):
    t, mean, low, high = _bt.grouped_curves([row for row in active if int(row["L"]) == length])
    shown = t >= 1000
    b.plot(t[shown] / 1e6, mean[shown], color=color, lw=0.95, label=rf"$L={length}$")
    b.fill_between(t[shown] / 1e6, low[shown], high[shown], color=color, alpha=0.12, lw=0)
b.set(xlabel=r"$t$ ($10^6$ steps)", ylabel=r"$\rho$ at $q=0.04594$", xlim=(0, 5), ylim=(0.280, 0.300))
b.legend(loc="upper right", fontsize=6.5)
c.axhline(0, color="0.4", lw=0.5)
c.errorbar(fr[:, 0], 1e3 * fr[:, 1], 1e3 * fr[:, 2], fmt="o", color="C0", ms=3.3, capsize=1.0)
c.set(xlabel=r"$q$", ylabel=r"front velocity $v$ ($10^{-3}$)", xlim=(0.0438, 0.0489), ylim=(-12.5, 12.5))
c.text(QS_MAIN + 0.00012, -11.3, r"$q^*$", fontsize=7, ha="left")
for ax, tag in ((a, "(a)"), (b, "(b)"), (c, "(c)")):
    ax.text(0.04, 0.95, tag, transform=ax.transAxes, ha="left", va="top", fontsize=8)
for ax in (a, c):
    ax.axvline(QS_MAIN, color="0.55", lw=0.9, zorder=0)
    ax.ticklabel_format(axis="x", style="plain")
    ax.tick_params(axis="x", labelsize=6.3)
for extension in ("pdf", "png"):
    fig.savefig(BASE / "figs" / f"fig_active_branch.{extension}", **({"dpi": 220} if extension == "png" else {}))

print(json.dumps({k: summary[k] for k in ("q_s", "q_s_fit_range_spread", "one_minus_qs_over_qstar",
                                         "free_exponent_fit")}, indent=1))
for x in oz:
    print(f"OZ   L={x['L']:5d} q={x['q']}  chi = {x['chi']:7.1f} +- {x['chi_sem']:4.1f}   xi = {x['xi']:5.2f} +- {x['xi_sem']:.2f}")
for x in oz_pool:
    print(f"OZ pooled q={x['q']}  chi = {x['chi']:7.1f} +- {x['chi_sem']:4.1f}   xi = {x['xi']:5.2f} +- {x['xi_sem']:.2f}   "
          f"wide-range fit: {main['amplitude'] / (float(x['q']) - q_s):7.1f}")
for name, f in (("1/chi line, 0.04594-0.04600, L pooled", oz_line), ("1/chi line, 0.04594-0.04600, L = 8192", oz_line_8192),
                ("1/chi line, 0.04592-0.04600, L pooled", oz_line_wide)):
    print(f"{name:40s} zero = {f['q_s']:.6f} +- {f['q_s_err']:.1e}  A = {f['amplitude']:.4f}  chi2/dof = {f['chi2']:.2f}/{f['dof']}  "
          f"1 - zero/q* = {100 * (1 - f['q_s'] / QSTAR):.3f}%")
for name, f in (("chi", oz_free), ("xi", oz_free_xi)):
    print(f"free exponent, {name:3s} 0.04592-0.04600, L pooled: q0 = {f['q0']:.6f} [{f['q0_range'][0]:.6f}, {f['q0_range'][1]:.6f}]  "
          f"x = {f['exponent']:.3f} [{f['exponent_range'][0]:.3f}, {f['exponent_range'][1]:.3f}]  chi2/dof = {f['chi2']:.2f}/{f['dof']}  "
          f"1 - q0/q* = {100 * (1 - f['q0'] / QSTAR):.3f}%")
print(f"band of the extrapolated divergence: {band[0]:.6f} to {band[1]:.6f}  ({100 * (1 - band[1] / QSTAR):.3f}% to {100 * (1 - band[0] / QSTAR):.3f}% below q*)")
for name, f in fits.items():
    print(f"{name:20s} q_s={f['q_s']:.6f} +- {f['q_s_boot_sd']:.6f}  amplitude={f['amplitude']:.4f}  chi2/dof={f['chi2']:.1f}/{f['dof']}")
for q, cval, e in zip(qs_all, chi_val, chi_err):
    print(f"chi  q={q:.6f}  {cval:8.1f} +- {e:6.1f}")
for s in slopes:
    print(f"drho/dq  {s['q_lo']:.6f}-{s['q_hi']:.6f}: {s['drho_dq']:6.1f}")
