"""Reduced synchrony at p = alpha = 1/2: each site is updated with probability r per step.

    python3 fig_lazy.py --copy     copy reduced tables from the campaign directory, then plot
    python3 fig_lazy.py            plot from figure_data/lazy

Long protocol (physical time 7.5e5; campaign/strengthen/analyze.py, long_fit.py and
long_windows.py): strip-front velocities per time window with their zero q*, late-window
interface density and chi = L^2 <m^2> from random starts at L = 1024 with the straight-line
fit of 1/chi above the reversal (q_s), and the dependence of both on the time window.
Survey (series lazy to lazy6, fronts fitted over physical time 2e4-5e4): position of the
reversal over the whole range of r, from the zero with the band edge at half of the interior
density (campaign/strengthen/lazy_reduce.sh writes the tables for edges 0.3, 0.5 and 0.7).
The script adds the values of
the parallel rule (r = 1) from figure_data/active_branch and writes
figure_data/lazy/summary.json and figs/fig_lazy.{pdf,png}.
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
import matplotlib.ticker
import numpy as np

BASE = Path(__file__).resolve().parent
DATA = BASE / "figure_data" / "lazy"
SRC = Path.home() / "Desktop" / "dn" / "campaign" / "strengthen"
# r: (directory holding the reduced tables, physical front window, fit range in q for the front zero)
RS = {"1": ("lazy6", (20000, 50000), (0.0452, 0.0468)),
      "0.9": ("lazy6", (20000, 50000), (0.0441, 0.0457)),
      "0.75": ("lazy5", (20000, 50000), (0.0428, 0.0444)),
      "0.6": ("lazy6", (20000, 50000), (0.0413, 0.0429)),
      "0.5": ("lazy4", (20000, 50000), (0.0408, 0.0420)),
      "0.25": ("lazy4", (20000, 50000), (0.0391, 0.0403)),
      "0.125": ("lazy3", (20000, 50000), (0.0384, 0.0396)),
      "0.0625": ("lazy2", (20000, 50000), (0.0380, 0.0396))}
# long-run values of the synchronous rule (Sec. IV), for reference
SYNC = dict(r=1.0, q_star=0.04594, q_star_err=0.00002, q_s=0.04571, q_s_lo=0.04567, q_s_hi=0.04576,
            rho_star=0.2866)
REL_FLOOR = 0.05      # minimum relative error of chi used as a fit weight (eight runs per point)
# long protocol (physical time 7.5e5): r -> reduced tables in the campaign directory
LONG = {"0.75": dict(front="lazy8/front_long_front_r0.75.csv", bulk="lazy8/bulk_long_bulk_r0.75.csv",
                     summary="lazy8/summary.json", windows="lazy8/window_checks.json"),
        "0.5": dict(front="lazy10/front_long_front_r0.5.csv", bulk="lazy12/bulk_long_bulk_r0.5_q.csv",
                    summary="lazy12/summary.json", windows="lazy12/window_checks.json"),
        "0.25": dict(front="lazy15/front_long_front_r0.25.csv", bulk="lazy14/bulk_long_bulk_r0.25_q.csv",
                     summary="lazy15/summary.json", windows="lazy15/window_checks.json")}
LONG_FILES = dict(front="front_long_r{r}.csv", bulk="bulk_long_r{r}.csv", summary="long_r{r}.json", windows="windows_long_r{r}.json")
LABEL = {"1": "1", "0.9": "0.9", "0.75": "3/4", "0.6": "0.6", "0.5": "1/2", "0.25": "1/4", "0.125": "1/8", "0.0625": "1/16"}
HALF = "0.5"       # update probability for which panel (a) also shows the zeros at a band-edge threshold of 0.5
COLOR = {"1": "k", "0.9": "C5", "0.75": "C4", "0.6": "C9", "0.5": "C0", "0.25": "C2", "0.125": "C3", "0.0625": "C1"}

plt.rcParams.update({
    "font.family": "serif", "mathtext.fontset": "cm", "font.size": 8,
    "axes.labelsize": 8, "axes.titlesize": 8, "legend.fontsize": 6.3,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "lines.linewidth": 1.0,
    "lines.markersize": 3.5, "axes.linewidth": 0.6,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True, "legend.frameon": False,
    "savefig.bbox": "tight", "savefig.pad_inches": 0.02, "pdf.fonttype": 42,
})


def line_fit(x, y, s):
    x, y, s = map(np.asarray, (x, y, s))
    w = 1 / s ** 2
    A = np.vstack([x, np.ones_like(x)]).T
    cov = np.linalg.inv(A.T @ (A * w[:, None]))
    slope, icpt = cov @ (A.T @ (w * y))
    J = np.array([icpt / slope ** 2, -1 / slope])
    return slope, icpt, float(np.sqrt(J @ cov @ J)), float(np.sum(w * (y - slope * x - icpt) ** 2))


EDGES = {"0.3": "", "0.5": "_thr0.5", "0.7": "_thr0.7"}   # band edge as a fraction of the interior density -> table suffix
SURVEY_EDGE = "0.5"                                       # edge used for the survey value of the reversal


def load(r, suffix=""):
    f = DATA / f"front_r{r}{suffix}.csv"
    b = DATA / f"bulk_r{r}.csv"
    return (list(csv.DictReader(open(f))) if f.exists() else []), (list(csv.DictReader(open(b))) if b.exists() else [])


def analyse(r):
    """Survey (short windows) at update probability r.

    Front zero for band edges at 0.3, 0.5 and 0.7 of the interior density.  An edge below one half moves outward
    while the front profile broadens and one above it inward, so the zero in a short window depends on the edge;
    the survey value q_star is the zero at one half, with an error that covers the fit, the two halves of the
    window and half the difference between the zeros at 0.3 and 0.7.
    """
    front, bulk = load(r)
    rr = float(r)
    out = dict(r=rr)
    _, (p0, p1), (qlo, qhi) = RS[r]
    mid = (p0 + p1) / 2
    key = f"{p0:.0f}-{p1:.0f}"
    by_edge = {}
    for edge, suffix in EDGES.items():
        rows = load(r, suffix)[0]
        zeros = {}
        for (a, b) in ((p0, p1), (p0, mid), (mid, p1)):
            t0, t1 = a / rr, b / rr
            pts = [(float(x["param"]), float(x["v"]), float(x["sem"])) for x in rows
                   if x["param"] != "zero" and abs(float(x["t0"]) - t0) < 1 and abs(float(x["t1"]) - t1) < 1
                   and x["n"] == x["n_total"] and int(x["n"]) > 1 and qlo - 1e-9 <= float(x["param"]) <= qhi + 1e-9]
            if len(pts) >= 3:
                q, v, s = zip(*pts)
                slope, icpt, err, c2 = line_fit(q, v, s)
                zeros[f"{a:.0f}-{b:.0f}"] = dict(q_star=-icpt / slope, err=err, slope_per_physical_time=slope / rr,
                                                 chi2=c2, dof=len(pts) - 2, points=pts)
        by_edge[edge] = zeros
    out["front_zeros"] = by_edge["0.3"]
    out["front_zeros_by_edge"] = by_edge
    if key in by_edge["0.3"]:
        vals = [z["q_star"] for z in by_edge["0.3"].values()]
        out.update(q_star_edge03=by_edge["0.3"][key]["q_star"],
                   q_star_edge03_err=max(by_edge["0.3"][key]["err"], (max(vals) - min(vals)) / 2))
    if key in by_edge[SURVEY_EDGE]:
        z = by_edge[SURVEY_EDGE]
        vals = [x["q_star"] for x in z.values()]
        ends = [by_edge[e][key]["q_star"] for e in ("0.3", "0.7") if key in by_edge[e]]
        out.update(q_star=z[key]["q_star"],
                   q_star_err=max(z[key]["err"], (max(vals) - min(vals)) / 2, (max(ends) - min(ends)) / 2 if len(ends) == 2 else 0.0))
    stat = [(float(x["param"]), float(x["rho"]), float(x["rho_sem"]), float(x["chi"]), float(x["chi_sem"]),
             float(x["drift"]), float(x["drift_sem"])) for x in bulk if x["alive"] == x["n"] and int(x["n"]) >= 4]
    out["active_points"] = stat
    out["decaying_points"] = [(float(x["param"]), int(x["n"]), int(x["alive"]), int(x["events"])) for x in bulk
                              if x["alive"] != x["n"]]
    # Curie-Weiss fit of the points on the advancing side of the front reversal, q > q*(r)
    fitpts = [s for s in stat if "q_star" not in out or s[0] > out["q_star"]]
    out["below_reversal"] = [s for s in stat if s not in fitpts]
    if len(fitpts) >= 4:
        q = np.array([s[0] for s in fitpts]); chi = np.array([s[3] for s in fitpts])
        ce = np.maximum(np.array([s[4] for s in fitpts]), REL_FLOOR * chi)
        fits = {}
        for name, mask in (("all", np.ones(len(q), bool)), ("without lowest", q > q.min()), ("without highest", q < q.max())):
            slope, icpt, err, c2 = line_fit(q[mask], 1 / chi[mask], ce[mask] / chi[mask] ** 2)
            fits[name] = dict(q_s=-icpt / slope, err=err, amplitude=1 / slope, chi2=c2, dof=int(mask.sum() - 2))
        out["curie_weiss"] = fits
        vals = [f["q_s"] for f in fits.values()]
        out.update(q_s=fits["all"]["q_s"], q_s_err=max(fits["all"]["err"], (max(vals) - min(vals)) / 2))
        if "q_star" in out:
            out["chi_at_q_star"] = fits["all"]["amplitude"] / (out["q_star"] - out["q_s"]) if out["q_star"] > out["q_s"] else float("inf")
            near = sorted(fitpts, key=lambda s: abs(s[0] - out["q_star"]))[:3]
            sl, ic, _, _ = line_fit([s[0] for s in near], [s[1] for s in near], [max(s[2], 1e-4) for s in near])
            out["rho_at_q_star"] = sl * out["q_star"] + ic        # linear extrapolation of the branch to q*
            out["lowest_active"] = dict(q=min(stat)[0], rho=min(stat)[1], rho_sem=min(stat)[2], chi=min(stat)[3])
    return out


TRACES = [  # label, r, q, glob of run outputs (L = 1024, eight runs each)
    ("1", 1.0, "0.04578", "window_lifetimes/out/p0.5_a0.5_j2_q0.04578_L1024_s*.txt"),
    ("0.125", 0.125, "0.0388", "strengthen/lazy3/out/lazy_bulk_r0.125_q0.0388_L1024_s*.txt"),
]


def copy_traces():
    """Per-run interface density on a common logarithmic grid of physical time r t."""
    grid = np.geomspace(100.0, 2.0e6, 130)
    with open(DATA / "traces.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["r", "q", "run", "physical_time", "rho"])
        for label, r, q, pattern in TRACES:
            for k, path in enumerate(sorted((SRC.parent).glob(pattern)), 1):
                t, rho = [], []
                for line in open(path):
                    c = line.split()
                    if not line.startswith("#") and len(c) == 5:
                        t.append(float(c[0]) * r); rho.append(float(c[2]))
                t, rho = np.array(t), np.array(rho)
                for g in grid:
                    if g <= t[-1]:
                        w.writerow([label, q, k, f"{g:.1f}", f"{np.interp(g, t, rho):.5f}"])


STATIONARITY = [  # r, lower q, upper q of the longer runs near the reversal (series lazy7)
    ("0.9", "0.04483", "0.04495"), ("0.75", "0.04345", "0.04362"),
    ("0.6", "0.04197", "0.04218"), ("0.5", "0.04128", "0.04134")]
WINDOWS = [(2e4, 5e4), (5e4, 1e5), (1e5, 2e5), (2e5, 3.5e5), (3.5e5, 5e5)]  # physical time


def copy_stationarity():
    """Longer runs near q*(r): density and L^2<m^2> in successive windows of physical time.

    A run counts as decayed when its interface density falls below half its value at
    physical time 1000; window means use the runs that have not decayed before the
    end of the window.
    """
    def wmean(t, y, lo, hi):
        m = (t >= lo) & (t <= hi)
        return float(np.trapezoid(y[m], t[m]) / (t[m][-1] - t[m][0]))

    def sem(x):
        return float(np.std(x, ddof=1) / np.sqrt(len(x))) if len(x) > 1 else float("nan")

    with open(DATA / "stationarity.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["r", "q", "L", "runs", "decayed", "half_density_times", "window_lo", "window_hi",
                    "runs_in_window", "rho", "rho_sem", "chi", "chi_sem"])
        for r, *qs in STATIONARITY:
            for q in qs:
                for L in (1024, 2048):
                    paths = sorted((SRC / "lazy7" / "out").glob(f"lazy_star_r{r}_q{q}_L{L}_s*.txt"))
                    if not paths:
                        continue
                    runs, taus = [], []
                    for path in paths:
                        a = np.array([[float(x) for x in line.split()] for line in open(path)
                                      if not line.startswith("#") and len(line.split()) == 5])
                        t, n, rho = a[:, 0] * float(r), a[:, 1], a[:, 2]
                        hit = np.flatnonzero((t >= 1000) & (rho < 0.5 * np.interp(1000.0, t, rho)))
                        tau = float(t[hit[0]]) if len(hit) else float("inf")
                        if np.isfinite(tau):
                            taus.append(tau)
                        runs.append((t, n, rho, tau))
                    for lo, hi in WINDOWS:
                        ok = [(t, n, rho) for t, n, rho, tau in runs if tau > hi]
                        R = [wmean(t, rho, lo, hi) for t, n, rho in ok]
                        C = [L * L * wmean(t, (2 * n - 1) ** 2, lo, hi) for t, n, rho in ok]
                        w.writerow([r, q, L, len(runs), len(taus), ";".join(f"{x:.0f}" for x in sorted(taus)),
                                    f"{lo:.0f}", f"{hi:.0f}", len(ok)] +
                                   ([f"{np.mean(R):.5f}", f"{sem(R):.5f}", f"{np.mean(C):.1f}", f"{sem(C):.1f}"]
                                    if ok else ["", "", "", ""]))


def main():
    if "--copy" in sys.argv:
        DATA.mkdir(parents=True, exist_ok=True)
        copy_traces()
        copy_stationarity()
        for r, (d, _, _) in RS.items():
            for kind in ("front", "bulk"):
                src = SRC / d / f"{kind}_lazy_{kind}_r{r}.csv"
                if src.exists():
                    shutil.copy(src, DATA / f"{kind}_r{r}.csv")
            for suffix in EDGES.values():
                src = SRC / d / f"front_lazy_front_r{r}{suffix}.csv"
                if suffix and src.exists():
                    shutil.copy(src, DATA / f"front_r{r}{suffix}.csv")
        for r, files in LONG.items():
            for kind, rel in files.items():
                if (SRC / rel).exists():
                    shutil.copy(SRC / rel, DATA / LONG_FILES[kind].format(r=r))
    res = {r: analyse(r) for r in RS}
    long_res = {}
    for r in LONG:
        f = DATA / LONG_FILES["summary"].format(r=r)
        if not f.exists():
            continue
        o = json.loads(f.read_text())
        wf = DATA / LONG_FILES["windows"].format(r=r)
        win = json.loads(wf.read_text()) if wf.exists() else {}
        T = max(float(k.split("-")[1]) for k in o["q_star_by_window"])
        full = [z for k, z in o["q_star_by_window"].items() if float(k.split("-")[1]) - float(k.split("-")[0]) > 0.7 * T][0]
        halves = [z[0] for k, z in o["q_star_by_window"].items() if float(k.split("-")[1]) - float(k.split("-")[0]) < 0.7 * T]
        fits = o["curie_weiss"]
        main_fit = fits["all points above the reversal"]
        qs_vals = [x["q_s"] for x in fits.values()]
        cw = win.get("curie_weiss_by_window", {})
        halves_qs = [cw[k]["q_s"] for k in ("Q3", "Q4") if k in cw]
        fe = o["free_exponent_fit"]
        q_star = o["q_star"]
        # reversal: bootstrap error of the zero in the whole window, half the difference of its two halves,
        # or half the range over band edges from 0.15 to 0.7 of the interior density
        edges = [rows[-1]["zero"] for rows in win.get("front_zero_by_threshold", {}).values() if "zero" in rows[-1]] + [q_star]
        q_star_err = max(full[1], (max(halves) - min(halves)) / 2 if halves else 0.0, (max(edges) - min(edges)) / 2)
        # divergence: fit error, spread over the choice of fitted points, half the difference of the two quarters
        q_s_err = max(main_fit["err"], (max(qs_vals) - min(qs_vals)) / 2,
                      (max(halves_qs) - min(halves_qs)) / 2 if halves_qs else 0.0)
        long_res[r] = dict(r=float(r), q_star=q_star, q_star_err=q_star_err, q_star_by_window=o["q_star_by_window"],
                           q_s=o["q_s"], q_s_err=q_s_err, q_s_range=o["q_s_range"], q_s_quarters=halves_qs,
                           amplitude=main_fit["amplitude"],
                           chi2=main_fit["chi2"], dof=main_fit["dof"], gap=1 - o["q_s"] / q_star,
                           gap_err=float(np.hypot(q_star_err, q_s_err) / q_star), chi_at_q_star=o["chi_fit_at_q_star"],
                           free_exponent=dict(gamma=fe["gamma"], gamma_range=fe["gamma_range"], q0=fe["q0"], q0_range=fe["q0_range"],
                                              gap=1 - fe["q0"] / q_star,
                                              gap_range=[1 - fe["q0_range"][1] / q_star, 1 - fe["q0_range"][0] / q_star]),
                           front_zero_by_window=[dict(rt0=float(r) * w["t0"], rt1=float(r) * w["t1"], zero=w["zero"], boot_sd=w["boot_sd"],
                                                      points=len(w["points"]))
                                                 for w in win.get("front_zero_by_window", [])[:-1] if "zero" in w],
                           front_zero_by_threshold={thr: [dict(rt0=float(r) * w["t0"], rt1=float(r) * w["t1"], zero=w["zero"],
                                                               boot_sd=w["boot_sd"]) for w in rows[:-1] if "zero" in w]
                                                    for thr, rows in win.get("front_zero_by_threshold", {}).items()},
                           q_star_by_threshold={thr: rows[-1]["zero"] for thr, rows in win.get("front_zero_by_threshold", {}).items()
                                                if "zero" in rows[-1]})
    (DATA / "summary.json").write_text(json.dumps(dict(synchronous_long_runs=SYNC, by_r=res, long_protocol=long_res),
                                                  indent=1, default=float) + "\n")
    print(f"{'r':>7} {'q*':>9} {'err':>8} {'q_s':>9} {'err':>8} {'1-q_s/q*':>9} {'+-':>7} {'rho(q*)':>8}  lowest active point")
    for r, o in res.items():
        if "q_star" not in o:
            continue
        qs = o.get("q_s", float("nan")); qe = o.get("q_s_err", float("nan"))
        gap = 1 - qs / o["q_star"]; ge = np.hypot(qe, o["q_star_err"]) / o["q_star"]
        o["gap"], o["gap_err"] = gap, ge
        low = o.get("lowest_active", {})
        print(f"{o['r']:7.4f} {o['q_star']:9.5f} {o['q_star_err']:8.5f} {qs:9.5f} {qe:8.5f} {gap:9.4f} {ge:7.4f} "
              f"{o.get('rho_at_q_star', float('nan')):8.3f}  {low.get('q', float('nan')):.4f} {low.get('rho', float('nan')):.4f}"
              f"  chi(q*)={o.get('chi_at_q_star', float('nan')):.0f}  chi2/dof={o['curie_weiss']['all']['chi2']:.1f}/{o['curie_weiss']['all']['dof']}"
              if 'curie_weiss' in o else '')

    for r, o in long_res.items():
        fe = o["free_exponent"]
        print(f"long {o['r']:.4f} q*={o['q_star']:.5f}({o['q_star_err']:.5f}) q_s={o['q_s']:.5f}({o['q_s_err']:.5f}) A={o['amplitude']:.3f} "
              f"gap={100 * o['gap']:.2f}({100 * o['gap_err']:.2f})%  chi2={o['chi2']:.1f}/{o['dof']}  chi(q*)={o['chi_at_q_star']:.0f}  "
              f"free exponent {fe['gamma']:.2f}, gap {100 * fe['gap']:.2f}% [{100 * fe['gap_range'][0]:.2f}, {100 * fe['gap_range'][1]:.2f}]")

    act = json.loads((BASE / "figure_data" / "active_branch" / "fit_summary.json").read_text())
    f1 = act["curie_weiss_fits"]["all q >= 0.04592"]
    series = {"1": dict(q_star=SYNC["q_star"], q_s=f1["q_s"], amplitude=f1["amplitude"],
                        q=np.array([x["q"] for x in act["chi_points"]]), chi=np.array([x["chi"] for x in act["chi_points"]]),
                        chie=np.array([x["boot_sd"] for x in act["chi_points"]]),
                        rho=np.array([x["rho"] for x in act["density_branch"]]), rhoe=None, alive=None)}
    for r, o in long_res.items():
        rows = [x for x in csv.DictReader(open(DATA / LONG_FILES["bulk"].format(r=r))) if x["alive"] == x["n"]]
        series[r] = dict(q_star=o["q_star"], q_s=o["q_s"], amplitude=o["amplitude"],
                         q=np.array([float(x["param"]) for x in rows]), chi=np.array([float(x["chi"]) for x in rows]),
                         chie=np.array([float(x["chi_sem"]) for x in rows]), rho=np.array([float(x["rho"]) for x in rows]),
                         rhoe=np.array([float(x["rho_sem"]) for x in rows]))
    fig, (a, b, c, d) = plt.subplots(1, 4, figsize=(7.0, 1.95), gridspec_kw=dict(wspace=0.52))
    # (a) zero of the front velocity against the fit window
    # parallel rule: short windows of the control series and the two windows of the 16-run series (Appendix)
    q16 = json.loads((BASE / "figure_data" / "qstar16" / "summary.json").read_text())["windows"]
    w16 = [(float(k.split("-")[0]), float(k.split("-")[1]), z["zero_fitted_complete_groups"])
           for k, z in q16.items() if k in ("250000-500000", "500000-1000000")]
    a.errorbar([np.sqrt(t0 * t1) for t0, t1, _ in w16], [100 * (z["zero"] / SYNC["q_star"] - 1) for _, _, z in w16],
               [100 * (z["hi95"] - z["lo95"]) / 3.92 / SYNC["q_star"] for _, _, z in w16],
               fmt="o-", color="k", ms=2.6, capsize=0.9, lw=0.5, label="$1$")
    a.errorbar([np.sqrt(2e4 * 5e4)], [100 * (res["1"]["q_star_edge03"] / SYNC["q_star"] - 1)],
               [100 * res["1"]["q_star_edge03_err"] / SYNC["q_star"]], fmt="o", color="k", mfc="w", ms=2.6, capsize=0.9, lw=0.5, mew=0.5)
    for r, o in long_res.items():
        w = [z for z in o["front_zero_by_window"] if z["boot_sd"] < 2e-4]
        if w:
            x = np.array([np.sqrt(z["rt0"] * z["rt1"]) for z in w])
            a.errorbar(x, [100 * (z["zero"] / o["q_star"] - 1) for z in w], [100 * z["boot_sd"] / o["q_star"] for z in w],
                       fmt="o-", color=COLOR[r], ms=2.6, capsize=0.9, lw=0.5, label=f"${LABEL[r]}$")
        if "q_star_edge03" in res[r]:
            a.errorbar([np.sqrt(2e4 * 5e4)], [100 * (res[r]["q_star_edge03"] / o["q_star"] - 1)],
                       [100 * res[r]["q_star_edge03_err"] / o["q_star"]], fmt="o", color=COLOR[r], mfc="w", ms=2.6, capsize=0.9,
                       lw=0.5, mew=0.5)
        zs = res[r]["front_zeros_by_edge"]["0.5"].get("20000-50000") if r == HALF else None
        if zs:
            a.errorbar([np.sqrt(2e4 * 5e4) * 1.07], [100 * (zs["q_star"] / o["q_star"] - 1)], [100 * zs["err"] / o["q_star"]],
                       fmt="^", color=COLOR[r], mfc="w", ms=2.6, capsize=0.9, lw=0.5, mew=0.5)
        # the same zeros with the band edge at half of the interior density (r = 1/2 only, for clarity)
        w = [z for z in o["front_zero_by_threshold"].get("0.5", []) if z["boot_sd"] < 2e-4] if r == HALF else []
        if w:
            a.errorbar([np.sqrt(z["rt0"] * z["rt1"]) * 1.07 for z in w], [100 * (z["zero"] / o["q_star"] - 1) for z in w],
                       [100 * z["boot_sd"] / o["q_star"] for z in w], fmt="^--", color=COLOR[r], mfc="w", ms=2.6, capsize=0.9,
                       lw=0.5, mew=0.5)
    a.axhline(0, color="0.5", lw=0.5, zorder=0)
    a.set(xscale="log", xlabel=r"fit window, physical time $rt$", ylabel=r"front zero$/q^*(r)-1$ (%)", xlim=(1.5e4, 1.2e6),
          ylim=(-0.62, 0.3))
    a.legend(loc="lower right", handlelength=1.2, borderpad=0.1, labelspacing=0.2, title="$r$", title_fontsize=6.3)
    # (b) inverse magnetic second moment and (c) density against the distance from the reversal
    for r, o in series.items():
        col = COLOR[r]
        x = 100 * (o["q"] / o["q_star"] - 1)
        above = o["q"] > o["q_star"] - 1e-9 if r == "1" else o["q"] > o["q_star"]
        b.errorbar(x[above], 1e3 / o["chi"][above], 1e3 * o["chie"][above] / o["chi"][above] ** 2, fmt="o", color=col, ms=2.4,
                   capsize=0.8, lw=0.5, label=f"${LABEL[r]}$")
        if (~above).any():
            b.plot(x[~above], 1e3 / o["chi"][~above], "o", color=col, mfc="w", ms=2.4, mew=0.5)
        xx = np.linspace(o["q_s"], o["q"].max(), 20)
        b.plot(100 * (xx / o["q_star"] - 1), 1e3 * (xx - o["q_s"]) / o["amplitude"], "-", color=col, lw=0.5)
        keep = above & (x < 5.2)
        c.errorbar(x[keep], o["rho"][keep], None if o["rhoe"] is None else o["rhoe"][keep], fmt="o-", color=col, ms=2.4,
                   capsize=0.8, lw=0.5)
        if (~above).any():
            c.plot(x[~above], o["rho"][~above], "o", color=col, mfc="w", ms=2.4, mew=0.5)
        if keep.any():
            c.text(5.45, float(np.interp(5.0, x[above], o["rho"][above])) + 0.001, f"${LABEL[r]}$", color=col, fontsize=5.6,
                   va="center", ha="left")
    for ax in (b, c):
        ax.axvline(0, color="0.5", lw=0.5, zorder=0)
    b.set(xlabel=r"$q/q^*(r)-1$ (%)", ylabel=r"$10^3/\chi_L$", ylim=(0, 2.4), xlim=(-0.7, 2.6))
    c.set(xlabel=r"$q/q^*(r)-1$ (%)", ylabel=r"late-window $\rho$", ylim=(0.17, 0.349), xlim=(-0.8, 6.6))
    c.yaxis.set_major_locator(matplotlib.ticker.MultipleLocator(0.05))
    c.text(5.45, 0.340, "$r$", fontsize=6.3, va="center", ha="left")
    # (d) separation of the extrapolated divergence from the reversal
    d.axhline(0, color="0.4", lw=0.5)
    d.errorbar([1.0], [100 * (1 - SYNC["q_s"] / SYNC["q_star"])], [10.0 * 1.0e-2], fmt="s", color="k", ms=3.3, capsize=1.3)
    d.plot([1.03], [100 * (1 - act["free_exponent_fit"]["q0"] / SYNC["q_star"])], "o", color="k", mfc="w", ms=3.0, mew=0.5)
    for r, o in long_res.items():
        fe = o["free_exponent"]
        d.errorbar([o["r"]], [100 * o["gap"]], [100 * o["gap_err"]], fmt="s", color=COLOR[r], ms=3.3, capsize=1.3)
        d.errorbar([o["r"] + 0.03], [100 * fe["gap"]], [[100 * (fe["gap"] - fe["gap_range"][0])], [100 * (fe["gap_range"][1] - fe["gap"])]],
                   fmt="o", color=COLOR[r], mfc="w", ms=3.0, mew=0.5, capsize=1.0, lw=0.5)
    d.set(xlabel=r"update probability $r$", ylabel=r"$1-q_s/q^*$ (%)", xlim=(0, 1.09), ylim=(-0.15, 0.75))
    for ax, tag in ((a, "(a)"), (b, "(b)"), (c, "(c)"), (d, "(d)")):
        ax.text(0.05, 0.975, tag, transform=ax.transAxes, ha="left", va="top")
    for ax in (a, b, c, d):
        ax.tick_params(labelsize=6.3)
        ax.xaxis.label.set_size(7.2); ax.yaxis.label.set_size(7.2)
    for ext in ("pdf", "png"):
        fig.savefig(BASE / "figs" / f"fig_lazy.{ext}", **({"dpi": 220} if ext == "png" else {}))


if __name__ == "__main__":
    main()
