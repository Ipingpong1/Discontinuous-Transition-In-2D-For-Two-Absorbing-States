"""Lifetime of the active phase below q* at p = alpha = 1/2.

    python3 fig_window_lifetimes.py            plot from figure_data/window_lifetimes/half_times.csv
    python3 fig_window_lifetimes.py --reduce   first rebuild that table from the run outputs

The table has one row per run: recorded half-density event (first rho < 0.145 at
t >= 1000) or right censoring at the last recorded time.  Sources: the bulk survey
of the simulation archive (campaign/v2/results/bulk/runs.csv, q <= 0.045441) and the
workstation series campaign/window_lifetimes and campaign/strengthen/window2
(q = 0.04560 ... 0.04586).  Outputs: figs/fig_window_lifetimes.{pdf,png} and
figure_data/window_lifetimes/summary.json.
"""
import csv
import json
import os
import re
import sys
from collections import defaultdict
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/dn-v3-matplotlib")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np

BASE = Path(__file__).resolve().parent
DATA = BASE / "figure_data" / "window_lifetimes"
ROOT = Path.home() / "Desktop" / "dn"
QSTAR, QS_LO, QS, QS_HI = 0.04594, 0.04567, 0.04571, 0.04578
RHO_HALF, T_MIN = 0.145, 1000

plt.rcParams.update({
    "font.family": "serif", "mathtext.fontset": "cm", "font.size": 8,
    "axes.labelsize": 8, "axes.titlesize": 8, "legend.fontsize": 6.3,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "lines.linewidth": 1.0,
    "lines.markersize": 3.5, "axes.linewidth": 0.6,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True, "legend.frameon": False,
    "savefig.bbox": "tight", "savefig.pad_inches": 0.02, "pdf.fonttype": 42,
})


def reduce():
    rows = []
    for r in csv.DictReader(open(ROOT / "campaign/v2/results/bulk/runs.csv")):
        if abs(float(r["p"]) - 0.5) < 1e-12 and r["done"] == "True" and float(r["q"]) <= 0.0455 and int(r["Lx"]) >= 512:
            rows.append(dict(series="survey", L=int(r["Lx"]), q=r["q"], seed=r["seed"],
                             event=int(r["half_event"] == "True"), time=float(r["half_time"]), T=float(r["T"]),
                             abs_m="", plateau="", onset="", late_rho="", late_chi="", end_rho=""))
    sources = [("window", ROOT / "campaign/window_lifetimes/out", r"p0\.5_a0\.5_j2_q([0-9.]+)_L(\d+)_s(\d+)\.txt"),
               ("window2", ROOT / "campaign/strengthen/window2/out", r"p0\.5_a0\.5_j2_q([0-9.]+)_L(\d+)_s(\d+)\.txt"),
               ("window3", ROOT / "campaign/strengthen/window3/out", r"p0\.5_a0\.5_j2_q([0-9.]+)_L(\d+)_s(\d+)\.txt"),
               # quench: equilibrated at q = 0.0462 for 5e4 steps, then continued at q; times are counted from the quench
               ("quench", ROOT / "campaign/strengthen/quench/out", r"quench_q([0-9.]+)_L(\d+)_s(\d+)\.txt")]
    for series, d, pattern in sources:
        for path in sorted(d.glob("*.txt")):
            m = re.match(pattern, path.name)
            if not m:
                continue
            seed, T, t0, t, rho, alive = None, None, 0.0, [], [], []
            for line in open(path):
                if line.startswith("# Lx"):
                    w = line.split()
                    T, seed = float(w[6]), w[8]
                elif line.startswith("# init"):
                    w = line.split()
                    t0 = float(w[w.index("t0") + 1])
                elif not line.startswith("#"):
                    c = line.split()
                    if len(c) == 5:
                        t.append(float(c[0])); rho.append(float(c[2])); alive.append(float(c[1]))
            t, rho, alive = np.array(t) - t0, np.array(rho), np.array(alive)
            T -= t0
            hit = np.flatnonzero((t >= T_MIN) & (rho < RHO_HALF))
            k = int(hit[0]) if len(hit) else len(t) - 1
            # plateau: mean density over [2e4, t_half / 3]; onset: last record above 93% of it
            w = (t >= 2e4) & (t <= (t[k] / 3 if len(hit) else T / 4))
            plateau = float(rho[w].mean()) if w.sum() > 5 else float("nan")
            above = np.flatnonzero((t < t[k]) & (rho > 0.93 * plateau)) if len(hit) and np.isfinite(plateau) else []
            # late-window density and chi of a run that stays above half density to T (metastable or stable state)
            late = t >= T / 2
            full = (not len(hit)) and t[-1] >= 0.999 * T
            end = t >= 0.95 * T
            rows.append(dict(series=series, L=int(m.group(2)), q=m.group(1), seed=seed,
                             event=int(len(hit) > 0), time=float(t[k]), T=T,
                             abs_m=f"{abs(2 * alive[k] - 1):.4f}" if len(hit) else "",
                             plateau=f"{plateau:.5f}", onset=f"{t[above[-1]]:.0f}" if len(above) else "",
                             late_rho=f"{np.trapezoid(rho[late], t[late]) / (t[late][-1] - t[late][0]):.5f}" if full else "",
                             late_chi=f"{int(m.group(2)) ** 2 * np.trapezoid((2 * alive[late] - 1) ** 2, t[late]) / (t[late][-1] - t[late][0]):.1f}" if full else "",
                             end_rho=f"{rho[end].mean():.5f}" if full else ""))
    DATA.mkdir(parents=True, exist_ok=True)
    with open(DATA / "half_times.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print("reduced", len(rows), "runs")


def km(times, events):
    order = np.argsort(times)
    t, e = np.asarray(times)[order], np.asarray(events)[order]
    s, xs, ys = 1.0, [0.0], [1.0]
    n = len(t)
    for i, (ti, ei) in enumerate(zip(t, e)):
        if ei:
            xs += [ti, ti]; ys += [s, s * (1 - 1 / (n - i))]
            s *= 1 - 1 / (n - i)
    xs.append(t[-1]); ys.append(s)
    return np.array(xs), np.array(ys)


def main():
    if "--reduce" in sys.argv:
        reduce()
    rows = list(csv.DictReader(open(DATA / "half_times.csv")))
    groups, quench = defaultdict(list), defaultdict(list)
    for r in rows:
        (quench if r["series"] == "quench" else groups)[(int(r["L"]), r["q"])].append((float(r["time"]), int(r["event"]), float(r["T"])))
    summary = []
    for (L, q), rs in sorted(groups.items(), key=lambda kv: (kv[0][0], float(kv[0][1]))):
        t = np.array([x[0] for x in rs]); e = np.array([x[1] for x in rs])
        n, k = len(rs), int(e.sum())
        # median of the lifetime distribution is defined when more than half of the runs decayed
        med = float(np.sort(np.where(e == 1, t, np.inf))[(n - 1) // 2 if n % 2 else n // 2 - 1: n // 2 + 1].mean()) if k > n / 2 else None
        if med is not None and not np.isfinite(med):
            med = None
        summary.append(dict(L=L, q=q, delta=1 - float(q) / QSTAR, n=n, events=k, median=med,
                            mean_events=float(t[e == 1].mean()) if k else None,
                            sem_events=float(t[e == 1].std(ddof=1) / np.sqrt(k)) if k > 1 else None,
                            # relative spread of the lifetime, defined when every run decayed
                            cv=float(t.std(ddof=1) / t.mean()) if k == n and n > 2 else None,
                            # mean with censored runs counted at their last time: a lower bound
                            mean_lower=float(t.mean()),
                            min_time=float(t.min()), max_time=float(t.max()), horizon=float(max(x[2] for x in rs))))
    # power law through the survey points (all runs decayed there)
    far = [s for s in summary if s["delta"] > 0.0100 and s["L"] == 2048 and s["events"] == s["n"]]
    ld = np.log([s["delta"] for s in far]); lt = np.log([s["mean_events"] for s in far])
    slope, icpt = np.polyfit(ld, lt, 1)
    # magnetization at the half-density event: ~0.5 for one domain, small for many domains of both signs
    mag = defaultdict(list)
    for r in rows:
        if r["abs_m"]:
            mag[(r["series"] == "quench", int(r["L"]), r["q"])].append(float(r["abs_m"]))
    for srow in summary:
        v = mag.get((False, srow["L"], srow["q"]), [])
        srow["abs_m_mean"] = float(np.mean(v)) if v else None
        srow["abs_m_sem"] = float(np.std(v, ddof=1) / np.sqrt(len(v))) if len(v) > 1 else None
        srow["abs_m_n"] = len(v)
    def stats(rs):
        t = np.array([x[0] for x in rs]); e = np.array([x[1] for x in rs])
        k = int(e.sum())
        return dict(n=len(rs), events=k, mean_events=float(t[e == 1].mean()) if k else None,
                    sem_events=float(t[e == 1].std(ddof=1) / np.sqrt(k)) if k > 1 else None,
                    min_time=float(t.min()), max_time=float(t.max()), horizon=float(max(x[2] for x in rs)))
    quench_summary = [dict(L=L, q=q, delta=1 - float(q) / QSTAR, **stats(rs),
                           abs_m_mean=float(np.mean(mag[(True, L, q)])) if mag.get((True, L, q)) else None,
                           abs_m_sem=float(np.std(mag[(True, L, q)], ddof=1) / np.sqrt(len(mag[(True, L, q)])))
                           if len(mag.get((True, L, q), [])) > 1 else None)
                      for (L, q), rs in sorted(quench.items(), key=lambda kv: (kv[0][0], float(kv[0][1])))]
    # runs that stay above half density to the horizon: late-window density and L^2 <m^2>
    late, left = defaultdict(list), defaultdict(int)
    for r in rows:
        if r.get("late_rho"):
            key = (r["series"] == "quench", int(r["L"]), r["q"])
            late[key].append((float(r["late_rho"]), float(r["late_chi"])))
            # a run has left the plateau when its density over the last 5% of the run is below 93% of the plateau
            left[key] += int(float(r["end_rho"]) < 0.93 * float(r["plateau"]))
    sem = lambda x: float(np.std(x, ddof=1) / np.sqrt(len(x))) if len(x) > 1 else None
    plateau = [dict(quench=qn, L=L, q=q, n=len(v), left_plateau=left[(qn, L, q)],
                    rho=float(np.mean([x[0] for x in v])), rho_sem=sem([x[0] for x in v]),
                    chi=float(np.mean([x[1] for x in v])), chi_sem=sem([x[1] for x in v]))
               for (qn, L, q), v in sorted(late.items(), key=lambda kv: (kv[0][0], kv[0][1], float(kv[0][2])))]
    (DATA / "summary.json").write_text(json.dumps(dict(groups=summary, quench=quench_summary, active_to_horizon=plateau,
                                       power_law=dict(exponent=float(slope), prefactor=float(np.exp(icpt)),
                                                      fitted_L=2048, fitted_delta_min=0.01)), indent=1) + "\n")

    fig, (a, b, c) = plt.subplots(1, 3, figsize=(7.0, 2.25), gridspec_kw=dict(wspace=0.36))
    style = {512: ("v", "C2"), 1024: ("o", "C0"), 2048: ("s", "C1"), 4096: ("^", "C4")}
    seen = set()
    for srow in summary:
        if srow["L"] not in style:
            continue
        marker, color = style[srow["L"]]
        lab = fr"$L={srow['L']}$" if srow["L"] not in seen else None
        if srow["events"] == srow["n"]:
            a.errorbar(srow["delta"], srow["mean_events"], srow["sem_events"], fmt=marker, color=color, ms=3.4,
                       capsize=1.2, label=lab)
            seen.add(srow["L"])
        else:       # censored group: lower bound, the Kaplan-Meier median if defined, else the horizon
            y = srow["median"] if srow["median"] is not None else srow["horizon"]
            a.plot(srow["delta"], y, marker, color=color, mfc="w", ms=3.6)
            a.annotate("", xy=(srow["delta"], y * 2.1), xytext=(srow["delta"], y * 1.1),
                       arrowprops=dict(arrowstyle="-|>", color=color, lw=0.7, mutation_scale=5))
    first = True
    for srow in quench_summary:
        if srow["events"] == srow["n"]:
            a.errorbar(srow["delta"] * 1.07, srow["mean_events"], srow["sem_events"], fmt="D", color="k", mfc="w", ms=3.0,
                       capsize=1.2, label="quench" if first else None, zorder=4)
            first = False
        else:
            a.plot(srow["delta"] * 1.07, srow["horizon"], "D", color="k", mfc="w", ms=3.0, zorder=4,
                   label="quench" if first else None)
            a.annotate("", xy=(srow["delta"] * 1.07, srow["horizon"] * 2.1), xytext=(srow["delta"] * 1.07, srow["horizon"] * 1.1),
                       arrowprops=dict(arrowstyle="-|>", color="k", lw=0.7, mutation_scale=5))
            first = False
    dd = np.geomspace(1.2e-3, 0.12, 50)
    a.plot(dd, np.exp(icpt) * dd ** slope, "k--", lw=0.8, label=fr"$\propto\delta^{{{slope:.2f}}}$")
    a.axvspan(1 - QS_HI / QSTAR, 1 - QS_LO / QSTAR, color="0.82", lw=0, zorder=0)
    a.text(1 - QS / QSTAR, 1.7e3, r"$q_s$", fontsize=7, ha="center")
    a.set(xscale="log", yscale="log", xlabel=r"$\delta=1-q/q^*$", ylabel=r"half-density time $\tau$ (steps)",
          xlim=(1.2e-3, 0.13), ylim=(1.2e3, 1.2e7))
    a.legend(loc="upper right", handletextpad=0.3, bbox_to_anchor=(1.0, 0.88))
    a.text(0.95, 0.96, "(a)", transform=a.transAxes, ha="right", va="top")

    for L in (512, 1024, 2048, 4096):
        pts = [(srow["delta"], srow["abs_m_mean"], srow["abs_m_sem"] or 0.0) for srow in summary
               if srow["L"] == L and srow["abs_m_mean"] is not None and srow["abs_m_n"] >= 3]
        if pts:
            x, y, e = zip(*sorted(pts))
            b.errorbar(x, y, e, fmt=style[L][0] + "-", color=style[L][1], ms=3.4, capsize=1.2, lw=0.6, label=fr"$L={L}$")
    b.axvspan(1 - QS_HI / QSTAR, 1 - QS_LO / QSTAR, color="0.82", lw=0, zorder=0)
    b.set(xscale="log", xlabel=r"$\delta=1-q/q^*$", ylabel=r"$\langle|m|\rangle$ at half density", ylim=(0, 0.7),
          xlim=(1.2e-3, 1.2e-2))
    b.set_xticks([2e-3, 5e-3, 1e-2])
    b.set_xticklabels(["0.002", "0.005", "0.01"])
    b.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    b.legend(loc="lower left")
    b.text(0.95, 0.96, "(b)", transform=b.transAxes, ha="right", va="top")

    qsurv = "0.04578"
    for L in (512, 1024, 2048, 4096):
        rs = groups.get((L, qsurv))
        if not rs:
            continue
        x, y = km([r[0] for r in rs], [r[1] for r in rs])
        c.plot(x / 1e6, y, color=style[L][1], label=fr"$L={L}$")
    rs = quench.get((1024, qsurv))
    if rs:
        x, y = km([r[0] for r in rs], [r[1] for r in rs])
        c.plot(x / 1e6, y, color="k", ls=":", label="quench")
    c.set(xlabel=r"$t$ ($10^6$ steps)", ylabel="fraction above half density", xlim=(0, 2.0), ylim=(-0.03, 1.03))
    c.legend(loc="upper right", title=fr"$q={qsurv}$", title_fontsize=6.5, bbox_to_anchor=(1.0, 0.88))
    c.text(0.95, 0.96, "(c)", transform=c.transAxes, ha="right", va="top")
    for ext in ("pdf", "png"):
        fig.savefig(BASE / "figs" / f"fig_window_lifetimes.{ext}", **({"dpi": 220} if ext == "png" else {}))
    print(f"power law: tau = {np.exp(icpt):.3g} * delta^{slope:.3f}")
    for s in summary:
        pred = np.exp(icpt) * s["delta"] ** slope
        print(f"L={s['L']:5d} q={s['q']:>9} delta={s['delta']:.5f} n={s['n']:2d} ev={s['events']:2d} "
              f"cv={s['cv'] if s['cv'] is None else round(s['cv'], 2)} lower={s['mean_lower']:.3g} sem={s['sem_events'] if s['sem_events'] is None else round(s['sem_events'])} mean_ev={None if s['mean_events'] is None else round(s['mean_events'])} power-law={pred:.3g} |m|={s['abs_m_mean']}")
    for s in quench_summary:
        print(f"quench L={s['L']} q={s['q']} n={s['n']} ev={s['events']} mean_ev={s['mean_events']} sem={s['sem_events']} "
              f"range={s['min_time']:.0f}-{s['max_time']:.0f} |m|={s['abs_m_mean']} +- {s['abs_m_sem']}")
    for s in plateau:
        print(f"active to horizon{' (quench)' if s['quench'] else ''}: L={s['L']} q={s['q']} n={s['n']} left={s['left_plateau']} rho={s['rho']:.5f}+-{s['rho_sem']} "
              f"chi={s['chi']:.0f}+-{s['chi_sem']}")


if __name__ == "__main__":
    main()
