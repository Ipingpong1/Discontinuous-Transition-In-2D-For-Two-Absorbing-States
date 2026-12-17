"""Dependence of the long-protocol estimates on the time window, for one update probability r.

    python3 long_windows.py <r> <T> <front campaigns> <bulk campaigns> [--tref 7500] [--L 1024]
                            [--qstar X] [--thresholds 0.15,0.5,0.7] [--out window_checks.json]

    python3 long_windows.py 0.5 1500000 lazy9,lazy10 lazy9,lazy12 --tref 7500 --out lazy12/window_checks.json

Fronts: zero of the run-averaged strip-front velocity (analyze.py, same tracker) in successive
windows [T/16, T/8], [T/8, T/4], [T/4, T/2], [T/2, 3T/4], [3T/4, T] and in [T/4, T], with a
bootstrap over runs; only probabilities at which every run gives a valid fit enter a zero.
The band edge is the outermost row at which the row-averaged interface density exceeds a
fraction (the threshold, 0.3 in all reductions) of its interior value at the reference time;
--thresholds repeats the zeros for other fractions (a roughening front moves an outer edge,
threshold below 1/2, outward and an inner one inward, which biases the zero in early windows).
Bulk: chi = L^2 <m^2> of the runs that reach T, averaged over the quarters Q2, Q3, Q4 of the run,
over its second half H2 (the window of the main analysis) and over the last three quarters; for
each window the straight-line fit of 1/chi at the probabilities above the reversal (5% floor on
the relative error, as in long_fit.py).  The reversal is --qstar or the zero in [T/4, T].
"""
import argparse
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import analyze  # noqa: E402
from analyze import crossing, read_ts, select, velocity, widths, read_profile  # noqa: E402
from long_fit import REL_FLOOR, line_fit  # noqa: E402


def front_zeros(campaigns, prefix, T, tref, threshold=0.3):
    wins = [(T / 16, T / 8), (T / 8, T / 4), (T / 4, T / 2), (T / 2, 3 * T / 4), (3 * T / 4, T), (T / 4, T)]
    per = {w: defaultdict(list) for w in wins}
    for q, paths in select(campaigns, prefix, "q").items():
        for p in paths:
            meta, _ = read_ts(p)
            prof = p.with_suffix(".prof")
            if not meta.get("done") or not prof.exists():
                continue
            data, _ = read_profile(prof, meta["Ly"])
            t = np.asarray(data["t"], float)
            w = widths(t, data["iface"], meta["Lx"], threshold, 9, reference_time=tref)
            for (t0, t1) in wins:
                fit, _ = velocity(t, w["envelope"], meta["Ly"], 1.0, t0, t1)
                ok = np.isfinite(fit["v"]) and fit["t_start"] <= t0 * 1.05 + 1 and fit["t_end"] >= min(t1, meta["T"]) * 0.97
                per[(t0, t1)][q].append(fit["v"] if ok else np.nan)
    rng = np.random.default_rng(20261114)
    out = []
    for (t0, t1), byq in per.items():
        pts = {q: np.array(v) for q, v in byq.items() if np.all(np.isfinite(v)) and len(v) > 1}
        row = dict(t0=t0, t1=t1, velocities={q: [float(np.nanmean(v)), float(np.nanstd(v, ddof=1) / np.sqrt(np.isfinite(v).sum()))
                                                 if np.isfinite(v).sum() > 1 else float("nan"), int(np.isfinite(v).sum()), len(v)]
                                             for q, v in ((q, np.array(v)) for q, v in byq.items())})
        if len(pts) >= 2:
            xs = np.array([float(q) for q in pts])
            vm = np.array([v.mean() for v in pts.values()])
            vs = np.array([v.std(ddof=1) / np.sqrt(len(v)) for v in pts.values()])
            x0, slope = crossing(xs, vm, vs)
            boots = [crossing(xs, np.array([rng.choice(v, len(v)).mean() for v in pts.values()]), vs)[0] for _ in range(2000)]
            lo, hi = np.percentile(boots, [16, 84])
            row.update(zero=float(x0), slope=float(slope), boot_sd=float(np.std(boots)), boot_68=[float(lo), float(hi)],
                       points=[float(x) for x in xs])
        out.append(row)
    return out


def chi_windows(campaigns, prefix, T, L, q_star):
    wins = {"Q2": (0.25, 0.5), "Q3": (0.5, 0.75), "Q4": (0.75, 1.0), "H2": (0.5, 1.0), "Q2-Q4": (0.25, 1.0)}
    groups = {q: [p for p in paths if f"_L{L}_" in p.name] for q, paths in select(campaigns, prefix, "q").items()}
    out = {}
    for name, (a, b) in wins.items():
        Q, C, E, N = [], [], [], []
        for q, paths in groups.items():
            if float(q) <= q_star or not paths:
                continue
            vals = []
            for p in paths:
                meta, ts = read_ts(p)
                t, n = ts[:, 0], ts[:, 1]
                if t[-1] < T:
                    vals = None
                    break
                vals.append(L * L * analyze.wmean(t, (2 * n - 1) ** 2, a * T, b * T))
            if not vals:
                continue
            vals = np.array(vals)
            Q.append(float(q)); C.append(vals.mean()); N.append(len(vals))
            E.append(max(vals.std(ddof=1) / np.sqrt(len(vals)), REL_FLOOR * vals.mean()))
        Q, C, E = map(np.array, (Q, C, E))
        slope, icpt, err, c2 = line_fit(Q, 1 / C, E / C ** 2)
        out[name] = dict(q_s=float(-icpt / slope), err=err, amplitude=float(1 / slope), chi2=c2, dof=int(len(Q) - 2),
                         gap_percent=float(100 * (1 + icpt / slope / q_star)),
                         points=[dict(q=float(x), chi=float(c), err=float(e), runs=int(k)) for x, c, e, k in zip(Q, C, E, N)])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("r")
    ap.add_argument("T", type=float)
    ap.add_argument("front")
    ap.add_argument("bulk")
    ap.add_argument("--tref", type=float, default=7500.0)
    ap.add_argument("--L", type=int, default=1024)
    ap.add_argument("--qstar", type=float, default=None)
    ap.add_argument("--thresholds", default="0.15,0.5,0.7")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    fz = front_zeros(a.front, f"long_front_r{a.r}_", a.T, a.tref)
    r = float(a.r)
    print(f"r = {a.r}: front zero by window (physical time)")
    for row in fz:
        v = "  ".join(f"{q}:{x[0]:+.2e}({x[1]:.0e},{x[2]}/{x[3]})" for q, x in row["velocities"].items())
        z = f"{row['zero']:.6f} +- {row['boot_sd']:.6f}  68% [{row['boot_68'][0]:.6f}, {row['boot_68'][1]:.6f}]" if "zero" in row else "   -"
        print(f"  rt {r * row['t0']:9.0f}-{r * row['t1']:9.0f}  zero {z}\n        {v}")
    by_thr = {}
    for thr in [float(x) for x in a.thresholds.split(",") if x]:
        rows = front_zeros(a.front, f"long_front_r{a.r}_", a.T, a.tref, threshold=thr)
        by_thr[f"{thr:g}"] = [dict(t0=w["t0"], t1=w["t1"], **({k: w[k] for k in ("zero", "boot_sd", "points")} if "zero" in w else {}))
                              for w in rows]
        print(f"  threshold {thr:g}: " + "  ".join(f"{w['zero']:.6f}({1e6 * w['boot_sd']:.0f})" if "zero" in w else "-" for w in rows))
    q_star = a.qstar if a.qstar is not None else fz[-1].get("zero")
    cw = chi_windows(a.bulk, f"long_bulk_r{a.r}_", a.T, a.L, q_star)
    print(f"Curie-Weiss fit above q* = {q_star:.6f} by averaging window")
    for name, f in cw.items():
        low = " ".join(f"{p['chi']:.0f}" for p in f["points"][:4])
        print(f"  {name:6s} q_s = {f['q_s']:.6f}({f['err']:.1e})  A = {f['amplitude']:.3f}  chi2 = {f['chi2']:.1f}/{f['dof']}  "
              f"gap = {f['gap_percent']:.2f}%   chi at the lowest four: {low}")
    if a.out:
        Path(a.out).write_text(json.dumps(dict(r=r, T=a.T, q_star=q_star, front_zero_by_window=fz, front_zero_by_threshold=by_thr,
                                               curie_weiss_by_window=cw),
                                          indent=1) + "\n")


if __name__ == "__main__":
    main()
