"""Sixteen strip-front runs per probability at p = alpha = 1/2 (series qstar16).

    python3 qstar16_reduce.py [--out summary.json]

Lattice 2048 x 2048, band of initial width 1024, 2e6 steps, q = 0.04592, 0.04594, 0.04596.
The band width is the outer envelope of the tracker used in analyze.py (threshold 0.3 of
the interior reference at t = 1000, nine-bin smoothing).  Two velocity estimates per window:

  fitted    half the slope of the width, for runs that stay inside the tracking range
            (0.15 to 0.85 of Ly) throughout the window, as in analyze.py;
  endpoint  half the change of the width between the two ends of the window for all
            sixteen runs, a band that has disappeared counting as width 0 and a band
            that has filled the lattice as its last recorded width (about Ly).

Zeros are weighted straight-line fits through the run-averaged velocities with a
bootstrap over runs.  Writes qstar16/summary.json (or --out).
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1]))
from campaign.v2.analysis.fronts import velocity, widths  # noqa: E402
from campaign.v2.analysis.io import read_profile  # noqa: E402
import analyze  # noqa: E402

QS = ("0.04592", "0.04594", "0.04596")
RUNS = range(1, 17)
T_END = 2_000_000
WINDOWS = ((250000, 500000), (500000, 1000000), (250000, 1000000), (1000000, 2000000), (500000, 2000000))


def crossing(x, v, se):
    w = 1 / np.maximum(se, 1e-12) ** 2
    A = np.vstack([x, np.ones_like(x)]).T
    cov = np.linalg.inv(A.T @ (A * w[:, None]))
    slope, icpt = cov @ (A.T @ (w * v))
    return float(-icpt / slope), float(slope)


def zero(vals, rng, nboot=4000):
    """vals: {q: array of run velocities}.  Returns the zero, its 95% bootstrap interval and the slope."""
    qs = sorted(vals)
    x = np.array([float(q) for q in qs])
    vm = np.array([vals[q].mean() for q in qs])
    se = np.array([vals[q].std(ddof=1) / np.sqrt(len(vals[q])) for q in qs])
    x0, slope = crossing(x, vm, se)
    boots = [crossing(x, np.array([rng.choice(vals[q], len(vals[q])).mean() for q in qs]), se)[0] for _ in range(nboot)]
    lo, hi = np.percentile(boots, [2.5, 97.5])
    return dict(zero=x0, lo95=float(lo), hi95=float(hi), slope=slope, points=list(qs))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(HERE / "qstar16" / "summary.json"))
    a = ap.parse_args()
    W = {}
    for q in QS:
        for s in RUNS:
            p = HERE / "qstar16" / "out" / f"qstar_front_q{q}_L2048_s{s}.txt"
            meta, _ = analyze.read_ts(p)
            data, _ = read_profile(p.with_suffix(".prof"), meta["Ly"])
            t = np.asarray(data["t"], float)
            w = widths(t, data["iface"], meta["Lx"], 0.3, 9, reference_time=1000)
            W[(q, s)] = (t, w["envelope"], meta["Ly"])

    def width_at(q, s, tt):
        t, e, _ = W[(q, s)]
        tt = min(tt, T_END - 1)
        return 0.0 if tt > t[-1] else float(np.interp(tt, t, e))      # a run that stopped early was absorbed

    rng = np.random.default_rng(2026111404)
    sem = lambda x: float(np.std(x, ddof=1) / np.sqrt(len(x)))
    out = dict(widths={}, fates={}, windows={})
    for q in QS:
        out["widths"][q] = {}
        for tt in (250000, 500000, 1000000, 1500000, 2000000):
            ws = np.array([width_at(q, s, tt) for s in RUNS])
            out["widths"][q][str(tt)] = dict(mean=float(ws.mean()), sem=sem(ws), sd=float(ws.std(ddof=1)))
        end = np.array([width_at(q, s, T_END) for s in RUNS])
        mid = np.array([width_at(q, s, 500000) for s in RUNS])
        Ly = W[(q, 1)][2]
        out["fates"][q] = dict(disappeared=int((end == 0).sum()), filled=int((end > 0.99 * Ly).sum()),
                               narrower_than_at_5e5=int((end < mid).sum()), wider_than_at_5e5=int((end > mid).sum()),
                               widths_at_end=[round(float(x)) for x in end])
    for (t0, t1) in WINDOWS:
        fitted, endpoint, rows = {}, {}, {}
        for q in QS:
            fv, ev = [], []
            for s in RUNS:
                t, e, Ly = W[(q, s)]
                f, _ = velocity(t, e, Ly, 1.0, t0, t1)
                ok = np.isfinite(f["v"]) and f["t_start"] <= t0 * 1.05 + 1 and f["t_end"] >= t1 * 0.97
                fv.append(f["v"] if ok else np.nan)
                ev.append((width_at(q, s, t1) - width_at(q, s, t0)) / (2 * (t1 - t0)))
            fv, ev = np.array(fv), np.array(ev)
            good = fv[np.isfinite(fv)]
            fitted[q], endpoint[q] = fv, ev
            rows[q] = dict(fitted_v=float(good.mean()), fitted_sem=sem(good), fitted_n=int(len(good)),
                           fitted_negative=int((good < 0).sum()),
                           endpoint_v=float(ev.mean()), endpoint_sem=sem(ev), endpoint_negative=int((ev < 0).sum()))
        complete = {q: fitted[q] for q in QS if np.isfinite(fitted[q]).all()}
        win = dict(velocities=rows, zero_endpoint_all=zero(endpoint, rng))
        if len(complete) >= 2:
            win["zero_fitted_complete_groups"] = zero(complete, rng)
        out["windows"][f"{t0}-{t1}"] = win
        print(f"window {t0}-{t1}")
        for q in QS:
            r = rows[q]
            print(f"  q={q}: fitted {r['fitted_v']:+.2e} +- {r['fitted_sem']:.1e} (n={r['fitted_n']}, {r['fitted_negative']} negative)"
                  f"   endpoint {r['endpoint_v']:+.2e} +- {r['endpoint_sem']:.1e} ({r['endpoint_negative']} of 16 negative)")
        for k in ("zero_fitted_complete_groups", "zero_endpoint_all"):
            if k in win:
                z = win[k]
                print(f"    {k}: {z['zero']:.6f}  95% [{z['lo95']:.6f}, {z['hi95']:.6f}]  slope {z['slope']:.2f}  points {z['points']}")
    for q in QS:
        print(q, out["fates"][q], {k: f"{v['mean']:.0f}({v['sem']:.0f})" for k, v in out["widths"][q].items()})
    Path(a.out).write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
