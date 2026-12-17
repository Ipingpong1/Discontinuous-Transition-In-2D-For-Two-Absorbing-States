"""Reductions for the local strengthening campaigns.

    python3 analyze.py bulk  <campaign> <prefix> <key>
    python3 analyze.py front <campaign> <prefix> <key> --windows 100000:250000,250000:500000

<prefix> selects runs by file-name prefix (e.g. eta_bulk, lazy_front_r0.125) and
<key> is the letter that precedes the scanned parameter in the file name
(e for eta, q for the minority-flip probability).

Bulk: late-window (t >= T/2) interface density and chi = Lx Ly <m^2> for runs that
reached T; first recorded half-density event (rho below half the run's own value
at t = 1000... see HALF) for the others.
Front: outer-envelope tracker of campaign/v2/analysis/fronts.py (threshold 0.3 of
the interior reference at t_ref, nine-bin smoothing), velocity = half the slope of
the band width in each window; zero of the run-averaged velocity by a weighted
straight-line fit, with a bootstrap over runs.
"""
import argparse
import csv
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from campaign.v2.analysis.fronts import velocity, widths  # noqa: E402
from campaign.v2.analysis.io import read_profile  # noqa: E402


def read_ts(path):
    meta = dict(done=False, absorbed=False)
    rows = []
    for line in open(path):
        if line.startswith("#"):
            w = line.split()
            if line.startswith("# Lx"):
                meta.update(Lx=int(w[2]), Ly=int(w[4]), T=int(w[6]), seed=int(w[8]))
            elif line.startswith("# done"):
                meta.update(done=True, absorbed=bool(int(w[w.index("absorbed") + 1])))
            continue
        c = line.split()
        if len(c) == 5:
            rows.append([float(x) for x in c])
    return meta, np.array(rows)


def param(name, key):
    m = re.search(r"_" + key + r"([0-9.]+)_", name)
    return m.group(1) if m else None


def select(campaign, prefix, key):
    groups = defaultdict(list)
    for c in campaign.split(","):          # several campaign directories may be pooled: "lazy,lazy2"
        for path in sorted((HERE / c / "out").glob(prefix + "*.txt")):
            v = param(path.name, key)
            if v is not None:
                groups[v].append(path)
    return dict(sorted(groups.items(), key=lambda kv: float(kv[0])))


def wmean(t, y, lo, hi):
    """Time-weighted mean of a recorded series over [lo, hi] (trapezoid)."""
    m = (t >= lo) & (t <= hi)
    tt, yy = t[m], y[m]
    if len(tt) < 2:
        return float("nan")
    return float(np.trapezoid(yy, tt) / (tt[-1] - tt[0]))


def bulk(a):
    out = []
    print(f"{a.key:>9} {'n':>3} {'alive':>5} {'events':>6} {'rho':>9} {'sem':>8} {'chi':>9} {'sem':>8} "
          f"{'drift':>10} {'half-times'}")
    for v, paths in select(a.campaign, a.prefix, a.key).items():
        rho, chi, drift, events, alive = [], [], [], [], 0
        for p in paths:
            meta, ts = read_ts(p)
            if len(ts) < 10:
                continue
            t, n, r = ts[:, 0], ts[:, 1], ts[:, 2]
            ref = float(np.interp(a.tref, t, r))
            hit = np.flatnonzero((t >= a.tref) & (r < a.half * ref))
            if len(hit):
                events.append(float(t[hit[0]]))
                continue
            if not meta["done"]:
                continue
            alive += 1
            T = meta["T"]
            rho.append(wmean(t, r, T / 2, T))
            chi.append(meta["Lx"] * meta["Ly"] * wmean(t, (2 * n - 1) ** 2, T / 2, T))
            drift.append(wmean(t, r, 0.75 * T, T) - wmean(t, r, 0.5 * T, 0.75 * T))
        sem = lambda x: float(np.std(x, ddof=1) / np.sqrt(len(x))) if len(x) > 1 else float("nan")
        row = dict(param=v, n=len(paths), alive=alive, events=len(events),
                   rho=float(np.mean(rho)) if rho else float("nan"), rho_sem=sem(rho),
                   chi=float(np.mean(chi)) if chi else float("nan"), chi_sem=sem(chi),
                   drift=float(np.mean(drift)) if drift else float("nan"), drift_sem=sem(drift),
                   half_times=";".join(f"{x:.0f}" for x in sorted(events)))
        out.append(row)
        print(f"{v:>9} {row['n']:3d} {alive:5d} {len(events):6d} {row['rho']:9.5f} {row['rho_sem']:8.5f} "
              f"{row['chi']:9.1f} {row['chi_sem']:8.1f} {row['drift']:10.2e} {row['half_times'][:70]}")
    write(a, "bulk", out)
    return out


def crossing(x, v, se):
    w = 1 / np.maximum(se, 1e-12) ** 2
    A = np.vstack([x, np.ones_like(x)]).T
    cov = np.linalg.inv(A.T @ (A * w[:, None]))
    slope, icpt = cov @ (A.T @ (w * v))
    return -icpt / slope, slope


def front(a):
    windows = [tuple(float(x) for x in w.split(":")) for w in a.windows.split(",")]
    groups = select(a.campaign, a.prefix, a.key)
    per = defaultdict(dict)      # per[window][param] = list of run velocities
    diag = defaultdict(list)
    for v, paths in groups.items():
        for p in paths:
            meta, ts = read_ts(p)
            prof = p.with_suffix(".prof")
            if not meta.get("done") or not prof.exists():
                continue
            data, _ = read_profile(prof, meta["Ly"])
            t = np.asarray(data["t"], float)
            w = widths(t, data["iface"], meta["Lx"], a.threshold, 9, reference_time=a.tref)
            for (t0, t1) in windows:
                fit, valid = velocity(t, w["envelope"], meta["Ly"], 1.0, t0, t1)
                ok = np.isfinite(fit["v"]) and fit["t_start"] <= t0 * 1.05 + 1 and fit["t_end"] >= min(t1, meta["T"]) * 0.97
                per[(t0, t1)].setdefault(v, []).append(fit["v"] if ok else np.nan)
                if ok:
                    diag[(t0, t1, v)].append(float(w["interior_ratio"][valid].mean()))
    out = []
    rng = np.random.default_rng(20261113)
    for win, byparam in per.items():
        xs, vm, vs = [], [], []
        print(f"window {win[0]:.0f}-{win[1]:.0f}")
        for v, vals in byparam.items():
            vals = np.array(vals)
            good = vals[np.isfinite(vals)]
            mean = float(good.mean()) if len(good) else float("nan")
            se = float(good.std(ddof=1) / np.sqrt(len(good))) if len(good) > 1 else float("nan")
            inter = float(np.mean(diag[(win[0], win[1], v)])) if diag[(win[0], win[1], v)] else float("nan")
            print(f"   {a.key}={v}: v = {mean:+.3e} +- {se:.1e}  (n={len(good)}/{len(vals)}, interior ratio {inter:.2f})")
            out.append(dict(t0=win[0], t1=win[1], param=v, n=len(good), n_total=len(vals), v=mean, sem=se,
                            interior_ratio=inter))
            if len(good) == len(vals) and len(good) > 1:
                xs.append(float(v)); vm.append(mean); vs.append(se)
        if len(xs) >= 2:
            xs, vm, vs = np.array(xs), np.array(vm), np.array(vs)
            use = np.argsort(np.abs(vm))[:a.npts] if a.npts else np.arange(len(xs))
            if a.qmin is not None or a.qmax is not None:      # explicit fit range in the scanned parameter
                lo = -np.inf if a.qmin is None else a.qmin
                hi = np.inf if a.qmax is None else a.qmax
                use = np.flatnonzero((xs >= lo - 1e-12) & (xs <= hi + 1e-12))
            use = np.sort(use)
            x0, slope = crossing(xs[use], vm[use], vs[use])
            boots = []
            keys = [k for k in byparam if float(k) in set(xs[use])]
            for _ in range(2000):
                bm = []
                for k in keys:
                    vals = np.array(byparam[k]); vals = vals[np.isfinite(vals)]
                    bm.append(rng.choice(vals, len(vals)).mean())
                boots.append(crossing(xs[use], np.array(bm), vs[use])[0])
            lo, hi = np.percentile(boots, [2.5, 97.5])
            print(f"   zero: {x0:.6f}  bootstrap sd {np.std(boots):.6f}  95% [{lo:.6f}, {hi:.6f}]  slope {slope:.3f}  "
                  f"(points {', '.join(f'{x:g}' for x in xs[use])})")
            out.append(dict(t0=win[0], t1=win[1], param="zero", n=len(use), n_total=len(xs), v=x0,
                            sem=float(np.std(boots)), interior_ratio=slope))
    write(a, "front", out)
    return out


def write(a, kind, rows):
    if not rows:
        return
    tag = f"_{a.tag}" if getattr(a, "tag", "") else ""
    path = HERE / a.campaign.split(",")[-1] / f"{kind}_{a.prefix.rstrip('_')}{tag}.csv"
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("kind", choices=["bulk", "front"])
    ap.add_argument("campaign")
    ap.add_argument("prefix")
    ap.add_argument("key")
    ap.add_argument("--windows", default="100000:250000,250000:500000,100000:500000")
    ap.add_argument("--threshold", type=float, default=0.3)
    ap.add_argument("--tag", default="", help="suffix of the output table, e.g. thr0.5 for a second threshold")
    ap.add_argument("--tref", type=float, default=1000.0)
    ap.add_argument("--half", type=float, default=0.5)
    ap.add_argument("--npts", type=int, default=0, help="fit only the n points with the smallest |v|")
    ap.add_argument("--qmin", type=float)
    ap.add_argument("--qmax", type=float)
    a = ap.parse_args()
    {"bulk": bulk, "front": front}[a.kind](a)
