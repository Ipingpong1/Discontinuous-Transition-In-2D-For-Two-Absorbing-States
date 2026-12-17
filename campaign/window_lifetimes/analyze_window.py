"""Reduce the window-lifetime runs: recorded half-density times against q and L.

Half-density event, as in the paper: first recorded rho < 0.145 at t >= 1000.
A run without the event is right censored at its last recorded time.

Usage:  python3 analyze_window.py            (prints a table, writes summary.csv)
"""
import csv
import re
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
QSTAR = 0.04594
RHO_HALF = 0.145
T_MIN = 1000


def read(path):
    rows = []
    done = False
    for line in open(path):
        if line.startswith("#"):
            done = done or line.startswith("# done")
            continue
        c = line.split()
        if len(c) >= 3:
            rows.append((float(c[0]), float(c[1]), float(c[2])))
    return np.array(rows), done


def reduce_run(path):
    ts, done = read(path)
    if len(ts) == 0:
        return None
    t, n, rho = ts[:, 0], ts[:, 1], ts[:, 2]
    hit = np.flatnonzero((t >= T_MIN) & (rho < RHO_HALF))
    event = bool(len(hit))
    k = int(hit[0]) if event else len(t) - 1
    # plateau: density and magnetic second moment over [2e4, half-time / 2]
    hi = (t[k] / 2) if event else t[-1]
    w = (t >= 2e4) & (t <= hi)
    plateau = float(np.mean(rho[w])) if w.sum() >= 10 else float("nan")
    m2 = float(np.mean((2 * n[w] - 1) ** 2)) if w.sum() >= 10 else float("nan")
    return dict(event=event, time=float(t[k]), t_last=float(t[-1]), rho_last=float(rho[-1]),
                done=done, plateau=plateau, m2=m2)


def km_restricted_mean(times, events, horizon):
    """Kaplan-Meier restricted mean lifetime up to the horizon."""
    order = np.argsort(times)
    times, events = np.asarray(times)[order], np.asarray(events)[order]
    s, last, area, at_risk = 1.0, 0.0, 0.0, len(times)
    for tt, ev in zip(times, events):
        tt = min(tt, horizon)
        area += s * (tt - last)
        last = tt
        if ev and tt < horizon:
            s *= 1 - 1 / at_risk
        at_risk -= 1
    return area + s * (horizon - last)


def main():
    groups = defaultdict(list)
    for path in sorted((HERE / "out").glob("*.txt")):
        m = re.match(r"p0\.5_a0\.5_j2_q([0-9.]+)_L(\d+)_s(\d+)\.txt", path.name)
        r = reduce_run(path)
        if m and r:
            groups[(int(m.group(2)), m.group(1))].append(r)
    out = []
    print(f"{'L':>5} {'q':>8} {'delta':>8} {'n':>3} {'events':>6} {'median':>9} {'mean(ev)':>9} "
          f"{'RMST':>9} {'t_last_min':>10} {'plateau':>8} {'chi':>7}")
    for (L, q), rs in sorted(groups.items()):
        times = np.array([r["time"] for r in rs])
        ev = np.array([r["event"] for r in rs])
        horizon = max(r["t_last"] for r in rs)
        med = float(np.median(times)) if ev.sum() > len(rs) / 2 else float("nan")
        mean_ev = float(times[ev].mean()) if ev.any() else float("nan")
        sem_ev = float(times[ev].std(ddof=1) / np.sqrt(ev.sum())) if ev.sum() > 1 else float("nan")
        rmst = km_restricted_mean(times, ev, horizon)
        plateau = float(np.nanmean([r["plateau"] for r in rs]))
        chi = float(L * L * np.nanmean([r["m2"] for r in rs]))
        delta = 1 - float(q) / QSTAR
        row = dict(L=L, q=q, delta=delta, n=len(rs), events=int(ev.sum()), median=med, mean_event=mean_ev,
                   sem_event=sem_ev, rmst=rmst, horizon=horizon, min_t_last=min(r["t_last"] for r in rs),
                   plateau=plateau, chi=chi, times=";".join(f"{x:.0f}{'' if e else '+'}" for x, e in sorted(zip(times, ev))))
        out.append(row)
        print(f"{L:5d} {q:>8} {delta:8.5f} {len(rs):3d} {int(ev.sum()):6d} {med:9.3g} {mean_ev:9.3g} "
              f"{rmst:9.3g} {row['min_t_last']:10.0f} {plateau:8.4f} {chi:7.0f}")
        print("        times:", row["times"])
    if out:
        with open(HERE / "summary.csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(out[0]))
            w.writeheader()
            w.writerows(out)


if __name__ == "__main__":
    main()
