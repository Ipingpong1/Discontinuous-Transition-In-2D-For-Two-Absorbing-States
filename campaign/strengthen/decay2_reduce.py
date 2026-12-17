"""Decay of the active phase below the reversal at two lattice sizes, for p = 0.9 and for the second rule.

    python3 decay2_reduce.py [--out summary.json]

For each series (L = 1024 from the campaigns p09 and eta2, L = 2048 from decay2) and each run:
the density over 2e4-5e4 steps, the first recorded time at which the interface density is
below half of its value at the reference time (5000 steps for p = 0.9, 1000 for the second
rule, as in the reductions of those campaigns), and |m| = |2 n - 1| at that time.  Group
values are the mean and standard error over runs, the range and the relative standard
deviation of the half-density times.  Columns of the run files: t, live fraction n, rho.
"""
import argparse
import json
from pathlib import Path

import numpy as np

BASE = Path(__file__).resolve().parent
GROUPS = (  # label, parameter, L, campaign, file pattern, reference time
    ("p09", "0.01192", 1024, "p09", "p09_bulk_q0.01192_L1024_s*.txt", 5000.0),
    ("p09", "0.01192", 2048, "decay2", "p09_bulk_q0.01192_L2048_s*.txt", 5000.0),
    ("eta", "0.01270", 1024, "eta2", "eta_bulk_e0.01270_L1024_s*.txt", 1000.0),
    ("eta", "0.01270", 2048, "decay2", "eta_bulk_e0.01270_L2048_s*.txt", 1000.0),
    ("eta", "0.01276", 1024, "eta2", "eta_bulk_e0.01276_L1024_s*.txt", 1000.0),
    ("eta", "0.01276", 2048, "decay2", "eta_bulk_e0.01276_L2048_s*.txt", 1000.0),
)


def sem(x):
    return float(np.std(x, ddof=1) / np.sqrt(len(x))) if len(x) > 1 else float("nan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(BASE / "decay2" / "summary.json"))
    a = ap.parse_args()
    out = []
    for label, par, L, camp, pattern, tref in GROUPS:
        ht, am, pl, runs = [], [], [], 0
        for path in sorted((BASE / camp / "out").glob(pattern)):
            d = np.loadtxt(path)
            t, n, rho = d[:, 0], d[:, 1], d[:, 2]
            runs += 1
            sel = (t >= 2e4) & (t <= 5e4)
            pl.append(float(rho[sel].mean()))
            hit = np.flatnonzero((t >= tref) & (rho < 0.5 * np.interp(tref, t, rho)))
            if len(hit):
                ht.append(float(t[hit[0]]))
                am.append(float(abs(2 * n[hit[0]] - 1)))
        g = dict(series=label, parameter=par, L=L, campaign=camp, runs=runs, events=len(ht), plateau=float(np.mean(pl)),
                 plateau_sem=sem(pl), half_times=sorted(ht))
        if ht:
            g.update(half_time_mean=float(np.mean(ht)), half_time_sem=sem(ht), half_time_median=float(np.median(ht)),
                     half_time_range=[min(ht), max(ht)], half_time_rel_sd=float(np.std(ht, ddof=1) / np.mean(ht)),
                     abs_m_mean=float(np.mean(am)), abs_m_sem=sem(am), abs_m=[round(x, 4) for x in am])
        out.append(g)
        print(f"{label} {par} L={L}: {len(ht)}/{runs} decayed; plateau {g['plateau']:.4f}({g['plateau_sem']:.4f})"
              + (f"; half time {g['half_time_mean']:.4g}({g['half_time_sem']:.2g}), range {min(ht):.0f}-{max(ht):.0f}, "
                 f"rel sd {g['half_time_rel_sd']:.2f}; |m| {g['abs_m_mean']:.3f}({g['abs_m_sem']:.3f})" if ht else ""))
    for label, par in sorted({(g["series"], g["parameter"]) for g in out}):
        a_, b_ = [g for g in out if (g["series"], g["parameter"]) == (label, par)]
        if a_.get("half_time_mean") and b_.get("half_time_mean"):
            ratio = b_["half_time_mean"] / a_["half_time_mean"]
            err = ratio * float(np.hypot(a_["half_time_sem"] / a_["half_time_mean"], b_["half_time_sem"] / b_["half_time_mean"]))
            print(f"{label} {par}: half-time ratio L=2048 / L=1024 = {ratio:.2f}({err:.2f})")
    Path(a.out).write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
