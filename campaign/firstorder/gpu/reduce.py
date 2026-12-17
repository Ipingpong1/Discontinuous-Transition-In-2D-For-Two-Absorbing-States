#!/usr/bin/env python3
"""Reduction of the large-lattice series (run on the workstation after sync.sh).

    python3 reduce.py [--out out] [--manifest manifest.tsv] [--tref 20000] [--fig fig_firstorder.png]
                      [--fig-family scan_L8192] [--fig-q 0.04590,0.04594,0.04598]

Only complete runs (time series ending in "# done") are used; a group (family, r, L, q) with fewer
complete runs than the manifest lists is marked "partial" and should not be quoted.
All times are physical times tau = r t (r = 1 in the first-order series, so tau is in steps).  The
reference time --tref (default 2e4 steps: the plateau of the active phase at r = 1 is reached by then)
replaces the fixed 3750 of the r = 1/4 series.  For each group:

  rho_H2, rho_Q4   interface density (column 3) averaged over the second half / last quarter of the run
  late/early       rho_Q4 over the mean density at tau = 2e4 .. 5e4: about 1 for a stationary phase,
                   about 0.7 for a decay rho ~ 1 / ln t over the same times
  slope            d(1/rho) / d ln tau fitted over tau >= 3e4 (log-binned): zero for a stationary phase,
                   a positive constant for rho ~ 1 / ln t
  chi_L            L^2 <m^2> over the second half, m = 2 n - 1 (time series)
  alive            runs whose final density is above half of their density at tau = --tref
  t_half           first tau at which the density is below half of that reference (runs that decay)
  xi_exp, xi_2     correlation length from C(l) of the snapshots of the second half: exponential fit
                   beyond the 1/e point, and (sum l^2 C / 2 sum C)^(1/2) up to the first zero of C
  chi_b(L/8)       b^2 <(m_b - <m>)^2> at block size b = L / 8, and the ratio to b = L / 16; a ratio
                   near 1 means that the second moment has converged at that scale
  stag             L times the rms staggered magnetizations (x, y, checkerboard); O(1) without order
"""
import argparse
import json
import re
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
NAME = re.compile(r"^(?P<fam>.+)_r(?P<r>[\d.]+)_q(?P<q>[\d.]+)_L(?P<L>\d+)_s(?P<s>\d+)$")
TREF = 20000.0


def read_series(path):
    T, done, rows = None, False, []
    for line in open(path):
        if line.startswith("#"):
            w = line.split()
            if line.startswith("# Lx"):
                T = int(w[w.index("T") + 1])
            done = done or line.startswith("# done")
            continue
        w = line.split()
        if len(w) == 5:
            try:
                rows.append([float(x) for x in w])
            except ValueError:
                pass
    return T, done, np.array(rows)


def run_stats(a, T, r, L, every):
    tau = a[:, 0] * r
    rho, m = a[:, 2], 2 * a[:, 1] - 1
    end = T * r
    grid = (a[:, 0] % every == 0) & (a[:, 0] > 0)            # uniform grid for time averages
    def avg(x, lo, hi):
        s = grid & (tau > lo) & (tau <= hi)
        return float(np.mean(x[s])) if s.any() else float("nan")
    early = (2e4, 5e4) if end >= 2e5 else (end / 8, end / 4)
    ref = float(np.interp(min(TREF, end / 8), tau, rho))
    below = np.nonzero((tau >= min(TREF, end / 8)) & (rho < ref / 2))[0]
    # log-binned 1/rho against ln tau
    lo = 3e4 if end >= 2e5 else end / 8
    s = (tau >= lo) & (rho > 0)
    slope = float("nan")
    if s.sum() > 20:
        b = np.floor(10 * np.log10(tau[s])).astype(int)
        lt = np.array([np.mean(np.log(tau[s][b == k])) for k in np.unique(b)])
        ir = np.array([1 / np.mean(rho[s][b == k]) for k in np.unique(b)])
        if len(lt) >= 4:
            slope = float(np.polyfit(lt, ir, 1)[0])
    out = dict(rho_H2=avg(rho, end / 2, end), rho_Q4=avg(rho, 0.75 * end, end), rho_Q3=avg(rho, end / 2, 0.75 * end),
               rho_early=avg(rho, *early), chi=L * L * avg(m * m, end / 2, end), slope=slope,
               alive=bool(rho[-1] > ref / 2 and a[-1, 0] == T), t_half=float(tau[below[0]]) if len(below) else None)
    out["ratio"] = out["rho_Q4"] / out["rho_early"] if out["rho_early"] else float("nan")
    return out


def xi_from_C(C):
    """C: connected correlation along an axis, l = 0 ...  Returns (xi_exp, xi_2)."""
    pos = np.nonzero(C[1:] <= 0)[0]
    lz = int(pos[0]) + 1 if len(pos) else len(C)
    l = np.arange(lz)
    xi2 = float(np.sqrt(np.sum(l ** 2 * C[:lz]) / (2 * np.sum(C[:lz])))) if lz > 4 else float("nan")
    e = np.nonzero(C[1:lz] < C[1] / np.e)[0]
    if not len(e):
        return float("nan"), xi2
    l1 = int(e[0]) + 1
    l2 = min(lz, 3 * l1 + 2)
    if l2 - l1 < 3:
        return float("nan"), xi2
    return float(-1 / np.polyfit(l[l1:l2], np.log(C[l1:l2]), 1)[0]), xi2


def mean_se(x):
    x = np.array([v for v in x if v is not None and np.isfinite(v)], dtype=float)
    if not len(x):
        return float("nan"), float("nan")
    return float(x.mean()), float(x.std(ddof=1) / np.sqrt(len(x))) if len(x) > 1 else float("nan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=HERE / "out")
    ap.add_argument("--manifest", type=Path, default=HERE / "manifest.tsv")
    ap.add_argument("--fig", type=Path, default=None)
    ap.add_argument("--tref", type=float, default=20000.0)
    ap.add_argument("--fig-family", default="scan_L8192")
    ap.add_argument("--fig-q", default="0.04590,0.04594,0.04598")
    a = ap.parse_args()
    global TREF
    TREF = a.tref
    planned, every = defaultdict(int), {}
    for line in list(open(a.manifest))[1:]:
        fam, name, args = line.rstrip("\n").split("\t")
        m = NAME.match(name)
        planned[(m["fam"], float(m["r"]), int(m["L"]), m["q"])] += 1
        w = args.split()
        every[name] = int(w[w.index("--every") + 1])
    groups = defaultdict(list)
    for name in every:
        p = a.out / f"{name}.txt"
        if not p.exists():
            continue
        T, done, arr = read_series(p)
        if not done or not len(arr):
            continue
        m = NAME.match(name)
        r, L = float(m["r"]), int(m["L"])
        st = run_stats(arr, T, r, L, every[name])
        st.update(name=name, tau=arr[:, 0] * r, rho=arr[:, 2], end=T * r)
        c = a.out / f"{name}.corr.npz"
        if c.exists():
            d = np.load(c)
            st["corr"] = dict(tau=d["t"] * r, C=d["C"].mean(axis=1), chi_b=d["chi_b"], bs=d["bsizes"], stag=d["stag"])
        groups[(m["fam"], r, L, m["q"])].append(st)

    summary = []
    hdr = (f"{'family':<12} {'r':>5} {'L':>6} {'q':>8} {'runs':>5} {'alive':>5}  {'rho_H2':>12} {'late/early':>11} "
           f"{'slope':>9} {'chi_L':>14} {'xi_exp':>7} {'xi_2':>7} {'chi_b(L/8)':>11} {'ratio':>6} {'stag x,y,xy':>17}  t_half")
    print(hdr)
    for key in sorted(groups, key=lambda k: (k[0], -k[1], k[2], k[3])):
        fam, r, L, q = key
        g = groups[key]
        rho, chi, ratio, slope = (mean_se([x[k] for x in g]) for k in ("rho_H2", "chi", "ratio", "slope"))
        th = sorted(x["t_half"] for x in g if x["t_half"] is not None)
        row = dict(family=fam, r=r, L=L, q=q, runs=len(g), planned=planned[key], alive=sum(x["alive"] for x in g),
                   rho_H2=rho, chi_L=chi, late_over_early=ratio, slope=slope, t_half=th,
                   rho_Q3=mean_se([x["rho_Q3"] for x in g]), rho_Q4=mean_se([x["rho_Q4"] for x in g]))
        cs = [x["corr"] for x in g if "corr" in x]
        xe = x2 = cb = cr = float("nan")
        stag = [float("nan")] * 3
        if cs:
            late = [c["tau"] > 0.5 * x["end"] for c, x in zip(cs, [x for x in g if "corr" in x])]
            C = np.mean([c["C"][s].mean(axis=0) for c, s in zip(cs, late) if s.any()], axis=0)
            xe, x2 = xi_from_C(C)
            bs = cs[0]["bs"]
            chib = np.mean([c["chi_b"][s].mean(axis=0) for c, s in zip(cs, late) if s.any()], axis=0)
            i8 = int(np.argmin(np.abs(bs - L / 8)))
            cb, cr = float(chib[i8]), float(chib[i8] / chib[i8 - 1]) if i8 > 0 else float("nan")
            stag = (L * np.sqrt(np.mean(np.concatenate([c["stag"][s] for c, s in zip(cs, late)]) ** 2, axis=0))).tolist()
            # correlation length at each snapshot time, averaged over runs
            taus = cs[0]["tau"]
            row["xi2_of_tau"] = [[float(t), xi_from_C(np.mean([c["C"][i] for c in cs if len(c["C"]) > i], axis=0))[1]]
                                 for i, t in enumerate(taus)]
            row["chi_b"] = dict(b=bs.tolist(), chi=chib.tolist())
            row["C_axis"] = C[:1024].tolist()
        row.update(xi_exp=xe, xi_2=x2, chi_b_L8=cb, chi_b_ratio=cr, stag=stag)
        summary.append(row)
        part = "" if len(g) == planned[key] else f"  partial ({len(g)} of {planned[key]})"
        print(f"{fam:<12} {r:>5g} {L:>6d} {q:>8} {len(g):>5d} {row['alive']:>5d}  {rho[0]:.4f}({rho[1]:.4f}) {ratio[0]:>11.3f} "
              f"{slope[0]:>9.3f} {chi[0]:>8.3g}({chi[1]:.2g}) {xe:>7.1f} {x2:>7.1f} {cb:>11.3g} {cr:>6.2f} "
              f"{stag[0]:>5.2f}{stag[1]:>6.2f}{stag[2]:>6.2f}  " + " ".join(f"{t:.3g}" for t in th) + part)
    with open(a.out.parent / "summary.json" if a.out.name == "out" else a.out / "summary.json", "w") as f:
        json.dump(summary, f, indent=1)

    if a.fig:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        figq = set(a.fig_q.split(","))
        keys = sorted([k for k in groups if k[0] == a.fig_family], key=lambda k: k[3])
        Lfig = keys[0][2] if keys else None
        fig, ax = plt.subplots(2, 2, figsize=(9.5, 7))
        col = plt.cm.coolwarm(np.linspace(0, 1, max(len(keys), 2)))
        for k, c in zip(keys, col):
            for i, x in enumerate(groups[k]):
                s = x["tau"] > 10
                ax[0, 0].plot(x["tau"][s], x["rho"][s], color=c, lw=0.6, label=k[3] if i == 0 else None)
                ok = s & (x["rho"] > 0)
                ax[0, 1].plot(np.log(x["tau"][ok]), 1 / x["rho"][ok], color=c, lw=0.6)
        ax[0, 0].set(xscale="log", xlabel=r"time $t$ (steps)", ylabel=r"$\rho$", title=f"$r=1$, $L={Lfig}$")
        ax[0, 0].legend(fontsize=6, ncol=2, title="$q$", title_fontsize=7)
        ax[0, 1].set(xlabel=r"$\ln t$", ylabel=r"$1/\rho$", title=r"straight line: $\rho\sim1/\ln t$")
        lo, hi = ax[0, 1].get_ylim()
        ax[0, 1].set_ylim(lo, min(hi, 12))
        for row in summary:
            if row["family"] == "pilot" or "chi_b" not in row:
                continue
            if row["q"] in figq:
                ls = "-" if row["L"] == Lfig else "--"
                ax[1, 0].plot(row["chi_b"]["b"], row["chi_b"]["chi"], ls, marker="o", ms=3, label=f"q={row['q']}, L={row['L']}")
                t = np.array(row["xi2_of_tau"])
                ax[1, 1].plot(t[:, 0], t[:, 1], ls, marker="o", ms=3, label=f"q={row['q']}, L={row['L']}")
        ax[1, 0].set(xscale="log", yscale="log", xlabel="block size $b$", ylabel=r"$b^2\langle(m_b-\langle m\rangle)^2\rangle$")
        ax[1, 0].legend(fontsize=6)
        ax[1, 1].set(xscale="log", yscale="log", xlabel=r"time $t$ (steps)", ylabel=r"$\xi_2$")
        ax[1, 1].legend(fontsize=6)
        fig.tight_layout()
        fig.savefig(a.fig, dpi=150)
        print("wrote", a.fig)


if __name__ == "__main__":
    main()
