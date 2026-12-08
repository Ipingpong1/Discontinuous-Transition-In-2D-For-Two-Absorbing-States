"""Decay of the active phase after a quench (test 4): absorbed fraction and droplet counts against time.

    python3 analyze_quench.py FILE.blk.npz ... [--rmin 300,500,800] [--json quench_summary.json] [--fig fig.png]

Input: block maps of blockmap.py (unlike nearest-neighbour pairs per block; blocks of 16 are summed
to 32).  A block of 32 x 32 sites is "absorbed" if it holds no unlike pair.  Droplets are the
connected sets (4 neighbours, periodic) of absorbed blocks; radius = sqrt(area / pi).  For every
snapshot time:
  X        absorbed fraction of the lattice (all absorbed blocks)
  rho_act  bond density of the lattice outside the droplets of radius above 200 and their
           surroundings (8 blocks = 256 sites): the remaining active phase, small voids included
  N(R>r)   number of droplets with radius above r, for each r of --rmin
  Rmax     radius of the largest droplet
and per run:
  t_half   time at which the total bond density has fallen to half of its value at the first record
  rate     for each r: slope of N(R>r) against time between the first droplet above r and the time at
           which X reaches 0.3 (later, droplets merge), divided by the number of sites: nucleations
           per site and step of droplets that reach r
  Avrami   fit of ln(-ln(1 - Xbig)) = n ln t + c over 0.02 < Xbig < 0.6, Xbig = fraction of the
           lattice in droplets of radius above 200 (time counted from the quench)
  rho_act_during   mean and standard deviation over the snapshots with 0.03 < X < 0.7 of rho_act
"""
import argparse
import json
import math
import re
from pathlib import Path

import numpy as np
from scipy import ndimage


def periodic_label(mask):
    lab, n = ndimage.label(mask)
    parent = list(range(n + 1))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for a, c in ((lab[0, :], lab[-1, :]), (lab[:, 0], lab[:, -1])):
        for i, j in zip(a, c):
            if i and j:
                ri, rj = find(i), find(j)
                if ri != rj:
                    parent[rj] = ri
    root = np.array([find(i) for i in range(n + 1)])
    return root[lab]


def analyse(path, rmins):
    d = np.load(path)
    t, bond, b, L = d["t"], d["bond"], int(d["block"]), int(d["L"])
    n = bond.shape[1]
    if b == 16:
        bond = bond.reshape(len(t), n // 2, 2, n // 2, 2).sum(axis=(2, 4), dtype=np.uint32)
        b, n = 32, n // 2
    X, Xbig, rho_act, rho_all, Rmax = [], [], [], [], []
    N = {r: [] for r in rmins}
    sizes_first = None
    for k in range(len(t)):
        m = bond[k]
        ab = m == 0
        lab = periodic_label(ab)
        ids, cnt = np.unique(lab[lab > 0], return_counts=True)
        rad = np.sqrt(cnt * b * b / math.pi) if len(cnt) else np.array([0.0])
        if k == 1 or (k == 0 and len(t) == 1):
            sizes_first = rad.copy()
        big = np.isin(lab, ids[rad > 200]) if len(cnt) else np.zeros_like(ab)
        act = ~ndimage.maximum_filter(big, size=17, mode="wrap")
        X.append(float(ab.mean()))
        Xbig.append(float(big.mean()))
        rho_all.append(float(m.mean()) / (2.0 * b * b))
        rho_act.append(float(m[act].mean()) / (2.0 * b * b) if act.sum() > 50 else float("nan"))
        Rmax.append(float(rad.max()))
        for r in rmins:
            N[r].append(int((rad > r).sum()))
    return dict(t=t.astype(float), X=np.array(X), Xbig=np.array(Xbig), rho_act=np.array(rho_act), rho_all=np.array(rho_all),
                Rmax=np.array(Rmax), N={r: np.array(v) for r, v in N.items()}, L=L, sizes_first=sizes_first)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("files", nargs="+", type=Path)
    ap.add_argument("--rmin", default="300,500,800")
    ap.add_argument("--json", type=Path)
    ap.add_argument("--fig", type=Path)
    a = ap.parse_args()
    rmins = [float(x) for x in a.rmin.split(",")]
    out, series = [], {}
    for path in sorted(a.files):
        name = path.name.replace(".blk.npz", "")
        q = re.search(r"_q([0-9.]+)_", name)
        q = q.group(1) if q else "?"
        r = analyse(path, rmins)
        series[name] = (q, r)
        t, X = r["t"], r["X"]
        row = dict(name=name, q=q, L=r["L"], t_end=float(t[-1]), X_end=float(X[-1]),
                   rho_first=float(r["rho_all"][min(1, len(t) - 1)]), rho_end=float(r["rho_all"][-1]),
                   rho_act_first=float(r["rho_act"][min(1, len(t) - 1)]), rho_act_end=float(r["rho_act"][-1]),
                   Rmax_end=float(r["Rmax"][-1]))
        below = np.nonzero(r["rho_all"] < 0.5 * r["rho_all"][min(1, len(t) - 1)])[0]
        row["t_half"] = float(t[below[0]]) if len(below) else None
        cap = np.nonzero(X > 0.3)[0]
        tcap = t[cap[0]] if len(cap) else t[-1]
        row["rates"] = {}
        for rm in rmins:
            Nr = r["N"][rm]
            first = np.nonzero(Nr > 0)[0]
            row[f"N_end_R{int(rm)}"] = int(Nr[-1])
            row[f"N_max_R{int(rm)}"] = int(Nr.max())
            if len(first):
                sel = (t >= t[first[0]]) & (t <= tcap)
                if sel.sum() >= 4 and Nr[sel].max() >= 3:
                    slope = float(np.polyfit(t[sel], Nr[sel], 1)[0])
                    row["rates"][str(int(rm))] = dict(rate=slope / r["L"] ** 2, t_first=float(t[first[0]]),
                                                      t_to=float(tcap), n_max=int(Nr[sel].max()))
        Xb = r["Xbig"]
        sel = (Xb > 0.02) & (Xb < 0.6) & (t > 0)
        act = np.isfinite(r["rho_act"]) & (X > 0.03) & (X < 0.7)
        if act.sum() >= 3:
            row["rho_act_during"] = [float(r["rho_act"][act].mean()), float(r["rho_act"][act].std(ddof=1)), int(act.sum())]
        if sel.sum() >= 4:
            p = np.polyfit(np.log(t[sel]), np.log(-np.log(1 - Xb[sel])), 1)
            row["avrami_n"] = float(p[0])
            row["avrami_t0"] = float(math.exp(-p[1] / p[0]))
        out.append(row)
        rates = " ".join(f"R>{k}: {v['rate']:.2e} ({v['n_max']})" for k, v in row["rates"].items())
        th = f"{row['t_half']:.2e}" if row["t_half"] else "   -    "
        print(f"{name:26s} L={r['L']} t_end={t[-1]:.1e} X_end={X[-1]:.3f} rho {row['rho_first']:.4f}->{row['rho_end']:.4f} "
              f"rho_act {row['rho_act_first']:.4f}->{row['rho_act_end']:.4f} t_half {th} Rmax {row['Rmax_end']:.0f} "
              f"N_end " + "/".join(str(row[f'N_end_R{int(x)}']) for x in rmins)
              + (f" Avrami n={row['avrami_n']:.2f}" if "avrami_n" in row else "")
              + (f" rho_act during decay {row['rho_act_during'][0]:.4f}+-{row['rho_act_during'][1]:.4f}" if "rho_act_during" in row else "")
              + ("  rates " + rates if rates else ""))
    if a.json:
        a.json.write_text(json.dumps(out, indent=1))
    if a.fig:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, axes = plt.subplots(1, 3, figsize=(12.5, 3.8))
        qs = sorted(set(q for q, _ in series.values()))
        cm = plt.get_cmap("viridis")
        for name, (q, r) in series.items():
            c = cm(qs.index(q) / max(1, len(qs) - 1) * 0.9)
            lab = f"q = {q}" if name.endswith("s1") or "_s" not in name else None
            axes[0].plot(r["t"] / 1e6, r["rho_all"], color=c, lw=1, label=lab)
            ok = r["X"] < 0.7
            axes[1].plot(r["t"][ok] / 1e6, r["rho_act"][ok], color=c, lw=1)
            axes[2].plot(r["t"] / 1e6, r["N"][rmins[1 if len(rmins) > 1 else 0]], color=c, lw=1)
        axes[0].set_ylabel("bond density, whole lattice"); axes[1].set_ylabel("bond density outside the droplets")
        axes[2].set_ylabel(f"droplets with radius > {rmins[1 if len(rmins) > 1 else 0]:.0f}")
        for ax in axes:
            ax.set_xlabel("time after the quench (1e6 steps)"); ax.grid(alpha=0.3)
        axes[0].legend(fontsize=7)
        fig.tight_layout()
        fig.savefig(a.fig, dpi=130)


if __name__ == "__main__":
    main()
