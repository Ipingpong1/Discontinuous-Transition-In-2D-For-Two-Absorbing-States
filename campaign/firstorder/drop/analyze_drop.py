"""Radius of seeded absorbing droplets against time (test 5), from the block maps of blockmap.py.

    python3 analyze_drop.py TASKS.tsv [TASKS2.tsv ...] [--out out] [--tmin 100000] [--json drop_summary.json]
                            [--fig fig_drop.png]

For every run and every seeded disc (centre and initial radius from the task list):

  deficit radius   The bond density of the active phase far from every disc, rho_bulk(t), is the mean
                   over the blocks farther than R + 700 sites from each centre (R: the current radius).
                   The missing bonds inside the window of the disc (distance below R + 400 from its
                   centre, never more than half the distance to the next centre; the centre follows
                   the centroid of the missing bonds, since the droplets wander) give an area
                   A = sum over blocks of (1 - rho_block / rho_bulk) b^2 and the radius sqrt(A / pi).
                   This is the radius of the equimolar dividing circle; it needs no threshold.
  component radius The connected set of blocks of 32 x 32 sites without any unlike bond that holds
                   the centre, as in droplets.py: sqrt(area / pi).  Printed as a check.

The droplets wander, change shape and fluctuate in size, so single droplets say little; the table
is by q and seeded radius R0: how many droplets are larger at the end than at --tmin, how many
have vanished (radius below 100), and the mean rates dR/dt and (dA/dt) / 2 pi, A = pi R^2 (slopes
of straight lines for t >= --tmin, until the droplet vanishes or the run ends).  With a front speed
a - D / R (a: flat front, positive when the absorbing phase advances), (dA/dt) / 2 pi = a R - D,
which is fitted per q with every droplet as one point; R_c = D / a.

Runs seeded with bands ("band,Y,W,STATE": two flat fronts each) give the flat-front speed directly:
the width W(t) of each band is the deficit of the row densities inside its window divided by
rho_bulk, and the speed of a front is half the slope of W(t) for t >= --tmin.
"""
import argparse
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy import ndimage

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import carve  # noqa: E402


def dist_map(n, b, L, x0, y0):
    """Distance of the block centres from (x0, y0) on the torus."""
    c = (np.arange(n) + 0.5) * b
    dx = np.abs(c - x0); dx = np.minimum(dx, L - dx)
    dy = np.abs(c - y0); dy = np.minimum(dy, L - dy)
    return np.sqrt(dy[:, None] ** 2 + dx[None, :] ** 2)


def component_radius(bond, b, x0, y0):
    n = bond.shape[0]
    c = bond.reshape(n // 2, 2, n // 2, 2).sum(axis=(1, 3))
    lab, _ = ndimage.label(c == 0)
    i = lab[int(y0 // (2 * b)) % (n // 2), int(x0 // (2 * b)) % (n // 2)]
    if i == 0:
        return 0.0
    return math.sqrt((lab == i).sum() * (2 * b) ** 2 / math.pi)


def radii(path, discs):
    """Deficit radius, centre and component radius of every seeded droplet at every snapshot.

    The window of a droplet follows it: its centre is the centroid of the missing bonds inside the
    window of the previous iteration (the droplets wander and change shape)."""
    d = np.load(path)
    t, bond, b, L = d["t"], d["bond"], int(d["block"]), int(d["L"])
    n = bond.shape[1]
    cb = (np.arange(n) + 0.5) * b
    half = L / 2.0
    for i, (xi, yi, _, _) in enumerate(discs):
        for j, (xj, yj, _, _) in enumerate(discs):
            if i != j:
                dx = abs(xi - xj); dx = min(dx, L - dx)
                dy = abs(yi - yj); dy = min(dy, L - dy)
                half = min(half, math.hypot(dx, dy) / 2)
    nd = len(discs)
    R = np.zeros((len(t), nd)); Rc = np.zeros((len(t), nd)); XY = np.zeros((len(t), nd, 2))
    rho_bulk = np.zeros(len(t))
    cur = np.array([r for _, _, r, _ in discs], dtype=float)
    cen = np.array([[x, y] for x, y, _, _ in discs], dtype=float)
    for k in range(len(t)):
        rho = bond[k].astype(np.float64) / (2.0 * b * b)
        for _ in range(4):
            off = []
            for i in range(nd):
                ox = (cb - cen[i, 0] + L / 2) % L - L / 2
                oy = (cb - cen[i, 1] + L / 2) % L - L / 2
                off.append((ox, oy, np.sqrt(oy[:, None] ** 2 + ox[None, :] ** 2)))
            far = np.ones((n, n), bool)
            for i in range(nd):
                far &= off[i][2] > min(cur[i] + 700, half + 300)
            rb = rho[far].mean() if far.sum() > 200 else rho[rho > 0].mean()
            for i in range(nd):
                ox, oy, dm = off[i]
                w = np.where(dm < min(cur[i] + 400, half), 1.0 - rho / rb, 0.0)
                A = float(w.sum()) * b * b
                cur[i] = math.sqrt(max(A, 0.0) / math.pi)
                if A > 0 and cur[i] > 60:
                    cen[i, 0] = (cen[i, 0] + float((w * ox[None, :]).sum()) / w.sum()) % L
                    cen[i, 1] = (cen[i, 1] + float((w * oy[:, None]).sum()) / w.sum()) % L
        R[k], rho_bulk[k], XY[k] = cur, rb, cen
        for i in range(nd):
            Rc[k, i] = component_radius(bond[k], b, cen[i, 0], cen[i, 1])
    return t, R, Rc, rho_bulk


def radii_active(path, discs):
    """Radius of active droplets in the absorbing phase: area = (bonds in the window) / rho_ref, where
    rho_ref is the bond density of the inner half of the discs in the seeded state (the stationary
    active phase); the window (radius R + 400) follows the centroid of the bonds."""
    d = np.load(path)
    t, bond, b, L = d["t"], d["bond"], int(d["block"]), int(d["L"])
    n = bond.shape[1]
    cb = (np.arange(n) + 0.5) * b
    half = L / 2.0
    for i, (xi, yi, _, _) in enumerate(discs):
        for j, (xj, yj, _, _) in enumerate(discs):
            if i != j:
                dx = abs(xi - xj); dx = min(dx, L - dx)
                dy = abs(yi - yj); dy = min(dy, L - dy)
                half = min(half, math.hypot(dx, dy) / 2)
    nd = len(discs)
    R = np.zeros((len(t), nd))
    cur = np.array([r for _, _, r, _ in discs], dtype=float)
    cen = np.array([[x, y] for x, y, _, _ in discs], dtype=float)
    rho0 = bond[0].astype(np.float64) / (2.0 * b * b)
    inner = np.zeros((n, n), bool)
    for x, y, r, _ in discs:
        ox = (cb - x + L / 2) % L - L / 2
        oy = (cb - y + L / 2) % L - L / 2
        inner |= np.sqrt(oy[:, None] ** 2 + ox[None, :] ** 2) < r / 2
    ref = float(rho0[inner].mean())
    for k in range(len(t)):
        rho = bond[k].astype(np.float64) / (2.0 * b * b)
        for _ in range(4):
            for i in range(nd):
                ox = (cb - cen[i, 0] + L / 2) % L - L / 2
                oy = (cb - cen[i, 1] + L / 2) % L - L / 2
                dm = np.sqrt(oy[:, None] ** 2 + ox[None, :] ** 2)
                w = np.where(dm < min(cur[i] + 400, half), rho / ref, 0.0)
                A = float(w.sum()) * b * b
                cur[i] = math.sqrt(max(A, 0.0) / math.pi)
                if A > 0 and cur[i] > 60:
                    cen[i, 0] = (cen[i, 0] + float((w * ox[None, :]).sum()) / w.sum()) % L
                    cen[i, 1] = (cen[i, 1] + float((w * oy[:, None]).sum()) / w.sum()) % L
        R[k] = cur
    return t, R, np.zeros_like(R), np.full(len(t), ref)


def band_widths(path, bands):
    d = np.load(path)
    t, bond, b, L = d["t"], d["bond"], int(d["block"]), int(d["L"])
    n = bond.shape[1]
    c = (np.arange(n) + 0.5) * b
    dy = []
    for _, y0, _, _ in bands:
        v = np.abs(c - y0)
        dy.append(np.minimum(v, L - v))
    half = L / 2.0
    for i in range(len(bands)):
        for j in range(len(bands)):
            if i != j:
                v = abs(bands[i][1] - bands[j][1])
                half = min(half, min(v, L - v) / 2)
    W = np.array([[w for _, _, w, _ in bands]], dtype=float).repeat(len(t), axis=0)
    rho_bulk = np.zeros(len(t))
    for k in range(len(t)):
        prof = bond[k].astype(np.float64).mean(axis=1) / (2.0 * b * b)
        cur = W[k - 1] if k else W[0]
        for _ in range(3):
            for margin in (700, 500, 350, 250, 150):      # the reference strip narrows as the bands widen
                far = np.ones(n, bool)
                for i in range(len(bands)):
                    far &= dy[i] > cur[i] / 2 + margin
                if far.sum() >= 12:
                    break
            rb = prof[far].mean()
            cur = np.array([float((1.0 - prof[dy[i] < min(cur[i] / 2 + 350, half)] / rb).sum()) * b
                            for i in range(len(bands))])
        W[k], rho_bulk[k] = cur, rb
    return t, W, rho_bulk


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("tasks", nargs="+", type=Path)
    ap.add_argument("--out", type=Path, default=HERE / "out")
    ap.add_argument("--tmin", type=float, default=1.0e5)
    ap.add_argument("--json", type=Path)
    ap.add_argument("--fig", type=Path)
    ap.add_argument("--quiet", action="store_true")
    a = ap.parse_args()
    runs, bands, seen = [], [], set()
    for tf in a.tasks:
        with open(tf) as f:
            next(f)
            for line in f:
                name, q, L, src, T, snap, seed, discs = line.rstrip("\n").split("\t")
                if discs == "-" or name in seen or not (a.out / f"{name}.blk.npz").exists():
                    continue
                seen.add(name)
                dl = carve.parse_discs(discs)
                (bands if dl[0][0] == "band" else runs).append((name, q, dl))
    flat = {}
    for name, q, dl in bands:
        t, W, rb = band_widths(a.out / f"{name}.blk.npz", dl)
        sel = t >= a.tmin
        v = [float(np.polyfit(t[sel], W[sel, i], 1)[0]) / 2 for i in range(len(dl))]
        flat.setdefault(q, []).extend(v)
        if not a.quiet:
            print(f"{name:24s} q={q} bands of width {dl[0][2]:.0f}, t={t[-1]:.2e}  W: "
                  + " ".join(f"{x:6.0f}" for x in W[1]) + " -> " + " ".join(f"{x:6.0f}" for x in W[-1])
                  + "   front speed " + " ".join(f"{x * 1e4:+.3f}" for x in v) + f" e-4   rho_bulk {rb[1]:.4f} -> {rb[-1]:.4f}")
    flat = {q: dict(v=float(np.mean(v)), err=float(np.std(v, ddof=1) / math.sqrt(len(v))) if len(v) > 1 else None, n=len(v),
                    values=[float(x) for x in v]) for q, v in flat.items()}
    if flat:
        print("\nflat-front speed from the bands, two fronts per band (positive: the absorbing phase advances)")
        for q in sorted(flat):
            e = flat[q]["err"]
            print(f"  q = {q}: {flat[q]['v'] * 1e4:+.3f}({e * 1e4 if e is not None else float('nan'):.3f})e-4, {flat[q]['n']} bands")
        print()

    drops, curves = [], {}
    for name, q, dl in runs:
        active = dl[0][3] >= 2
        t, R, Rc, rb = (radii_active if active else radii)(a.out / f"{name}.blk.npz", dl)
        curves[name] = (q + (" active" if active else ""), dl[0][2], t, R)
        k0 = int(np.argmax(t >= a.tmin))
        for i in range(len(dl)):
            alive = R[:, i] >= 100
            last = len(t) if alive.all() else int(np.argmin(alive))
            sel = np.zeros(len(t), bool)
            sel[k0:last] = True
            d = dict(name=name, q=q, kind="active" if active else "absorbing", R0=dl[i][2], i=i, state=dl[i][3], t_end=float(t[-1]),
                     R_tmin=float(R[k0, i]), R_end=float(R[-1, i]), R_comp_end=float(Rc[-1, i]),
                     vanished_at=None if alive.all() else float(t[last]))
            if sel.sum() >= 4:
                d["dRdt"] = float(np.polyfit(t[sel], R[sel, i], 1)[0])
                d["dAdt"] = float(np.polyfit(t[sel], math.pi * R[sel, i] ** 2, 1)[0])
                d["R_mean"] = float(R[sel, i].mean())
            drops.append(d)
        if not a.quiet:
            print(f"{name:22s} q={q} R0={dl[0][2]:5.0f} n={len(dl):2d} t={t[-1]:.1e} rho_bulk {rb[1]:.4f}->{rb[-1]:.4f}  R(t_min): "
                  + " ".join(f"{x:4.0f}" for x in R[k0]) + "  R(end): " + " ".join(f"{x:4.0f}" for x in R[-1]))

    groups = defaultdict(list)
    for d in drops:
        groups[(d["q"], d["kind"], d["R0"])].append(d)
    print("\nby q and seeded radius: droplets, larger at the end than at t_min, vanished (radius below 100), mean radius at")
    print("t_min and at the end, mean dR/dt, and mean (dA/dt) / 2 pi  (A = pi R^2; errors: standard error over the droplets)")
    print(f"{'q':>8} {'R0':>5} {'n':>3} {'grew':>4} {'gone':>4} {'R(tmin)':>8} {'R(end)':>7} {'dR/dt (1e-4)':>15} {'dA/dt/2pi':>15} {'t_end':>8}")
    table = []
    for (q, kind, R0) in sorted(groups, key=lambda k: (k[1], k[0], k[2])):
        g = groups[(q, kind, R0)]
        n = len(g)
        grew = sum(d["R_end"] > d["R_tmin"] and d["vanished_at"] is None for d in g)
        gone = sum(d["vanished_at"] is not None for d in g)
        sl = np.array([d["dRdt"] for d in g if "dRdt" in d])
        da = np.array([d["dAdt"] for d in g if "dAdt" in d]) / (2 * math.pi)
        sem = lambda x: float(np.std(x, ddof=1) / math.sqrt(len(x))) if len(x) > 1 else float("nan")
        row = dict(q=q, kind=kind, R0=R0, n=n, grew=grew, vanished=gone, R_tmin=float(np.mean([d["R_tmin"] for d in g])),
                   R_end=float(np.mean([d["R_end"] for d in g])),
                   dRdt=float(sl.mean()) if len(sl) else None, dRdt_err=sem(sl) if len(sl) else None,
                   dAdt_2pi=float(da.mean()) if len(da) else None, dAdt_2pi_err=sem(da) if len(da) else None,
                   t_end=max(d["t_end"] for d in g))
        table.append(row)
        f1 = f"{row['dRdt'] * 1e4:+7.3f}({row['dRdt_err'] * 1e4:5.3f})" if len(sl) else "       -      "
        f2 = f"{row['dAdt_2pi']:+7.4f}({row['dAdt_2pi_err']:6.4f})" if len(da) else "       -       "
        print(f"{q:>8} {R0:5.0f} {n:3d} {grew:4d} {gone:4d} {row['R_tmin']:8.0f} {row['R_end']:7.0f} {f1:>15} {f2:>15} {row['t_end']:8.1e}"
              + ("  active droplets in the absorbing phase" if kind == "active" else ""))

    # per q: (dA/dt) / 2 pi = a R - D, every droplet one point
    fits = {}
    print("\nfit (dA/dt) / 2 pi = a R - D per q (every droplet one point, equal weights; flat-front speed for comparison)")
    for q in sorted(set(d["q"] for d in drops)):
        pts = np.array([(d["R_mean"], d["dAdt"] / (2 * math.pi)) for d in drops
                        if d["q"] == q and d["kind"] == "absorbing" and "dAdt" in d and d["R_mean"] > 150])
        if len(pts) < 6 or np.ptp(pts[:, 0]) < 200:
            continue
        A = np.vstack([pts[:, 0], -np.ones(len(pts))]).T
        coef, rss, *_ = np.linalg.lstsq(A, pts[:, 1], rcond=None)
        dof = len(pts) - 2
        s2 = float(rss[0]) / dof
        ea, eD = np.sqrt(np.diag(s2 * np.linalg.inv(A.T @ A)))
        aa, D = coef
        Rc = D / aa if aa > 0 else float("inf")
        fits[q] = dict(a=float(aa), a_err=float(ea), D=float(D), D_err=float(eD), R_c=float(Rc), points=len(pts))
        fl = f", flat front {flat[q]['v'] * 1e4:+.3f}e-4" if q in flat else ""
        print(f"  q = {q}: a = {aa * 1e4:+.3f}({ea * 1e4:.3f})e-4, D = {D:+.3f}({eD:.3f}), D / a = {Rc:.0f}, {len(pts)} droplets{fl}")
    if a.json:
        a.json.write_text(json.dumps(dict(tmin=a.tmin, flat=flat, groups=table, fits=fits, droplets=drops), indent=1))
    if a.fig:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        qs = sorted(set(c[0] for c in curves.values()))
        ncol = min(5, len(qs))
        nrow = (len(qs) + ncol - 1) // ncol
        fig, axes = plt.subplots(nrow, ncol, figsize=(3.3 * ncol, 3.3 * nrow), squeeze=False)
        for ax in axes.ravel()[len(qs):]:
            ax.axis("off")
        for ax, q in zip(axes.ravel(), qs):
            names = [n for n in curves if curves[n][0] == q]
            r0s = sorted(set(curves[n][1] for n in names))
            cm = plt.get_cmap("viridis")
            for n in names:
                _, R0, t, R = curves[n]
                c = cm(r0s.index(R0) / max(1, len(r0s) - 1) * 0.9)
                for i in range(R.shape[1]):
                    ax.plot(t / 1e6, R[:, i], color=c, lw=0.7, alpha=0.8)
            ax.set_title(f"q = {q}", fontsize=10)
            ax.set_xlabel("time (1e6 steps)")
            ax.set_ylim(0, None)
            ax.grid(alpha=0.3)
        for r in range(nrow):
            axes[r][0].set_ylabel("droplet radius (sites)")
        fig.tight_layout()
        fig.savefig(a.fig, dpi=130)


if __name__ == "__main__":
    main()
