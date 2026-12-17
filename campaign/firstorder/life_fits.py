"""Second stage of the lifetime analysis (campaigns lifeA, lifeB, lifeC): what the growth of the
lifetime with lattice size can and cannot distinguish.

    python3 life_fits.py lifeA lifeB lifeC [--thr 0.14] [--json life_fits.json]

Uses the lifetimes of life_reduce.py (first recorded time with bond density below --thr; censoring
at the end of the run).  Parts:

  1. plateau    bond density of the active phase before the decay (mean over each run's records
                between 20% and 80% of its lifetime or censoring time), per (q, L)
  2. shape      for groups in which every run decayed: mean / median (exponential: 1.443),
                coefficient of variation (1), shortest lifetime / mean (1/n), and a
                Kolmogorov-Smirnov test against an exponential with the fitted mean (p by simulation)
  3. descent    time from the last record with the bond density above 0.28 (the plateau) to the
                decay, median over the runs that decayed, per (q, L)
  4. fits       maximum likelihood for exponentially distributed lifetimes with censoring: a group
                with k events in the exposure E (sum of lifetimes and censoring times) contributes
                k ln(1/tau) - E/tau.  Goodness of fit: the Poisson deviance
                2 sum [k ln(k tau / E) - (k - E/tau)], to be compared with the degrees of freedom.
                Per q, with L >= --lmin values 64, 128, 192:
                  exp        ln tau = a + c L
                  power      ln tau = a + z ln L
                  voter      ln tau = a + ln(L^2 ln L)
                  voter*exp  ln tau = a + ln(L^2 ln L) + c L
                  power*exp  ln tau = a + b ln L + c L
                All three q together:
                  strip      ln tau = a + b ln L + c L + d (q - 0.04594) L^2
                  strip-w    the same with (q - 0.04594) L^w, w free
                  collapse   ln tau = ln(L^2 ln L) + g0 + g1 x + g2 x^2,  x = (q - qc) L^2, qc free
                             (finite-size scaling at a generalized-voter point with nu = 1/2)
"""
import argparse
import json
import math
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

import life_reduce as lr

HERE = Path(__file__).resolve().parent
QREF = 0.04594


def read_series(path):
    t, rho = [], []
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            w = line.split()
            if len(w) == 5:
                t.append(float(w[0]))
                rho.append(float(w[2]))
    return np.array(t), np.array(rho)


def deviance(k, E, lntau):
    lam = E * np.exp(-lntau)
    with np.errstate(divide="ignore", invalid="ignore"):
        term = np.where(k > 0, k * np.log(k / lam), 0.0)
    return 2 * float(np.sum(term - (k - lam)))


def fit(model, p0, k, E, *x):
    f = lambda p: deviance(k, E, model(p, *x))
    best = None
    for scale in (1.0, 0.3, 3.0):
        r = minimize(f, np.array(p0) * scale if scale != 1.0 else p0, method="Nelder-Mead",
                     options=dict(xatol=1e-10, fatol=1e-10, maxiter=40000, maxfev=40000))
        r = minimize(f, r.x, method="Nelder-Mead", options=dict(xatol=1e-12, fatol=1e-12, maxiter=40000, maxfev=40000))
        if best is None or r.fun < best.fun:
            best = r
    return best.x, best.fun


def errors(model, p, k, E, *x):
    """Standard errors from the curvature of the deviance (numerical Hessian)."""
    p = np.array(p, float)
    n = len(p)
    h = np.maximum(1e-4 * np.abs(p), 1e-7)
    f = lambda q: deviance(k, E, model(q, *x)) / 2
    H = np.zeros((n, n))
    for i in range(n):
        for j in range(i, n):
            pp, pm, mp, mm = p.copy(), p.copy(), p.copy(), p.copy()
            pp[i] += h[i]; pp[j] += h[j]
            pm[i] += h[i]; pm[j] -= h[j]
            mp[i] -= h[i]; mp[j] += h[j]
            mm[i] -= h[i]; mm[j] -= h[j]
            H[i, j] = H[j, i] = (f(pp) - f(pm) - f(mp) + f(mm)) / (4 * h[i] * h[j])
    try:
        return np.sqrt(np.diag(np.linalg.inv(H)))
    except np.linalg.LinAlgError:
        return np.full(n, np.nan)


def ks_exp(x, rng, nsim=4000):
    x = np.sort(np.asarray(x, float))
    n = len(x)

    def stat(v):
        c = 1 - np.exp(-v / v.mean())
        i = np.arange(1, n + 1)
        return max(np.max(i / n - c), np.max(c - (i - 1) / n))

    d = stat(x)
    sims = np.array([stat(np.sort(rng.exponential(1.0, n))) for _ in range(nsim)])
    return d, float(np.mean(sims >= d))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("campaigns", nargs="+")
    ap.add_argument("--thr", type=float, default=0.14)
    ap.add_argument("--json", type=Path)
    a = ap.parse_args()
    rng = np.random.default_rng(20261121)
    G = defaultdict(lambda: dict(times=[], events=[], plateau=[], collapse=[]))
    for c in a.campaigns:
        for p in sorted((HERE / c / "out").glob("life_q*_L*_s*.txt")):
            m = lr.NAME.match(p.stem)
            if not m:
                continue
            g = G[(m["q"], int(m["L"]))]
            t, ev, _ = lr.read_run(p, a.thr)
            g["times"].append(t)
            g["events"].append(ev)
            ts, rho = read_series(p)
            w = (ts >= 0.2 * t) & (ts <= 0.8 * t)
            if w.sum() >= 5:
                g["plateau"].append(float(rho[w].mean()))
            if ev:
                up = np.nonzero((ts < t) & (rho > 0.28))[0]
                if len(up):
                    g["collapse"].append(float(t - ts[up[-1]]))
    keys = sorted(G, key=lambda k: (k[0], k[1]))
    out = dict(threshold=a.thr, groups=[], fits={})

    print(f"threshold rho < {a.thr}\n")
    print("1-3. plateau density, shape of the lifetime distribution, duration of the final descent")
    print(f"{'q':>8} {'L':>4} {'ev':>3} {'plateau':>9} {'+-':>7} | {'mean/med':>8} {'CV':>5} {'min/mean':>8} {'KS p':>5} | {'descent':>9}")
    for q, L in keys:
        g = G[(q, L)]
        t, ev = np.array(g["times"]), np.array(g["events"])
        pl = np.array(g["plateau"])
        row = dict(q=q, L=L, n=len(t), events=int(ev.sum()), exposure=float(t.sum()),
                   plateau=float(pl.mean()), plateau_err=float(pl.std(ddof=1) / math.sqrt(len(pl))),
                   descent_median=float(np.median(g["collapse"])) if g["collapse"] else None)
        shape = "        -     -        -     -"
        if ev.all():
            d, pks = ks_exp(t, rng)
            row.update(mean_over_median=float(t.mean() / np.median(t)), cv=float(t.std(ddof=1) / t.mean()),
                       min_over_mean=float(t.min() / t.mean()), ks_p=pks)
            shape = f"{row['mean_over_median']:8.2f} {row['cv']:5.2f} {row['min_over_mean']:8.3f} {pks:5.2f}"
        out["groups"].append(row)
        col = f"{row['descent_median']:9.3g}" if row["descent_median"] is not None else "        -"
        print(f"{q:>8} {L:4d} {row['events']:3d} {row['plateau']:9.5f} {row['plateau_err']:7.5f} | {shape} | {col}")

    rows = out["groups"]
    qv = np.array([float(r["q"]) for r in rows])
    Lv = np.array([r["L"] for r in rows], float)
    kv = np.array([r["events"] for r in rows], float)
    Ev = np.array([r["exposure"] for r in rows])
    voter = lambda L: np.log(L ** 2 * np.log(L))

    single = {
        "exp": (lambda p, L: p[0] + p[1] * L, [8.0, 0.02]),
        "power": (lambda p, L: p[0] + p[1] * np.log(L), [-5.0, 4.0]),
        "voter": (lambda p, L: p[0] + voter(L), [1.0]),
        "voter*exp": (lambda p, L: p[0] + voter(L) + p[1] * L, [0.0, 0.01]),
        "power*exp": (lambda p, L: p[0] + p[1] * np.log(L) + p[2] * L, [0.0, 2.0, 0.01]),
    }
    print("\n4. fits per q (deviance / degrees of freedom; parameters)")
    for q in sorted(set(r["q"] for r in rows)):
        for lmin in (64, 128, 192):
            s = (qv == float(q)) & (Lv >= lmin)
            line = f"q = {q}, L >= {lmin:3d} ({int(s.sum())} sizes):"
            for name, (model, p0) in single.items():
                p, dev = fit(model, p0, kv[s], Ev[s], Lv[s])
                e = errors(model, p, kv[s], Ev[s], Lv[s])
                out["fits"][f"{q}/{lmin}/{name}"] = dict(par=[float(x) for x in p], err=[float(x) for x in e],
                                                         deviance=dev, dof=int(s.sum()) - len(p))
                par = ""
                if name == "exp":
                    par = f" c={p[1]:.4f}({e[1]:.4f})"
                elif name == "power":
                    par = f" z={p[1]:.2f}({e[1]:.2f})"
                elif name == "voter*exp":
                    par = f" c={p[1]:.4f}({e[1]:.4f})"
                elif name == "power*exp":
                    par = f" b={p[1]:.2f}({e[1]:.2f}) c={p[2]:.4f}({e[2]:.4f})"
                line += f"\n    {name:10s} {dev:7.1f}/{int(s.sum()) - len(p)}{par}"
            print(line)

    joint = {
        "strip": (lambda p, q, L: p[0] + p[1] * np.log(L) + p[2] * L + p[3] * 1e4 * (q - QREF) * L ** 2 / 1e4,
                  [0.0, 2.0, 0.01, 0.2]),
        "strip-w": (lambda p, q, L: p[0] + p[1] * np.log(L) + p[2] * L + p[3] * 1e4 * (q - QREF) * (L / 256.0) ** p[4],
                    [0.0, 2.0, 0.01, 1.3, 2.0]),
        "collapse": (lambda p, q, L: voter(L) + p[0] + p[1] * (q - QREF + p[3] * 1e-4) * L ** 2
                     + p[2] * ((q - QREF + p[3] * 1e-4) * L ** 2) ** 2, [0.0, 0.2, 0.0, 1.0]),
    }
    print("\n   all three q together")
    for lmin in (64, 128, 192):
        s = Lv >= lmin
        for name, (model, p0) in joint.items():
            p, dev = fit(model, p0, kv[s], Ev[s], qv[s], Lv[s])
            e = errors(model, p, kv[s], Ev[s], qv[s], Lv[s])
            out["fits"][f"joint/{lmin}/{name}"] = dict(par=[float(x) for x in p], err=[float(x) for x in e],
                                                       deviance=dev, dof=int(s.sum()) - len(p))
            if name == "strip":
                par = f"b={p[1]:.2f}({e[1]:.2f}) c={p[2]:.4f}({e[2]:.4f}) d={p[3]:.3f}({e[3]:.3f})"
            elif name == "strip-w":
                par = f"b={p[1]:.2f}({e[1]:.2f}) c={p[2]:.4f}({e[2]:.4f}) w={p[4]:.2f}({e[4]:.2f})"
            else:
                par = (f"g1={p[1]:.3f}({e[1]:.3f}) g2={p[2]:.2e}({e[2]:.1e}) "
                       f"qc={QREF - p[3] * 1e-4:.6f}({e[3] * 1e-4:.6f})")
            print(f"   L >= {lmin:3d} ({int(s.sum())} groups) {name:9s} {dev:7.1f}/{int(s.sum()) - len(p)}  {par}")
    if a.json:
        a.json.write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
