"""Why does the flat-front zero lie below the droplet value of the reversal point? (2026-12-11)

    python3 an_gap.py > gap.log            # existing data only; writes gap.json

The zero of the flat-front speed (an_bands.py) is 0.8, 1.8 and 1.7e-6 below the reversal point of the
pooled droplet fit (s8_1_growth_law.py) at p = 1/2, p = 0.9 and r = 3/4.  Three questions:

A. Shared inputs.  Which source states feed both the new bands and the pooled droplets?
B. Droplet side.  (1) Fit of y = s (g* - g) R - D with a lower cut R_min on the mean radius: does g* move
   toward the front zero when small droplets are left out?  (2) The same fit with a next-order term,
   y = s (g* - g) R - D - E / R.  (3) Bootstrap over source states instead of lattices (runs that start
   from one state are resampled together).
C. Front side.  (1) Zero against t_min, down to the t_min of the droplets.  (2) Bootstrap in which a
   source state is resampled jointly at all values of g (an_bands.py resamples independently per g,
   although every state is used at every g).  (3) Bands of the dead and of the live state separately.
   (4) Correlation of the speeds of one state at neighboring g.  (5) Source states grouped by the g at
   which they were prepared (p = 0.9: 0.01202 and 0.01204; r = 3/4: 0.04350 and 0.04351): difference of
   the speeds at the same band g, and the shift of the zero it corresponds to (common slope).
"""
import collections
import json
import math
import re
import sys
from pathlib import Path

import numpy as np

OD = Path(__file__).resolve().parent.parent
S8 = OD.parent / "final" / "analysis" / "section8"
sys.path.insert(0, str(S8))
import s8_common as C  # noqa: E402

sys.path.insert(0, str(C.OLD))
import carve  # noqa: E402
from analyze_drop import band_widths  # noqa: E402

FRONT = {"r1": (0.0459398, 4e-7), "p09": (0.0120192, 4e-7), "r075": (0.0434921, 5e-7)}      # an_bands.py, bootstrap 68%
DROP_TASKS = {"r1": ["tasks_h2_drop.tsv", "tasks_h2_drop16.tsv"], "p09": ["tasks_lad_p09.tsv", "tasks_ladact2_p09.tsv"],
              "r075": ["tasks_lad_r075.tsv"]}
TMINS = {"r1": (1e5, 2e5, 3e5, 5e5, 1e6, 1.5e6), "p09": (1e5, 3e5, 5e5, 1e6),
         "r075": (4e5, 8e5, 1.33e6, 2e6, 2.67e6)}
BASE_TMIN = {"r1": 5e5, "p09": 5e5, "r075": 1.33e6}
res = {}


def src_of(key):
    m = {}
    for tf in DROP_TASKS[key]:
        for line in list(open(C.AN / tf))[1:]:
            f = line.rstrip("\n").split("\t")
            m[f[0]] = f[3].replace("fo:", "")
    return m


def fit4(dr):
    g = np.array([x["g"] for x in dr]); R = np.array([x["R"] for x in dr]); y = np.array([x["y"] for x in dr])
    g0 = g.mean()
    A = np.stack([R, -(g - g0) * R, -np.ones_like(R), -1 / R], axis=1)
    c, *_ = np.linalg.lstsq(A, y, rcond=None)
    return dict(s=c[1], gstar=g0 + c[0] / c[1], D=c[2], E=c[3], rms=float(np.sqrt(np.mean((y - A @ c) ** 2))))


def boot_by(func, dr, keyf, n=2000, seed=20261211):
    by = collections.defaultdict(list)
    for x in dr:
        by[keyf(x)].append(x)
    names = sorted(by); rng = np.random.default_rng(seed); acc = collections.defaultdict(list)
    for _ in range(n):
        d2 = [x for i in rng.choice(len(names), len(names)) for x in by[names[i]]]
        try:
            r = func(d2)
        except Exception:
            continue
        for k, v in r.items():
            if np.isfinite(v):
                acc[k].append(v)
    return {k: [float(np.percentile(v, 16)), float(np.percentile(v, 84))] for k, v in acc.items()}, len(names)


def se(iv):
    return (iv[1] - iv[0]) / 2


def zero(gl, v, e):
    w = 1 / e ** 2
    A = np.stack([gl - gl.mean(), np.ones_like(gl)], axis=1)
    cov = np.linalg.inv(A.T @ (A * w[:, None])); c = cov @ (A.T @ (w * v))
    return gl.mean() - c[1] / c[0], -c[0]


for key in ("r1", "p09", "r075"):
    out = res[key] = {}
    fz, fe = FRONT[key]
    print(f"\n================ {C.COND[key]['label']} ================")

    # ---------- A. shared source states
    src = src_of(key)
    dr = C.load(C.COND[key]["files"])
    dsrc = collections.Counter(src[x["name"]] for x in dr)
    bsrc = collections.Counter()
    for line in list(open(OD / "analysis" / f"tasks_fb_{key}.tsv"))[1:]:
        bsrc[line.split("\t")[3].replace("fo:", "")] += 1
    shared = sorted(set(dsrc) & set(bsrc))
    nsh = sum(dsrc[s] for s in shared)
    gsh = sorted({x["gs"] for x in dr if src[x["name"]] in shared}, key=float)
    print(f"A. source states: droplets of the pooled fit {len(dsrc)} states ({len(dr)} droplets), new bands {len(bsrc)} states; shared {len(shared)} states, "
          f"{nsh} droplets ({100 * nsh / len(dr):.0f}%), at g = {', '.join(gsh) if gsh else '-'}")
    out["shared"] = dict(drop_states=len(dsrc), band_states=len(bsrc), shared_states=len(shared), shared_droplets=nsh, droplets=len(dr), g=gsh)
    if shared:
        sub = [x for x in dr if src[x["name"]] not in shared]
        f = C.fit3(sub); b = C.boot(C.fit3, sub)
        print(f"   pooled fit without the droplets on shared states: n={len(sub)}  g*={C.fmt(f['gstar'], b['gstar'], 7)}  s={f['s']:.2f}  D={f['D']:.3f}")
        out["without_shared"] = dict(f, n=len(sub), intervals=b)

    # ---------- B. droplet side
    print("B1. pooled fit against the lower cut on the mean radius (bootstrap over lattices); difference to the front zero")
    out["rmin"] = {}
    for rmin in (200, 300, 400, 500, 600, 800, 1000):
        sub = C.load(C.COND[key]["files"], rmin=rmin)
        if len(sub) < 60 or len({x["gs"] for x in sub}) < 3:
            continue
        f = C.fit3(sub); b = C.boot(C.fit3, sub)
        d = f["gstar"] - fz; sd = math.hypot(se(b["gstar"]), fe)
        print(f"   R >= {rmin:4d}: n={len(sub):3d}  g*={C.fmt(f['gstar'], b['gstar'], 7)}  s={C.fmt(f['s'], b['s'], 2)}  D={C.fmt(f['D'], b['D'])}  "
              f"g* - front = {d * 1e6:+.1f}e-6 ({d / sd:+.1f} SE)")
        out["rmin"][str(rmin)] = dict(f, n=len(sub), intervals=b, minus_front=d, minus_front_se=d / sd)
    f3 = C.fit3(dr); f4 = fit4(dr); b4, _ = boot_by(fit4, dr, lambda x: x["name"])
    d = f4["gstar"] - fz; sd = math.hypot(se(b4["gstar"]), fe)
    print(f"B2. with a term -E/R (R >= 200, n={len(dr)}): E={C.fmt(f4['E'], b4['E'], 1)}  g*={C.fmt(f4['gstar'], b4['gstar'], 7)}  s={C.fmt(f4['s'], b4['s'], 2)}  "
          f"D={C.fmt(f4['D'], b4['D'])}  rms {f3['rms']:.4f} -> {f4['rms']:.4f};  g* - front = {d * 1e6:+.1f}e-6 ({d / sd:+.1f} SE)")
    out["fit4"] = dict(f4, intervals=b4, minus_front=d, minus_front_se=d / sd)
    f2 = C.fit2(dr, 1.0, fz)
    g = np.array([x["g"] for x in dr]); R = np.array([x["R"] for x in dr]); y = np.array([x["y"] for x in dr])
    rms2 = float(np.sqrt(np.mean((y - (f2["s"] * (fz - g) * R - f2["D"])) ** 2)))
    print(f"    g* held at the front zero: s={f2['s']:.2f} D={f2['D']:.3f}  rms {rms2:.4f} (free: {f3['rms']:.4f})")
    out["gstar_at_front"] = dict(f2, rms=rms2, rms_free=f3["rms"])
    bl = C.boot(C.fit3, dr); bs, ns = boot_by(C.fit3, dr, lambda x: src[x["name"]])
    print(f"B3. error of g* of the pooled fit: bootstrap over lattices {se(bl['gstar']):.1e} ({len({x['name'] for x in dr})} lattices), "
          f"over source states {se(bs['gstar']):.1e} ({ns} states)")
    out["boot_states"] = dict(lattices=bl["gstar"], states=bs["gstar"], n_states=ns)

    # ---------- C. front side
    runs = collections.defaultdict(dict)        # g -> state -> list of (t, W, absorbing state of the band)
    for line in list(open(OD / "analysis" / f"tasks_fb_{key}.tsv"))[1:]:
        name, gq, L, s_, T, snap, seed, discs = line.rstrip("\n").split("\t")
        dl = carve.parse_discs(discs)
        if dl[0][0] != "band" or not (OD / "out" / f"{name}.blk.npz").exists():
            continue
        st = s_.replace("fo:", "")
        t, W, rb = band_widths(OD / "out" / f"{name}.blk.npz", dl)
        runs[gq].setdefault(st, []).append((t, W[:, 0], int(dl[0][3])))
    gs_ = sorted(runs, key=float); gl = np.array([float(x) for x in gs_])
    states = sorted(set.intersection(*[set(runs[q]) for q in gs_]))
    print(f"C. {sum(len(b) for q in gs_ for b in runs[q].values())} bands, {len(states)} source states used at every g ({', '.join(gs_)})")

    def speeds(tmin, tmax=None, which=None):
        """state -> array over g of the mean speed of its bands (which: None, or the absorbing state 0 / 1)."""
        sp = {}
        for st in states:
            row = []
            for q in gs_:
                v = []
                for t, W, a in runs[q][st]:
                    if which is not None and a != which:
                        continue
                    sel = (t >= tmin) if tmax is None else ((t >= tmin) & (t <= tmax))
                    v.append(np.polyfit(t[sel], W[sel], 1)[0] / 2)
                row.append(np.mean(v))
            sp[st] = np.array(row)
        return sp

    def zero_of(sp, n=2000):
        M = np.array([sp[s] for s in states])
        e = M.std(axis=0, ddof=1) / math.sqrt(len(M))
        z, s = zero(gl, M.mean(axis=0), e)
        rng = np.random.default_rng(1); zj = []
        for _ in range(n):
            pick = rng.integers(0, len(M), len(M))
            zj.append(zero(gl, M[pick].mean(axis=0), e)[0])
        return z, s, np.percentile(zj, [16, 84]), M

    out["tmin"] = {}
    print("C1. zero against t_min (weighted line through all values; error: bootstrap, each state resampled jointly at all g)")
    for tmin in TMINS[key]:
        z, s, iv, M = zero_of(speeds(tmin))
        print(f"   t_min = {tmin:8.3g}: zero {z:.7f} [{iv[0]:.7f}, {iv[1]:.7f}]  slope {s:.2f}")
        out["tmin"][f"{tmin:g}"] = dict(zero=z, joint=[float(iv[0]), float(iv[1])], slope=s)
    T = max(t[-1] for q in gs_ for b in runs[q].values() for t, _, _ in b)
    print("    zero from three disjoint time windows:")
    out["windows"] = {}
    edges = np.linspace(TMINS[key][0], T, 4)
    for a, b_ in zip(edges[:-1], edges[1:]):
        z, s, iv, M = zero_of(speeds(a, b_))
        print(f"   {a:8.3g} to {b_:8.3g}: zero {z:.7f} [{iv[0]:.7f}, {iv[1]:.7f}]  slope {s:.2f}")
        out["windows"][f"{a:g}-{b_:g}"] = dict(zero=z, joint=[float(iv[0]), float(iv[1])], slope=s)
    z, s, iv, M = zero_of(speeds(BASE_TMIN[key]))
    print(f"C2. base t_min = {BASE_TMIN[key]:g}: zero {z:.7f}, joint bootstrap [{iv[0]:.7f}, {iv[1]:.7f}] (half width {se(iv):.1e}; an_bands.py, independent per g: {fe:.0e})")
    out["joint"] = dict(zero=z, joint=[float(iv[0]), float(iv[1])])
    cc = np.corrcoef(M.T)
    off = cc[np.triu_indices(len(gl), 1)]
    print(f"C4. correlation over states of the speeds at different g: {', '.join(f'{x:+.2f}' for x in off)} (mean {off.mean():+.2f}; "
          f"about +-{1 / math.sqrt(len(M)):.2f} expected for independent speeds)")
    out["corr"] = [float(x) for x in off]
    for which, lab in ((0, "bands of the dead state"), (1, "bands of the live state")):
        z, s, iv, M2 = zero_of(speeds(BASE_TMIN[key], which=which))
        print(f"C3. {lab}: zero {z:.7f} [{iv[0]:.7f}, {iv[1]:.7f}]")
        out[f"absorbing_{which}"] = dict(zero=z, joint=[float(iv[0]), float(iv[1])])
    s_all = zero_of(speeds(BASE_TMIN[key]))[1]
    sd, sl = speeds(BASE_TMIN[key], which=0), speeds(BASE_TMIN[key], which=1)
    dd = np.array([sd[s] - sl[s] for s in states]).mean(axis=1)            # paired over states, mean over g
    dm, de = dd.mean(), dd.std(ddof=1) / math.sqrt(len(dd))
    print(f"    dead minus live, paired over states: speed {dm * 1e4:+.3f}({de * 1e4:.3f})e-4, zero {dm / s_all * 1e6:+.2f}({de / s_all * 1e6:.2f})e-6 ({dm / de:+.1f} SE); zero by symmetry")
    out["dead_minus_live"] = dict(speed=dm, err=de, zero_shift=dm / s_all, zero_shift_err=de / s_all)
    srcq = {s: re.search(r"_g([0-9.]+)_L", s).group(1) for s in states}
    groups = sorted(set(srcq.values()), key=float)
    if len(groups) > 1:
        sp = speeds(BASE_TMIN[key])
        A = np.array([sp[s] for s in states if srcq[s] == groups[0]]); B = np.array([sp[s] for s in states if srcq[s] == groups[-1]])
        d = B.mean(axis=0) - A.mean(axis=0); e = np.sqrt(A.var(axis=0, ddof=1) / len(A) + B.var(axis=0, ddof=1) / len(B))
        w = 1 / e ** 2; dm = float((d * w).sum() / w.sum()); de = 1 / math.sqrt(w.sum())
        za = zero_of(A.mean(axis=0)[None, :].repeat(2, 0))[0] if False else None
        MA = {s: sp[s] for s in states if srcq[s] == groups[0]}
        eA = A.std(axis=0, ddof=1) / math.sqrt(len(A)); zA = zero(gl, A.mean(axis=0), eA)[0]
        eB = B.std(axis=0, ddof=1) / math.sqrt(len(B)); zB = zero(gl, B.mean(axis=0), eB)[0]
        print(f"C5. source states prepared at {groups[-1]} ({len(B)}) against {groups[0]} ({len(A)}), same band g: speed difference per g "
              + " ".join(f"{x * 1e4:+.2f}({y * 1e4:.2f})" for x, y in zip(d, e)) + f" e-4; weighted mean {dm * 1e4:+.3f}({de * 1e4:.3f})e-4 ({dm / de:+.1f} SE)")
        print(f"    as a shift of the zero (common slope {s_all:.2f}): {dm / s_all * 1e6:+.2f}({de / s_all * 1e6:.2f})e-6;  separate lines: zero {zA:.7f} ({groups[0]}), {zB:.7f} ({groups[-1]})")
        d0 = zA - FRONT[key][0]
        print(f"    zero of the states prepared at {groups[0]} alone: {zA:.7f}; droplets minus this zero: {(C.fit3(dr)['gstar'] - zA) * 1e6:+.1f}e-6")
        out["by_source"] = dict(groups=groups, n=[len(A), len(B)], speed_diff=dm, err=de, zero_shift=dm / s_all, zero_shift_err=de / s_all, zero_low=zA, zero_high=zB)
json.dump(res, open(OD / "analysis" / "gap.json", "w"), indent=1, default=float)
