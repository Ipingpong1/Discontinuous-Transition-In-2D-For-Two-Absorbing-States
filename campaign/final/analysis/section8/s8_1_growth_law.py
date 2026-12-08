"""Section 8, task 1: the growth law of seeded droplets (reproduces Section 2 of the plan).

    python3 s8_1_growth_law.py            # writes s8_1_growth_law.json, prints the tables

For p = 1/2, r = 1: H2 alone, the November series (droplets + 24 cut bands, the manuscript's fit), the
joint fit, bands alone, cuts in R and in q (three free parameters, and with the reversal point held at
the H2 value), per-q fits and critical radii, active patches.  For the three new conditions: pooled
fit, per-q fits, active patches (r = 3/4 included, with the complete ladder).  Counts: fraction of
droplets larger at the end than at t_min against the seeded radius, and the radius R_50 at which half
grow (logistic fit in ln R0, maximum likelihood).
"""
import collections
import math

import numpy as np
from scipy.optimize import minimize

import s8_common as C

res = {}
QL = [0.04588, 0.04590, 0.04592, 0.04593]


def row(label, dr, sign=1.0, bands=(), glist=()):
    f = C.fit3(dr, sign, bands)
    b = C.boot((lambda d, bb: C.fit3(d, sign, bb)) if len(bands) else (lambda d: C.fit3(d, sign)), dr, bands)
    f["Rc"] = {f"{g:g}": f["D"] / (f["s"] * abs(f["gstar"] - g)) for g in glist}
    f.update(n=len(dr), lattices=len({x["name"] for x in dr}), bands=len(bands), intervals=b)
    print(f"{label:44s} n={len(dr):3d}/{f['lattices']:3d} lat  s={C.fmt(f['s'], b['s'], 2)}  g*={C.fmt(f['gstar'], b['gstar'], 7)}  "
          f"D={C.fmt(f['D'], b['D'])}  D/s={f['D'] / f['s']:.5f}  rms={f['rms']:.3f}  Rc: "
          + ", ".join(f"{v:.0f}" for v in f["Rc"].values()))
    return f


print("== p = 1/2, r = 1: data sets ==")
new = C.load(C.COND["r1"]["files"]); old = C.load(C.OLD_FILES); ob = C.load_bands(C.OLD_FILES)
r1 = res["r1"] = {}
r1["H2"] = row("H2 droplets", new, glist=QL)
r1["old_drops"] = row("old droplets alone", old, glist=QL)
r1["old_drops_bands"] = row("old droplets + 24 bands (manuscript)", old, bands=ob, glist=QL)
r1["H2_bands"] = row("H2 droplets + old bands", new, bands=ob, glist=QL)
r1["all_drops"] = row("all droplets, no bands", old + new, glist=QL)
r1["all_drops_bands"] = row("all droplets + bands", old + new, bands=ob, glist=QL)
gb = np.array([b["g"] for b in ob]); vb = np.array([b["v"] for b in ob])
r1["bands_alone"] = {}
for lab, lim in (("all", 1), ("|dq| <= 6e-5", 6.1e-5), ("|dq| <= 3e-5", 3.1e-5)):
    m = np.abs(gb - 0.04594) <= lim
    p, cov = np.polyfit(gb[m] - 0.04594, vb[m], 1, cov=True)
    z = 0.04594 - p[1] / p[0]
    J = np.array([p[1] / p[0] ** 2, -1 / p[0]])
    r1["bands_alone"][lab] = dict(n=int(m.sum()), s=-p[0], s_err=math.sqrt(cov[0, 0]), zero=z, zero_err=math.sqrt(J @ cov @ J))
    print(f"bands alone, {lab:13s}: n={m.sum():2d} slope={-p[0]:.2f}({math.sqrt(cov[0, 0]):.2f}) zero={z:.7f}({math.sqrt(J @ cov @ J):.1e})")

print("\n== cuts of H2 (three free parameters; then with g* held at the H2 value) ==")
gs0, s0 = r1["H2"]["gstar"], r1["H2"]["s"]
r1["cuts"] = {}
cuts = [("R < 600", dict(rmax=600)), ("R >= 600", dict(rmin=600)), ("R >= 400", dict(rmin=400)),
        ("q <= 0.04593", dict(gsel=lambda g: g < 0.045935)), ("q >= 0.04594", dict(gsel=lambda g: g > 0.045935))]
for lab, kw in cuts:
    for setn, files in (("H2", C.COND["r1"]["files"]), ("old", C.OLD_FILES)):
        sub = C.load(files, **kw)
        if len(sub) < 20:
            continue
        f = row(f"{setn}, {lab}", sub)
        f2 = C.fit2(sub, 1.0, gs0); b2 = C.boot(lambda d: C.fit2(d, 1.0, gs0), sub)
        f1 = C.fit1(sub, 1.0, gs0, s0); b1 = C.boot(lambda d: C.fit1(d, 1.0, gs0, s0), sub)
        print(f"{'':44s} g* fixed: s={C.fmt(f2['s'], b2['s'], 2)} D={C.fmt(f2['D'], b2['D'])};  g*, s fixed: D={C.fmt(f1['D'], b1['D'])}")
        r1["cuts"][f"{setn}, {lab}"] = dict(free=f, gstar_fixed=dict(f2, intervals=b2), gstar_s_fixed=dict(f1, intervals=b1))


def counts(files, kind):
    g = collections.defaultdict(lambda: [0, 0, 0])
    for x in C.load_all(files, kind):
        k = (x["q"], x["R0"])
        g[k][0] += 1
        g[k][1] += int(x["R_end"] > x["R_tmin"] and x["vanished_at"] is None)
        g[k][2] += int(x["vanished_at"] is not None)
    return g


def r50(cnt, gs):
    """Radius at which half of the droplets grow: logistic in ln R0, maximum likelihood."""
    pts = sorted((R0, n, k) for (q, R0), (n, k, _) in cnt.items() if q == gs)
    if len(pts) < 3 or all(k == 0 for _, _, k in pts) or all(k == n for _, n, k in pts):
        return None
    R = np.array([p[0] for p in pts]); n = np.array([p[1] for p in pts]); k = np.array([p[2] for p in pts])

    def nll(par):
        z = par[1] * (np.log(R) - par[0])
        return float(np.sum(n * np.logaddexp(0, z) - k * z))
    best = min((minimize(nll, [math.log(R0), w], method="Nelder-Mead") for R0 in (R[len(R) // 2], R[1], R[-2]) for w in (3.0, 8.0)),
               key=lambda o: o.fun)
    # profile likelihood interval of ln R50 (delta nll = 0.5)
    grid = np.linspace(best.x[0] - 1.0, best.x[0] + 1.0, 801)
    prof = np.array([minimize(lambda w: nll([m, w[0]]), [best.x[1]], method="Nelder-Mead").fun for m in grid])
    ok = grid[prof < best.fun + 0.5]
    return dict(R50=float(math.exp(best.x[0])), lo=float(math.exp(ok[0])), hi=float(math.exp(ok[-1])), width=float(best.x[1]),
                points=[(float(a), int(b), int(c)) for a, b, c in pts])


def condition(key, extra_rows=()):
    c = C.COND[key]; out = res.setdefault(key, {})
    print(f"\n== {c['label']} ==")
    dr = C.load(c["files"]); da = C.load(c["files"], "active")
    glist = sorted({x["g"] for x in dr})
    out["absorbing"] = row("absorbing droplets, pooled", dr, glist=glist)
    gstar, s = out["absorbing"]["gstar"], out["absorbing"]["s"]
    for lab, sel in extra_rows:
        sub = [x for x in dr if sel(x["g"])]
        out[lab] = row("  " + lab, sub, glist=sorted({x["g"] for x in sub}))
    out["active"] = row("active patches, own fit", da, -1.0, glist=sorted({x["g"] for x in da}))
    out["active"]["gstar_minus_absorbing"] = out["active"]["gstar"] - gstar
    # is the difference of the two reversal points resolved?  bootstrap of the difference (independent sets)
    ba = np.array(C.boot(lambda d: C.fit3(d, 1.0), dr, n=1000)["gstar"]); bp = np.array(C.boot(lambda d: C.fit3(d, -1.0), da, n=1000)["gstar"])
    sig = math.hypot((ba[1] - ba[0]) / 2, (bp[1] - bp[0]) / 2)
    out["active"]["gstar_difference_sigma"] = out["active"]["gstar_minus_absorbing"] / sig
    print(f"{'':44s} g*(active) - g*(absorbing) = {out['active']['gstar_minus_absorbing']:+.2e} ({out['active']['gstar_minus_absorbing'] / sig:+.1f} combined sigma)")
    pq = out["perq"] = C.perq(dr)
    cnt = counts(c["files"], "absorbing"); cnta = counts(c["files"], "active")
    out["R50"] = {}
    print("  per value of g:  a (1e-4)      D           D/a   R_c (g* - g)   | R50 from counts [68%]   R50 (g* - g) | growing/seeded by radius")
    for gs in sorted({q for q, _ in cnt}, key=float):
        p = pq.get(gs); h = r50(cnt, gs); out["R50"][gs] = h
        dg = gstar - float(gs)
        line = f"  g = {gs:9s}"
        if p:
            p["Rc_dg"] = p["Rc"] * dg if p["a"] > 0 else None
            line += f" {p['a'] * 1e4:+6.2f}({p['a_err'] * 1e4:.2f})  {p['D']:.3f}({p['D_err']:.3f})  " + (f"{p['Rc']:6.0f}  {p['Rc_dg']:.4f}" if p["a"] > 2 * p["a_err"] else "     -       - ")
        else:
            line += " " * 46
        line += f"  | {h['R50']:6.0f} [{h['lo']:.0f}, {h['hi']:.0f}]  {h['R50'] * dg:.4f}" if h else "  |            -              "
        line += "  | " + " ".join(f"{k}/{n}" for (q, R0), (n, k, _) in sorted(cnt.items(), key=lambda t: t[0][1]) if q == gs)
        print(line)
    out["counts"] = {f"{q}_{R0:g}": v for (q, R0), v in cnt.items()}
    out["counts_active"] = {f"{q}_{R0:g}": v for (q, R0), v in cnta.items()}
    out["R50_active"] = {}
    for gs in sorted({q for q, _ in cnta}, key=float):
        h = r50(cnta, gs); out["R50_active"][gs] = h
        dg = float(gs) - gstar
        pred = out["absorbing"]["D"] / (s * dg); own = out["active"]["D"] / (out["active"]["s"] * (float(gs) - out["active"]["gstar"]))
        print(f"  active, g = {gs}: R50 = " + (f"{h['R50']:.0f} [{h['lo']:.0f}, {h['hi']:.0f}]" if h else "-")
              + f"; predicted by the absorbing law {pred:.0f}, by the patches' own fit {own:.0f}; growing/seeded "
              + " ".join(f"{k}/{n}" for (q, R0), (n, k, _) in sorted(cnta.items(), key=lambda t: t[0][1]) if q == gs))
    # at and above the reversal: how many absorbing droplets count as grown
    ab = [(q, n, k) for (q, R0), (n, k, _) in cnt.items() if float(q) >= gstar - 1.5e-6]
    out["at_or_above_reversal"] = {q: [sum(k for qq, n, k in ab if qq == q), sum(n for qq, n, k in ab if qq == q)] for q in sorted({a[0] for a in ab})}
    print("  absorbing droplets counted as grown at the reversal (within 1.5e-6) or above, grown / seeded:", out["at_or_above_reversal"])
    return out


condition("r1")
condition("p09")
condition("eta", extra_rows=[("without eta = 0.012835", lambda g: abs(g - 0.012835) > 1e-7)])
condition("r075")

print("\n== p = 1/2: old active patches, far disks excluded (R >= 200) ==")
oa = C.load(C.OLD_FILES, "active"); na = C.load(C.COND["r1"]["files"], "active")
r1["active_old"] = row("active patches, old series (7 lattices: not usable alone)", oa, -1.0) if len(oa) > 10 else None
r1["active_all"] = row("active patches, old + H2", oa + na, -1.0)

print("\n== change of the r = 3/4 fit with the last run (g0.043495_R800_s3) ==")
import json
oldsum = C.AN / "lad_r075_summary.json"
for kind, sign in (("absorbing", 1.0), ("active", -1.0)):
    a = C.fit3(C.load([oldsum], kind), sign); b = C.fit3(C.load(C.COND["r075"]["files"], kind), sign)
    print(f"  {kind}: before s={a['s']:.4f} g*={a['gstar']:.8f} D={a['D']:.5f} (n={len(C.load([oldsum], kind))});  now s={b['s']:.4f} g*={b['gstar']:.8f} D={b['D']:.5f} (n={len(C.load(C.COND['r075']['files'], kind))})")
    res["r075"][f"{kind}_before_last_run"] = a
C.dump(res, C.HERE / "s8_1_growth_law.json")
