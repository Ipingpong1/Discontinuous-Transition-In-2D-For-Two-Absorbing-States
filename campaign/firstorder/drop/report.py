"""Markdown tables of the second series for the README, from the JSON files of the analysis scripts.

    python3 report.py [--readme ../README.md]

Reads drop_summary.json, dropbig_summary.json (analyze_drop.py), fit_drop.json (fit_drop.py) and
quench_summary.json (analyze_quench.py) if present.  Prints the tables; with --readme they replace
the text between the lines "<!-- tables:begin -->" and "<!-- tables:end -->" of that file.
"""
import argparse
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ap = argparse.ArgumentParser()
ap.add_argument("--readme", type=Path)
a = ap.parse_args()


def load(name):
    p = HERE / name
    return json.loads(p.read_text()) if p.exists() else None


out = []
groups, flat = [], {}
for name, where in (("drop_summary.json", "workstation, 8192^2"), ("dropbig_summary.json", "cluster, 16384^2")):
    d = load(name)
    if d:
        for g in d["groups"]:
            g["where"] = where
        groups += d["groups"]
        for q, v in d["flat"].items():
            flat.setdefault(q, []).extend(v["values"])

ab = [g for g in groups if g.get("kind", "absorbing") == "absorbing"]
if ab:
    out.append("Absorbing droplets in the stationary active phase. 'grew': larger at the end of the run than at")
    out.append("t = 1e5 (2e5 on the cluster); 'gone': radius below 100 sites before the end; rates are means over the")
    out.append("droplets with their standard errors, A = pi R^2.")
    out.append("")
    out.append("| q | seeded radius | droplets | grew | gone | mean radius, start -> end | (dA/dt) / 2 pi | steps | lattice |")
    out.append("|---|---|---|---|---|---|---|---|---|")
    for g in sorted(ab, key=lambda g: (g["q"], g["R0"])):
        y = f"{g['dAdt_2pi']:+.3f}({g['dAdt_2pi_err']:.3f})" if g["dAdt_2pi"] is not None else "-"
        out.append(f"| {g['q']} | {g['R0']:.0f} | {g['n']} | {g['grew']} | {g['vanished']} | {g['R_tmin']:.0f} -> {g['R_end']:.0f} | "
                   f"{y} | {g['t_end']:.1e} | {g['where']} |")
    out.append("")
if flat:
    import math
    import numpy as np
    out.append("Flat fronts (bands of width 2000 of state 0 and of state 1 in one lattice, two fronts each):")
    out.append("speed of the absorbing phase, mean over the bands, in 1e-4 sites per step.")
    out.append("")
    out.append("| q | bands | front speed (1e-4) |")
    out.append("|---|---|---|")
    for q in sorted(flat):
        v = np.array(flat[q])
        e = v.std(ddof=1) / math.sqrt(len(v)) if len(v) > 1 else float("nan")
        out.append(f"| {q} | {len(v)} | {v.mean() * 1e4:+.2f}({e * 1e4:.2f}) |")
    out.append("")
fit = load("fit_drop.json")
if fit:
    lo, hi = fit["boot"]["lo"], fit["boot"]["hi"]
    out.append(f"Pooled fit of (dA/dt) / 2 pi = s (q* - q) R - D to {fit['n_droplets']} droplets and of the speed s (q* - q) to "
               f"{fit['n_bands']} bands:")
    out.append(f"s = {fit['s']:.2f} ({lo[0]:.2f} .. {hi[0]:.2f}), q* = {fit['qstar']:.6f} ({lo[1]:.6f} .. {hi[1]:.6f}), "
               f"D = {fit['D']:.3f} ({lo[2]:.3f} .. {hi[2]:.3f}); intervals: 68% of a bootstrap over the runs.")
    if "fates" in fit:
        f = fit["fates"]
        out.append(f"Fit of the integrated law to the final radii of all {f['n']} droplets seeded above 200 sites: s = {f['s']:.2f}, "
                   f"q* = {f['qstar']:.6f}, D = {f['D']:.3f}; it gives survival or disappearance correctly for {f['agree']} of {f['n']}.")
    out.append("")
    out.append("| q | flat-front speed s (q* - q) (1e-4) | critical radius D / [s (q* - q)] | 68% interval |")
    out.append("|---|---|---|---|")
    for q, v in sorted(fit["Rc"].items()):
        if v["a"] > 0:
            out.append(f"| {q} | {v['a'] * 1e4:+.2f} | {v['Rc']:.0f} | {v['lo']:.0f} .. {v['hi']:.0f} |")
        else:
            out.append(f"| {q} | {v['a'] * 1e4:+.2f} | none: every droplet shrinks | |")
    out.append("")
    if fit.get("active"):
        out.append("Active droplets in the absorbing phase (not used in the fit), against the same law with the sign of the")
        out.append("front speed reversed, (dA/dt) / 2 pi = -s (q* - q) R - D:")
        out.append("")
        out.append("| q | mean radius | droplets | (dA/dt) / 2 pi measured | predicted | critical radius predicted |")
        out.append("|---|---|---|---|---|---|")
        for v in fit["active"]:
            out.append(f"| {v['q']:.5f} | {v['R']:.0f} | {v['n']} | {v['y']:+.3f}({v['y_err']:.3f}) | {v['predicted']:+.3f} | {v['Rc_active']:.0f} |")
        out.append("")
act = [g for g in groups if g.get("kind") == "active"]
if act:
    out.append("Active droplets in the absorbing phase, fates:")
    out.append("")
    out.append("| q | seeded radius | droplets | grew | gone | mean radius, start -> end | steps |")
    out.append("|---|---|---|---|---|---|---|")
    for g in sorted(act, key=lambda g: (g["q"], g["R0"])):
        out.append(f"| {g['q']} | {g['R0']:.0f} | {g['n']} | {g['grew']} | {g['vanished']} | {g['R_tmin']:.0f} -> {g['R_end']:.0f} | {g['t_end']:.1e} |")
    out.append("")
qn = load("quench_summary.json")
if qn:
    out.append("Quenches from the stationary state of q = 0.04596 (16384^2 sites unless noted): time at which the bond density")
    out.append("has fallen to half, largest number of droplets of radius above 300 at one time, rate at which such")
    out.append("droplets appear (per site and step, until 30% of the lattice is absorbed), bond density of the active")
    out.append("phase outside the droplets while 3% to 70% of the lattice is absorbed (mean and scatter over the snapshots),")
    out.append("and the Avrami exponent of the droplet area fraction.")
    out.append("")
    out.append("| q | state | steps | half time | droplets R > 300 | rate R > 300 | active density during the decay | Avrami n | absorbed at the end |")
    out.append("|---|---|---|---|---|---|---|---|---|")
    for r in sorted(qn, key=lambda r: (r["q"], r["name"])):
        rate = r["rates"].get("300")
        th = f"{r['t_half']:.2e}" if r["t_half"] else "not reached"
        ra = f"{rate['rate']:.1e}" if rate else "-"
        act_ = f"{r['rho_act_during'][0]:.4f}({r['rho_act_during'][1]:.4f})" if "rho_act_during" in r else "-"
        av = f"{r['avrami_n']:.2f}" if "avrami_n" in r else "-"
        out.append(f"| {r['q']} | {r['name'].split('_')[-1]}{'' if r['L'] == 16384 else ', L = ' + str(r['L'])} | {r['t_end']:.1e} | {th} | "
                   f"{r.get('N_max_R300', '-')} | {ra} | {act_} | {av} | {r['X_end']:.3f} |")
    out.append("")
text = "\n".join(out)
print(text)
if a.readme:
    s = a.readme.read_text()
    b, e = "<!-- tables:begin -->", "<!-- tables:end -->"
    i, j = s.index(b) + len(b), s.index(e)
    a.readme.write_text(s[:i] + "\n" + text + "\n" + s[j:])
