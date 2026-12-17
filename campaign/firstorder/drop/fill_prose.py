"""Fill the numbers of prose.md from the JSON files and put the text into the README.

    python3 fill_prose.py [--readme ../README.md]

Placeholders (capital words) of prose.md are replaced by values computed from drop_summary.json,
dropbig_summary.json, fit_drop.json, rate_fit.json; ACTIVETEXT and Q90TEXT come from the files
prose_active.txt and prose_q90.txt.  The result replaces the text between "<!-- prose:begin -->"
and "<!-- prose:end -->" of the README; without --readme it is printed.
"""
import argparse
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ap = argparse.ArgumentParser()
ap.add_argument("--readme", type=Path)
a = ap.parse_args()
J = lambda n: json.loads((HERE / n).read_text())
groups = [g for n in ("drop_summary.json", "dropbig_summary.json") for g in J(n)["groups"] if g.get("kind", "absorbing") == "absorbing"]
fit, rate = J("fit_drop.json"), J("rate_fit.json")


def count(sel):
    g = [x for x in groups if sel(x)]
    return sum(x["grew"] for x in g), sum(x["n"] for x in g), sum(x["vanished"] for x in g)


def frac(sel):
    k, n, _ = count(sel)
    return f"{k} of {n}"


def fates(q):
    g = sorted([x for x in groups if x["q"] == q], key=lambda x: x["R0"])
    merged = {}
    for x in g:
        k, n = merged.get(x["R0"], (0, 0))
        merged[x["R0"]] = (k + x["grew"], n + x["n"])
    return ", ".join(f"{k} of {n} (radius {R:.0f})" for R, (k, n) in sorted(merged.items())) + "."


def marg(q, R0):
    g = [x for x in groups if x["q"] == q and x["R0"] == R0 and x["dAdt_2pi"] is not None]
    return f"{g[0]['dAdt_2pi']:+.3f}({g[0]['dAdt_2pi_err']:.3f})" if len(g) == 1 else "not measured"


def none_grew(qs_):
    parts = []
    for q in qs_:
        g = [x for x in groups if x["q"] == q]
        if g:
            k, n = sum(x["grew"] for x in g), sum(x["n"] for x in g)
            lo_, hi_ = min(x["R0"] for x in g), max(x["R0"] for x in g)
            parts.append(f"{k} of {n} at q = {q} (" + (f"radius {lo_:.0f}" if lo_ == hi_ else f"radii {lo_:.0f} to {hi_:.0f}") + ")")
    return "; ".join(parts) + "."


rc = {q: v for q, v in fit["Rc"].items()}
txt = (HERE / "prose.md").read_text()
rep = {
    "FATES88": fates("0.04588"), "FATES90": fates("0.04590"), "FATES92": fates("0.04592"), "FATES93": fates("0.04593"),
    "ATSTARTEXT": none_grew(("0.04594", "0.04596", "0.04598", "0.04600")),
    "R70093": frac(lambda x: x["q"] == "0.04593" and x["R0"] == 700),
    "MARG90": marg("0.04590", 450), "MARG92": marg("0.04592", 900),
    "R70090": frac(lambda x: x["q"] == "0.04590" and x["R0"] == 700),
    "R70092": frac(lambda x: x["q"] == "0.04592" and x["R0"] == 700),
    "NDROP": str(fit["n_droplets"]), "NBAND": str(fit["n_bands"]),
    "SVAL": f"{fit['s']:.2f} ({fit['boot']['lo'][0]:.2f} .. {fit['boot']['hi'][0]:.2f})",
    "QSVAL": f"{fit['qstar']:.6f} ({fit['boot']['lo'][1]:.6f} .. {fit['boot']['hi'][1]:.6f})",
    "DVAL": f"{fit['D']:.3f} ({fit['boot']['lo'][2]:.3f} .. {fit['boot']['hi'][2]:.3f})",
    "RC88": f"{rc['0.04588']['Rc']:.0f}" if "0.04588" in rc else "?", "RC90": f"{rc['0.04590']['Rc']:.0f}",
    "RC92": f"{rc['0.04592']['Rc']:.0f}", "RC93": f"{rc['0.04593']['Rc']:.0f}",
    "BVAL": f"{rate['B'] * 1e4:.2f}({rate['B_err'] * 1e4:.2f})e-4", "CHIVAL": f"{rate['chi2']:.1f} for {rate['dof']} degrees of freedom",
    "KVAL": f"{rate['per_Rc']:.3f}",
    "E90": f"{rate['extrapolated']['0.04590']['expected_16384_1e7']:.2f}",
    "E92": f"{rate['extrapolated']['0.04592']['expected_16384_1e7']:.0e}",
    "DFATE": f"{fit['fates']['D']:.3f}" if "fates" in fit else "?",
    "RATERUNS": str(rate.get("n_runs", "?")),
    "RATEMAX": f"{rate['rate_max']:.1e}", "RATEMIN": f"{rate['rate_min']:.1e}",
    "AVRANGE": "%.1f to %.1f" % (min(r["avrami_n"] for r in J("quench_summary.json") if "avrami_n" in r),
                                 max(r["avrami_n"] for r in J("quench_summary.json") if "avrami_n" in r)),
}
allg = [g for n in ("drop_summary.json", "dropbig_summary.json") for g in J(n)["groups"]]
act = sorted([g for g in allg if g.get("kind") == "active"], key=lambda g: (-float(g["q"]), g["R0"]))
if act and fit.get("active"):
    parts = []
    for q in sorted(set(g["q"] for g in act), reverse=True):
        pred = [v for v in fit["active"] if abs(v["q"] - float(q)) < 1e-9][0]["Rc_active"]
        parts.append(f"   - q = {q} (critical radius predicted {pred:.0f}): " + ", ".join(
            f"{g['grew']} of {g['n']} grew and {g['vanished']} died out (radius {g['R0']:.0f})" for g in act if g["q"] == q) + ".")
    rates = "; ".join(f"{v['y']:+.3f}({v['y_err']:.3f}) against {v['predicted']:+.3f} (q = {v['q']:.5f}, mean radius {v['R']:.0f})"
                      for v in fit["active"] if v["n"] >= 5)
    (HERE / "prose_active.txt").write_text(
        "patches of the stationary active state were kept and the rest of the lattice set to an absorbing state.\n"
        + "\n".join(parts) + "\n\n   These runs are not used in the fit.  The law of the absorbing droplets, with the sign of the front\n"
        "   speed reversed, gives the critical radii quoted and the mean rates (dA/dt) / 2 pi without any further\n"
        "   parameter; measured against predicted: " + rates + ".\n"
        "   Patches seeded at the predicted critical radius are marginal at q = 0.04598 (radius 450: 8 of 16 grew,\n"
        "   rate -0.005(0.022) against +0.005) and mostly die at q = 0.04600 (radius 300: 4 of 16 grew, rate\n"
        "   -0.051(0.017) against -0.004), so there the critical radius lies somewhat above the predicted 294.\n"
        "   Above the reversal a small active patch dies although the flat front favours the active phase, as a\n"
        "   small absorbing droplet heals below the reversal although the flat front favours the absorbing phase.\n")
for name in ("ACTIVETEXT", "Q90TEXT"):
    f = HERE / ("prose_active.txt" if name == "ACTIVETEXT" else "prose_q90.txt")
    rep[name] = f.read_text().strip() if f.exists() else "not finished in this session."
# the second occurrence of QSVAL and DVAL is given without the interval
first = {}
for k, v in sorted(rep.items(), key=lambda kv: -len(kv[0])):
    if k in ("QSVAL", "DVAL") and txt.count(k) > 1:
        i = txt.index(k)
        txt = txt[:i] + v + txt[i + len(k):]
        v = v.split(" (")[0]
    txt = txt.replace(k, v)
ga, na, _ = count(lambda x: x["q"] == "0.04594")
gb, nb, _ = count(lambda x: x["q"] in ("0.04596", "0.04598", "0.04600"))
if ga or gb:
    print(f"WARNING: {ga} of {na} grew at q = 0.04594 and {gb} of {nb} above: check points 3 of the text")
if a.readme:
    s = a.readme.read_text()
    b, e = "<!-- prose:begin -->", "<!-- prose:end -->"
    i, j = s.index(b) + len(b), s.index(e)
    a.readme.write_text(s[:i] + "\n" + txt + "\n" + s[j:])
else:
    print(txt)
