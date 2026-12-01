"""Large lattices at update probability r = 1/4, and the correlation length at the reversal against r.

    python3 fig_large.py --copy     copy the reduced tables from the campaign directory, then plot
    python3 fig_large.py            plot from figure_data/large_r025

Tables (campaign/strengthen/hpc_r025/analyze_oz.py --export): oz_table.csv holds, per family, r, L and
q, the late-window interface density and the susceptibility chi and correlation length xi from the
Ornstein-Zernike fit of the structure factor of the stored configurations; traces.csv the run-averaged
density against physical time; fits.json the straight-line fits of 1/chi and 1/xi^2 at L = 8192.
The front reversal q*(1/4) and its uncertainty come from figure_data/lazy/summary.json.
Writes figs/fig_large.{pdf,png} and figure_data/large_r025/summary.json.
"""
import csv
import json
import os
import shutil
import sys
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/dn-v3-matplotlib")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

BASE = Path(__file__).resolve().parent
DATA = BASE / "figure_data" / "large_r025"
SRC = Path.home() / "Desktop" / "dn" / "campaign" / "strengthen" / "hpc_r025" / "figure_export"
FILES = ("oz_table.csv", "traces.csv", "fits.json")
MARK = {4096: "v", 8192: "o", 16384: "s"}
# probability closest to the reversal at which the active phase is stationary, per r (family xi_r and r025)
AT_REVERSAL = {1.0: "0.04594", 0.75: "0.04350", 0.5: "0.04138", 0.25: "0.03972"}

plt.rcParams.update({
    "font.family": "serif", "mathtext.fontset": "cm", "font.size": 8,
    "axes.labelsize": 8, "axes.titlesize": 8, "legend.fontsize": 6.3,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "lines.linewidth": 1.0,
    "lines.markersize": 3.5, "axes.linewidth": 0.6,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True, "legend.frameon": False,
    "savefig.bbox": "tight", "savefig.pad_inches": 0.02, "pdf.fonttype": 42,
})


def pm(v, e):
    """value(error) with the error to one significant digit (two if it starts with 1)."""
    if not np.isfinite(v):
        return "--"
    if not np.isfinite(e) or e <= 0:
        return f"{v:.4g}"
    d = int(np.floor(np.log10(e)))
    if e / 10 ** d < 1.95:
        d -= 1
    if d >= 0:
        k = 10 ** d
        return f"{int(round(v / k)) * k}({int(round(e / k)) * k})"
    if e >= 1:
        return f"{v:.{-d}f}({e:.{-d}f})"
    return f"{v:.{-d}f}({int(round(e / 10 ** d))})"


def write_table(rows):
    """Supplemental table of the large-lattice series: sections/tab_large.tex."""
    lab = {1.0: "1", 0.75: "3/4", 0.5: "1/2", 0.25: "1/4"}
    out = []
    last = None
    for x in sorted(rows, key=lambda x: (-x["r"], x["L"], x["q"])):
        key = (x["r"], x["L"])
        head = f"{lab[x['r']]} & {x['L']}" if key != last else " & "
        last = key
        st = x["stationary"]
        out.append(f"{head} & {x['q']} & {x['runs']} & {pm(x['rho'], x['rho_sem'])} & {float(x['late_over_mid']):.3f} & "
                   f"{pm(x['chi'], x['chi_sem']) if st else '--'} & {pm(x['xi'], x['xi_sem']) if st else '--'} \\\\")
    (BASE / "sections" / "tab_large.tex").write_text("\n".join(out) + "\n")


def main():
    if "--copy" in sys.argv:
        DATA.mkdir(parents=True, exist_ok=True)
        for f in FILES:
            shutil.copy(SRC / f, DATA / f)
    rows = list(csv.DictReader(open(DATA / "oz_table.csv")))
    for x in rows:
        for k in ("r", "rho", "rho_sem", "chi", "chi_sem", "xi", "xi_sem"):
            x[k] = float(x[k])
        x["L"], x["stationary"], x["runs"] = int(x["L"]), x["stationary"] == "1", int(x["runs"])
    write_table(rows)
    tr = {}
    for x in csv.DictReader(open(DATA / "traces.csv")):
        tr.setdefault((x["family"], int(x["L"]), x["q"]), []).append((float(x["rt"]), float(x["rho"])))
    fits = json.loads((DATA / "fits.json").read_text())["fits"]["r025_L8192_r0.25_L8192"]
    lazy = json.loads((BASE / "figure_data" / "lazy" / "summary.json").read_text())["long_protocol"]["0.25"]
    qstar, dq = lazy["q_star"], lazy["q_star_err"]

    fig, (a, b, c, d) = plt.subplots(1, 4, figsize=(7.0, 1.95), gridspec_kw=dict(wspace=0.5))
    # (a) density against physical time
    qs = sorted({q for (fam, L, q) in tr if L == 8192 and fam == "r025_L8192"})
    cmap = plt.get_cmap("coolwarm")
    for i, q in enumerate(qs):
        t, y = np.array(tr[("r025_L8192", 8192, q)]).T
        a.plot(t, y, color=cmap(i / (len(qs) - 1)), lw=0.8)
    for q in ("0.03968", "0.03972", "0.03976"):
        if ("r025_L16384", 16384, q) in tr:
            t, y = np.array(tr[("r025_L16384", 16384, q)]).T
            a.plot(t, y, color="k", lw=0.6, ls=(0, (3, 2)))
    a.set(xscale="log", xlim=(1e3, 3.3e6), ylim=(0, 0.235), xlabel=r"physical time $rt$", ylabel=r"interface density $\rho$")
    a.set_xticks([1e3, 1e4, 1e5, 1e6])
    a.set_xticklabels(["$10^3$", "$10^4$", "$10^5$", "$10^6$"])
    a.text(0.06, 0.07, f"$q={qs[0]}$\n(bottom) to\n${qs[-1]}$ (top)", transform=a.transAxes, fontsize=6, va="bottom")

    # (b), (c) inverse susceptibility and inverse squared correlation length
    x0 = 0.0397
    for ax, key, scale, fit, qkey in ((b, "chi", 1e5, fits["curie_weiss"], "q_s"), (c, "xi", 1e5, fits["xi"], "q_xi")):
        for L in (4096, 8192, 16384):
            sub = [x for x in rows if x["family"].startswith("r025") and x["L"] == L and x["stationary"]]
            q = np.array([float(x["q"]) for x in sub])
            v = np.array([x[key] for x in sub])
            e = np.array([x[key + "_sem"] for x in sub])
            y, ye = (scale / v, scale * e / v ** 2) if key == "chi" else (scale / v ** 2, 2 * scale * e / v ** 3)
            off = {4096: -0.012, 8192: 0.0, 16384: 0.012}[L]
            ax.errorbar(1e4 * (q - x0) + off, y, ye, fmt=MARK[L], color="C2" if L == 8192 else "0.35", mfc="C2" if L == 8192 else "w",
                        ms=3.0, mew=0.5, lw=0.5, capsize=0.9, label=f"${L}$", zorder=3 if L == 8192 else 2)
        qq = np.array([fit[qkey], 0.03994])
        amp = fit["A"] if key == "chi" else fit["B"]
        ax.plot(1e4 * (qq - x0), scale * (qq - fit[qkey]) / amp, color="C2", lw=0.7)
        ax.axvspan(1e4 * (qstar - dq - x0), 1e4 * (qstar + dq - x0), color="0.8", lw=0)
        ax.set(xlim=(-0.2, 2.4), xlabel=r"$10^4(q-0.0397)$")
        ax.set_ylim(0, None)
    b.set_ylabel(r"$10^5/\chi$")
    c.set_ylabel(r"$10^5/\xi^2$")
    b.legend(title="$L$", loc="lower right", handletextpad=0.2, borderaxespad=0.2, title_fontsize=6.3)

    # (d) correlation length and susceptibility of the active phase at the reversal
    out = {}
    for r, q in AT_REVERSAL.items():
        x = [x for x in rows if abs(x["r"] - r) < 1e-9 and x["q"] == q and x["L"] == 8192][0]
        out[f"{r:g}"] = dict(q=q, rho=x["rho"], rho_sem=x["rho_sem"], xi=x["xi"], xi_sem=x["xi_sem"], chi=x["chi"], chi_sem=x["chi_sem"])
    rr = np.array(list(AT_REVERSAL))
    d.errorbar(rr, [out[f"{r:g}"]["xi"] for r in rr], [out[f"{r:g}"]["xi_sem"] for r in rr], fmt="o", color="k", ms=3, capsize=0.9, lw=0.5,
               label=r"$\xi$")
    d.errorbar(rr, [out[f"{r:g}"]["chi"] / 100 for r in rr], [out[f"{r:g}"]["chi_sem"] / 100 for r in rr], fmt="s", color="k", mfc="w", ms=3,
               mew=0.5, capsize=0.9, lw=0.5, label=r"$\chi/100$")
    d.set(yscale="log", xlim=(0, 1.09), ylim=(7, 1500), xlabel=r"update probability $r$", ylabel=r"$\xi$, $\chi/100$ at the reversal")
    d.legend(loc="lower left", handletextpad=0.2, borderaxespad=0.3)
    for ax, tag in ((a, "(a)"), (b, "(b)"), (c, "(c)"), (d, "(d)")):
        ax.text(0.05 if ax is not a else 0.86, 0.975, tag, transform=ax.transAxes, ha="left", va="top")
    for ax in (a, b, c, d):
        ax.tick_params(labelsize=6.3)
        ax.xaxis.label.set_size(7.2); ax.yaxis.label.set_size(7.2)
    for ext in ("pdf", "png"):
        fig.savefig(BASE / "figs" / f"fig_large.{ext}", **({"dpi": 220} if ext == "png" else {}))

    summary = dict(q_star=qstar, q_star_err=dq, at_reversal=out, fits_L8192=fits,
                   sizes={q: {str(x["L"]): dict(runs=x["runs"], rho=x["rho"], rho_sem=x["rho_sem"], chi=x["chi"], chi_sem=x["chi_sem"],
                                                xi=x["xi"], xi_sem=x["xi_sem"], stationary=x["stationary"])
                              for x in rows if x["family"].startswith("r025") and x["q"] == q}
                          for q in ("0.03968", "0.03970", "0.03972", "0.03976")})
    (DATA / "summary.json").write_text(json.dumps(summary, indent=1))
    for r, o in out.items():
        print(f"r = {r}: q = {o['q']}  rho = {o['rho']:.4f}({o['rho_sem']:.4f})  xi = {o['xi']:.1f}({o['xi_sem']:.1f})  chi = {o['chi']:.4g}({o['chi_sem']:.2g})")
    cw, xf = fits["curie_weiss"], fits["xi"]
    print(f"L = 8192: q_s = {cw['q_s']:.6f}({cw['err']:.1e}), gap {100 * (1 - cw['q_s'] / qstar):.3f}%;  "
          f"q_xi = {xf['q_xi']:.6f}({xf['err']:.1e}), gap {100 * (1 - xf['q_xi'] / qstar):.3f}%;  q* = {qstar:.6f}({dq:.1e})")


if __name__ == "__main__":
    main()
