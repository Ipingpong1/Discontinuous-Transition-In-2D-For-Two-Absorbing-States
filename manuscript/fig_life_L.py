"""Lifetime of the active phase on small lattices at and next to the front reversal (p = alpha = 1/2).

    python3 fig_life_L.py --copy     copy the reduced tables from the campaign directory, then plot
    python3 fig_life_L.py            plot from figure_data/life_L

Tables (campaign/firstorder, series lifeA, lifeB, lifeC; 64 runs per point, runs capped at 2e7 steps):
life_summary.json (life_reduce.py) holds, per q and L, the number of runs that decayed (first record with
the interface density below 0.14), the exposure (sum of lifetimes and censoring times) and
tau = exposure / events; life_fits.json (life_fits.py) the maximum-likelihood fits with censoring, keyed
"q/Lmin/form", with the Poisson deviance.  No simulation or fit is rerun: the script only evaluates the
stored fits, recomputes their deviance from the stored events and exposures as a check, and writes
figure_data/life_L/summary.json and figs/fig_life_L.{pdf,png}.

Panel (c), the turnover of the lifetime below the reversal (campaign/final, series lifeD, lifeE and h3_life):
turnover.json is a copy of campaign/final/analysis/section8/s8_6_h3.json (mean lifetime per q and L with its
standard error over runs, every run decayed; half time of the quenches on 16384^2 sites).
"""
import hashlib
import json
import os
import shutil
import sys
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/dn-v3-matplotlib")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np
from matplotlib.lines import Line2D

BASE = Path(__file__).resolve().parent
DATA = BASE / "figure_data" / "life_L"
SRC = Path.home() / "Desktop" / "dn" / "campaign" / "firstorder"
H3 = Path.home() / "Desktop" / "dn" / "campaign" / "final" / "analysis" / "section8" / "s8_6_h3.json"
H3_STYLE = {"0.04586": ("v", "C2"), "0.04588": ("D", "C3")}
FILES = {"life_summary.json": "per (q, L): runs, events (density below 0.14), exposure, tau = exposure / events",
         "life_fits.json": "fits 'q/64/power*exp' (three q) and '0.04594/64/voter': parameters, errors, deviance"}
QSTAR = "0.04594"
LMIN = 64                 # the fits shown use all eight sizes
# q: (marker, colour, horizontal displacement of the symbols in lattice spacings)
STYLE = {"0.04590": ("s", "C0", -5.0), "0.04594": ("o", "k", 0.0), "0.04598": ("^", "C1", 5.0)}

plt.rcParams.update({
    "font.family": "serif", "mathtext.fontset": "cm", "font.size": 8,
    "axes.labelsize": 8, "axes.titlesize": 8, "legend.fontsize": 6.3,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "lines.linewidth": 1.0,
    "lines.markersize": 3.5, "axes.linewidth": 0.6,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True, "legend.frameon": False,
    "savefig.bbox": "tight", "savefig.pad_inches": 0.02, "pdf.fonttype": 42,
})


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def copy():
    DATA.mkdir(parents=True, exist_ok=True)
    sources = []
    for name, what in FILES.items():
        shutil.copy(SRC / name, DATA / name)
        sources.append(dict(path=str(SRC / name), sha256=sha256(SRC / name), local=f"figure_data/life_L/{name}",
                            local_sha256=sha256(DATA / name), extracted=what))
    shutil.copy(H3, DATA / "turnover.json")
    sources.append(dict(path=str(H3), sha256=sha256(H3), local="figure_data/life_L/turnover.json",
                        local_sha256=sha256(DATA / "turnover.json"),
                        extracted="per q (0.04586, 0.04588) and L: runs, mean lifetime, standard error, median, coefficient of "
                                  "variation; half time of the quenches; position of the maximum"))
    (DATA / "provenance.json").write_text(json.dumps(dict(
        description="Verbatim copies of the reduced lifetime tables of campaign/firstorder (test 3, series lifeA, "
                    "lifeB, lifeC) and of the turnover table of campaign/final for fig_life_L.py; no simulation or fit is rerun.",
        commands=["python3 life_reduce.py lifeA lifeB lifeC --json life_summary.json",
                  "python3 life_fits.py lifeA lifeB lifeC --json life_fits.json"],
        sources=sources), indent=2) + "\n")


def voter(L):
    return np.log(L ** 2 * np.log(L))


def deviance(k, E, lntau):
    """Poisson deviance of life_fits.py: k events in the exposure E for the predicted ln tau."""
    lam = E * np.exp(-lntau)
    return 2 * float(np.sum(np.where(k > 0, k * np.log(np.where(k > 0, k, 1) / lam), 0.0) - (k - lam)))


def main():
    if "--copy" in sys.argv:
        copy()
    groups = json.loads((DATA / "life_summary.json").read_text())["groups"]
    stored = json.loads((DATA / "life_fits.json").read_text())
    fits = stored["fits"]
    check = {(g["q"], g["L"]): (g["events"], g["exposure"]) for g in stored["groups"]}
    for g in groups:      # both tables come from the same runs
        assert check[(g["q"], g["L"])] == (g["events"], g["exposure"]), (g["q"], g["L"])

    models = {"power*exp": lambda p, L: p[0] + p[1] * np.log(L) + p[2] * L,
              "voter": lambda p, L: p[0] + voter(L)}
    shown = [(q, "power*exp") for q in STYLE] + [(QSTAR, "voter")]
    summary = dict(threshold=stored["threshold"], runs_per_point=64, points=[], fits={})
    for q, form in shown:
        f = fits[f"{q}/{LMIN}/{form}"]
        sub = [g for g in groups if g["q"] == q and g["L"] >= LMIN]
        L = np.array([g["L"] for g in sub], float)
        k = np.array([g["events"] for g in sub], float)
        E = np.array([g["exposure"] for g in sub], float)
        dev = deviance(k, E, models[form](f["par"], L))
        assert abs(dev - f["deviance"]) < 1e-6 * max(1.0, f["deviance"]), (q, form, dev, f["deviance"])
        summary["fits"][f"{q}/{LMIN}/{form}"] = dict(par=f["par"], err=f["err"], deviance=f["deviance"], dof=f["dof"],
                                                     deviance_recomputed=dev)

    fig, (a, b, c) = plt.subplots(1, 3, figsize=(7.0, 2.35), gridspec_kw=dict(wspace=0.38))
    LL = np.linspace(56, 520, 200)
    for q, (marker, color, dx) in STYLE.items():
        p = fits[f"{q}/{LMIN}/power*exp"]["par"]
        a.plot(LL, np.exp(models["power*exp"](p, LL)), "-", color=color, lw=0.8, zorder=2)
        b.plot(LL, np.exp(models["power*exp"](p, LL) - voter(LL)), "-", color=color, lw=0.8, zorder=2)
        for g in (g for g in groups if g["q"] == q):
            L, k, tau = g["L"], g["events"], g["tau"]
            ratio = tau / (L ** 2 * np.log(L))
            summary["points"].append(dict(q=q, L=L, runs=g["n"], events=k, exposure=g["exposure"], tau=tau,
                                          tau_err=tau / np.sqrt(k), tau_over_L2lnL=ratio))
            for ax, y in ((a, tau), (b, ratio)):
                # bars y / sqrt(events); with a single event the lower bar reaches zero and is drawn as an arrow
                lower = y / np.sqrt(k) if k > 1 else 0.0
                ax.errorbar(L + dx, y, [[lower], [y / np.sqrt(k)]], fmt=marker, color=color, mfc=color if k == g["n"] else "w",
                            ms=3.2, mew=0.7, capsize=1.2, lw=0.7, zorder=3)
                if k == 1:
                    ax.annotate("", xy=(L + dx, 0.22 * y), xytext=(L + dx, 0.80 * y), zorder=2,
                                arrowprops=dict(arrowstyle="-|>", color=color, lw=0.7, mutation_scale=5, shrinkA=0, shrinkB=0))
    av = fits[f"{QSTAR}/{LMIN}/voter"]["par"][0]
    a.plot(LL, np.exp(av + voter(LL)), "--", color="k", lw=0.8, zorder=1)
    b.plot(LL, np.full_like(LL, np.exp(av)), "--", color="k", lw=0.8, zorder=1)

    a.set(yscale="log", xlabel=r"$L$", ylabel=r"lifetime $\tau$ (steps)", xlim=(32, 544), ylim=(7e3, 6e9))
    a.set_xticks(range(64, 513, 64))
    b.set(yscale="log", xlabel=r"$L$", ylabel=r"$\tau/(L^2\ln L)$", xlim=(32, 544), ylim=(0.5, 3e3))
    for ax in (a, b):
        ax.tick_params(axis="x", labelsize=6.0)
    b.set_xticks(range(64, 513, 64))
    a.set_yticks([1e4, 1e5, 1e6, 1e7, 1e8, 1e9])
    for ax in (a, b):
        ax.yaxis.set_minor_locator(matplotlib.ticker.LogLocator(base=10, subs=np.arange(2, 10), numticks=100))
        ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    handles = [Line2D([], [], color=c, marker=m, ms=3.2, lw=0.8) for m, c, _ in STYLE.values()]
    labels = [f"$q={q}$" + (r"$\,=q^*$" if q == QSTAR else "") for q in STYLE]
    handles.append(Line2D([], [], color="k", ls="--", lw=0.8))
    labels.append(r"$\propto L^2\ln L$, at $q^*$")
    a.legend(handles, labels, loc="lower right", handlelength=2.0, handletextpad=0.4, borderaxespad=0.4, labelspacing=0.3, fontsize=5.8)
    a.text(0.04, 0.96, "(a)", transform=a.transAxes, ha="left", va="top")
    b.text(0.04, 0.96, "(b)", transform=b.transAxes, ha="left", va="top")
    # (c) turnover below the reversal
    turn = json.loads((DATA / "turnover.json").read_text())
    summary["turnover"] = {}
    for q, (marker, color) in H3_STYLE.items():
        rows = turn[q]["rows"]
        L = np.array(sorted(int(k) for k in rows))
        m = np.array([rows[str(k)]["mean"] for k in L]); e = np.array([rows[str(k)]["se"] for k in L])
        c.errorbar(L, m, e, fmt=marker + "-", color=color, ms=3.2, mew=0.7, capsize=1.2, lw=0.8, zorder=3,
                   label=fr"$q={q}$, $R_c={turn[q]['Rc']:.0f}$")
        c.axhline(turn[q]["half_time"], color=color, ls=":", lw=0.9, zorder=1)
        c.axvline(turn[q]["Lmax_over_Rc"] * turn[q]["Rc"], ymin=0, ymax=0.06, color=color, lw=1.2, zorder=2)
        summary["turnover"][q] = dict(Rc=turn[q]["Rc"], half_time=turn[q]["half_time"], Lmax=turn[q]["Lmax"],
                                      Lmax_over_Rc=turn[q]["Lmax_over_Rc"], Lmax_over_Rc_int=turn[q]["Lmax_over_Rc_int"],
                                      points=[dict(L=int(k), mean=rows[str(k)]["mean"], se=rows[str(k)]["se"], cv=rows[str(k)]["cv"],
                                                   n=rows[str(k)]["n"]) for k in L])
    c.set(xscale="log", yscale="log", xlabel=r"$L$", ylabel=r"lifetime $\tau$ (steps)", xlim=(52, 5200), ylim=(8e3, 2.5e8))
    c.set_xticks([64, 128, 256, 512, 1024, 2048, 4096])
    c.set_xticklabels(["64", "128", "256", "512", "1024", "2048", "4096"])
    c.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    c.legend(loc="lower right", handlelength=2.0, handletextpad=0.4, borderaxespad=0.4, labelspacing=0.3, fontsize=5.8)
    c.text(0.04, 0.96, "(c)", transform=c.transAxes, ha="left", va="top")
    c.tick_params(axis="x", labelsize=6.0)
    for ext in ("pdf", "png"):
        fig.savefig(BASE / "figs" / f"fig_life_L.{ext}", **({"dpi": 220} if ext == "png" else {}))

    star = {p["L"]: p["tau_over_L2lnL"] for p in summary["points"] if p["q"] == QSTAR}
    summary["ratio_growth_64_to_512"] = {q: [p["tau_over_L2lnL"] for p in summary["points"] if p["q"] == q and p["L"] == 512][0]
                                         / [p["tau_over_L2lnL"] for p in summary["points"] if p["q"] == q and p["L"] == 64][0]
                                         for q in STYLE}
    summary["voter_amplitude_at_q_star"] = float(np.exp(av))
    (DATA / "summary.json").write_text(json.dumps(summary, indent=1) + "\n")

    print(f"{'q':>8} {'L':>4} {'events':>6} {'tau':>10} {'+-':>9} {'tau/(L^2 ln L)':>14}")
    for p in summary["points"]:
        print(f"{p['q']:>8} {p['L']:4d} {p['events']:3d}/{p['runs']} {p['tau']:10.4g} {p['tau_err']:9.3g} {p['tau_over_L2lnL']:14.4g}")
    for key, f in summary["fits"].items():
        par = "  ".join(f"{v:.4f}({e:.4f})" for v, e in zip(f["par"], f["err"]))
        print(f"{key:22s} deviance {f['deviance']:.2f}/{f['dof']} (recomputed {f['deviance_recomputed']:.2f})  parameters {par}")
    print(f"tau / (L^2 ln L) at q*: {star[64]:.3g} (L = 64) to {star[512]:.3g} (L = 512); growth 64 -> 512 per q: "
          + ", ".join(f"{q}: {v:.1f}" for q, v in summary["ratio_growth_64_to_512"].items()))


if __name__ == "__main__":
    main()
