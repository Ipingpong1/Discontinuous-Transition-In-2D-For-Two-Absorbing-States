"""Re-render fig_flagship, fig_gpu_wetting, fig_rough and fig_spatial_v2 with the labels used in the text.

The plotting code is the V3 manuscript's fig_flagship.py, fig_wetting_extended.py,
fig_rough.py and fig_spatial_v2.py with their common.py, kept as verbatim copies in
tools/v3_figs (formerly paper/v3/figs) and executed here with label substitutions only
(the en-dash and legend changes of the submission patch, "interface density" for
"bond activity", q^* for q_star, and the separation written as ell, because r denotes
the update probability in the text).  No data reduction is repeated and the copies are
not modified.  They read the reduced tables under campaign/v2/results and
campaign/v3/results of the project root, which common.py takes to be three levels
above tools/v3_figs, i.e. the folder that contains manuscript/.

    python3 fig_relabel.py
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")

FIGS = Path(__file__).resolve().parent / "tools" / "v3_figs"
OUT = Path(__file__).resolve().parent / "figs"
sys.path.insert(0, str(FIGS))


def run(script, replacements):
    path = FIGS / script
    src = path.read_text()
    for old, new in replacements:
        assert old in src, (script, old)
        src = src.replace(old, new)
    ns = {"__name__": "relabel", "__file__": str(path)}
    exec(compile(src, str(path), "exec"), ns)

    def save(fig, name):
        for ext in ("pdf", "png"):
            fig.savefig(OUT / f"{name}.{ext}", **({"dpi": 200} if ext == "png" else {}))
        print("wrote", name)

    ns["save"] = save
    ns["write_json"] = lambda *a, **k: None
    sys.argv = [str(path)]
    ns["main"]()


def run_toplevel(script, replacements):
    """Same for an archive script without main(): its module-level save() writes to OUT."""
    path = FIGS / script
    src = path.read_text()
    for old, new in replacements:
        assert old in src, (script, old)
        src = src.replace(old, new)

    def save(fig, name):
        for ext in ("pdf", "png"):
            fig.savefig(OUT / f"{name}.{ext}", **({"dpi": 200} if ext == "png" else {}))
        print("wrote", name)

    exec(compile(src, str(path), "exec"), {"__name__": "relabel", "__file__": str(path), "save": save})


run("fig_flagship.py", [
    ('"bond activity"', '"interface density"'),
    (r"$2.5$--$5\times10^6$", r"$2.5$–$5\times10^6$"),
    (r"$5$--$10\times10^6$", r"$5$–$10\times10^6$"),
    (r"$2$--$20\times10^4$", r"$2$–$20\times10^4$"),
])
run("fig_wetting_extended.py", [
    (r"q_\star", r"q^*"),
    (r"label=r'legacy $L_x=1024$'", r"label=r'shorter runs, $L_x=1024$'"),
    (r"label=rf'new $L_x={L}$'", r"label=rf'$L_x={L}$'"),
    (r"label=r'legacy $A\delta^{-\psi}$ extrapolation'", r"label=r'$A\delta^{-\psi}$ extrapolation'"),
    (r"label=r'legacy $A\delta^{-1/3}+B$ extrapolation'", r"label=r'$A\delta^{-1/3}+B$ extrapolation'"),
])
run("fig_rough.py", [
    (r"a.text(8, 120, r'$r^1$', fontsize=7)", r"a.text(8, 120, r'$\ell^1$', fontsize=7)"),
    (r"xlabel=r'$r$'", r"xlabel=r'$\ell$'"),
    (r"ylabel=r'$\langle[h(x+r)-h(x)]^2\rangle$'", r"ylabel=r'$\langle[h(x+\ell)-h(x)]^2\rangle$'"),
])
run_toplevel("fig_spatial_v2.py", [
    ("from common import ROOT,PAGE,label,save", "from common import ROOT,PAGE,label"),   # save() is supplied here
    ("Path(__file__).with_name('fig_spatial_v2.'+extension).unlink(missing_ok=True)", "pass"),  # never touch the archive
    ("xlabel='separation $r$'", r"xlabel=r'separation $\ell$'"),
    (r"ylabel=r'$C(r)=\langle s_i s_{i+r}\rangle$'", r"ylabel=r'$C(\ell)$'"),
])
