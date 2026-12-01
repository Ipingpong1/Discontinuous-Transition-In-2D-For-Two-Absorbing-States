"""Write the supplemental tables of the seeded-droplet, quench and lifetime series.

    python3 tools/make_tables.py

Source: the tables of campaign/firstorder/README.md (written there by drop/report.py and by
life_reduce.py / life_fits.py) and campaign/firstorder/life_summary.json.  Output:
sections/tab_drops.tex, tab_flat.tex, tab_active.tex, tab_squench.tex, tab_life.tex.
Nothing is recomputed; the numbers are copied.
"""
import json
import re
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent
SRC = BASE.parent / "campaign" / "firstorder"      # project root = the folder that contains manuscript/
readme = (SRC / "README.md").read_text().splitlines()


def table_after(marker, start=0):
    """Rows (lists of cells) of the first markdown table after the line containing marker."""
    i = next(k for k in range(start, len(readme)) if marker in readme[k])
    while not readme[i].startswith("|"):
        i += 1
    rows = []
    while i < len(readme) and readme[i].startswith("|"):
        cells = [c.strip() for c in readme[i].strip().strip("|").split("|")]
        if not set(cells[0]) <= set("-: "):
            rows.append(cells)
        i += 1
    return rows[1:], i


def sci(x):
    """'8.0e+05' -> '$8\\times10^{5}$'; '1.10e+06' -> '$1.1\\times10^{6}$'."""
    m = re.fullmatch(r"([0-9.]+)e([+-]?\d+)", x)
    if not m:
        return x
    mant = ("%g" % float(m.group(1)))
    return "$%s\\times10^{%d}$" % (mant, int(m.group(2))) if mant != "1" else "$10^{%d}$" % int(m.group(2))


def err(x):
    """'-0.041(0.021)' -> '$-0.041(21)$'."""
    m = re.fullmatch(r"([+-]?)(\d+\.\d+)\((\d+\.\d+)\)", x)
    if not m:
        return x
    sign, val, e = m.groups()
    nd = len(val.split(".")[1])
    digits = str(int(round(float(e) * 10 ** nd)))
    return "$%s%s(%s)$" % ("-" if sign == "-" else ("+" if sign == "+" else ""), val, digits)


def write(name, lines):
    (BASE / "sections" / name).write_text("\n".join(lines) + "\n")
    print(name, len(lines), "rows")


# absorbing droplets
rows, _ = table_after("| q | seeded radius | droplets | grew | gone |")
out = []
for q, R0, n, grew, gone, rad, rate, steps, lat in rows:
    a, b = [s.strip() for s in rad.split("->")]
    out.append(" & ".join([q, R0, n, grew, gone, a, b, err(rate), sci(steps), "16384" if "16384" in lat else "8192"]) + r" \\")
write("tab_drops.tex", out)

# flat fronts and pooled law
rows, k = table_after("| q | bands | front speed (1e-4) |")
speed = {q: (n, v) for q, n, v in rows}
rows, _ = table_after("| q | flat-front speed s (q* - q) (1e-4) | critical radius", k)
out = []
for q, v, rc, ci in rows:
    n, vm = speed[q]
    rc_ = rc if rc[0].isdigit() else ""
    ci_ = ci.replace(" .. ", "--") if ci else ""
    out.append(" & ".join([q, n, err(vm), "$%s$" % v.replace("-", "-"), rc_, ci_]) + r" \\")
write("tab_flat.tex", out)

# active patches: rates against the prediction, and fates
rows, k = table_after("| q | mean radius | droplets | (dA/dt) / 2 pi measured | predicted |")
out = [" & ".join([q, R, n, err(m), "$%s$" % p, rc]) + r" \\" for q, R, n, m, p, rc in rows]
rows, _ = table_after("| q | seeded radius | droplets | grew | gone | mean radius, start -> end | steps |", k)
out2 = []
for q, R0, n, grew, gone, rad, steps in rows:
    a, b = [s.strip() for s in rad.split("->")]
    out2.append(" & ".join([q, R0, n, grew, gone, a, b, sci(steps)]) + r" \\")
write("tab_active.tex", out)
write("tab_activefates.tex", out2)

# quenches
rows, _ = table_after("| q | state | steps | half time | droplets R > 300 |")
out = []
for q, st, steps, half, nmax, rate, rho, n, xend in rows:
    half_ = sci(half) if half[0].isdigit() else ""
    rate_ = sci(rate) if rate[0].isdigit() else ""
    rho_ = re.sub(r"\((0\.\d+)\)", lambda m: "(%d)" % round(float(m.group(1)) * 1e4), rho) if rho[0].isdigit() else ""
    out.append(" & ".join([q, st[1:], sci(steps), half_, nmax, rate_, rho_, n if n[0].isdigit() else "", xend]) + r" \\")
write("tab_squench.tex", out)

# lifetimes
summ = json.loads((SRC / "life_summary.json").read_text())
g = {(r["q"], r["L"]): r for r in summ["groups"]}
out = []
for L in (64, 128, 192, 256, 320, 384, 448, 512):
    cells = [str(L)]
    for q in ("0.04590", "0.04594", "0.04598"):
        r = g[(q, L)]
        e = int(round(__import__("math").log10(r["tau"])))
        m = r["tau"] / 10 ** int(__import__("math").floor(__import__("math").log10(r["tau"])))
        ex = int(__import__("math").floor(__import__("math").log10(r["tau"])))
        cells += ["$%.2f\\times10^{%d}$" % (m, ex), str(r["events"])]
    out.append(" & ".join(cells) + r" \\")
write("tab_life.tex", out)
