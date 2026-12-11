"""Check the numbers of the main text against the vetted sources and against the Supplement.

    python3 tools/check_numbers.py

For every numeric token of the main text (decimals, and integers of two or more digits) the script
reports (1) tokens that occur neither in the previous manuscript (../manuscript/main.tex, its
sections and its Supplement) nor in campaign/final/analysis/section8/RESULTS.md nor in
campaign/oneday/analysis/RESULTS.md (series of 2026-12-09 and checks of 2026-12-11), and (2) tokens
that do not occur in the Supplemental Material of this folder. Tokens in labels, references,
citations and file names are ignored. A token listed under (1) is either derived here from vetted
numbers or an error; each one must be accounted for in README.md ("Numbers that are new here").
"""
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
OLD = HERE.parent / "manuscript"
RESULTS = HERE.parent / "campaign" / "final" / "analysis" / "section8" / "RESULTS.md"
ONEDAY = HERE.parent / "campaign" / "oneday" / "analysis" / "RESULTS.md"
MAIN = ["introduction", "model", "coexistence", "droplets", "nucleation", "lifetimes", "generality", "discussion", "limitations"]
TOKEN = re.compile(r"(?<![\d.])(\d+\.\d+(?:\(\d+(?:\.\d+)?\))?|\d{2,}(?:\(\d+\))?)(?![\d])")


def clean(t):
    t = re.sub(r"(?m)(?<!\\)%.*$", "", t)
    t = re.sub(r"\\(?:label|ref|eqref|cite|input|includegraphics(?:\[[^\]]*\])?|bibliography|externaldocument(?:\[[^\]]*\])?)\{[^}]*\}", " ", t)
    t = re.sub(r"p\{[\d.]+\\textwidth\}", " ", t)
    t = t.replace("\\,", "").replace("{,}", "")
    return t


def tokens(t):
    return [m.group(1) for m in TOKEN.finditer(clean(t))]


def has(corpus, tok):
    return re.search(r"(?<![\d.])" + re.escape(tok) + r"(?![\d(])", corpus) is not None or \
        re.search(r"(?<![\d.])" + re.escape(tok) + r"(?!\d)", corpus) is not None


def main():
    main_text = (HERE / "main.tex").read_text() + "".join((HERE / "sections" / f"{n}.tex").read_text() for n in MAIN)
    vetted = clean((OLD / "main.tex").read_text() + "".join(p.read_text() for p in sorted((OLD / "sections").glob("*.tex")))
                   + RESULTS.read_text() + ONEDAY.read_text())
    supp = clean((HERE / "supplement.tex").read_text() + "".join(p.read_text() for p in sorted((HERE / "sections").glob("supp_*.tex")))
                 + "".join(p.read_text() for p in sorted((HERE / "sections").glob("tab_*.tex")))
                 + (HERE / "sections" / "droplet_sensitivity.tex").read_text())
    toks = sorted(set(tokens(main_text)), key=lambda s: (len(s), s))
    new = [t for t in toks if not has(vetted, t)]
    unbacked = [t for t in toks if not has(supp, t)]
    print(f"{len(toks)} distinct numeric tokens in the main text")
    print(f"(1) in neither the previous manuscript nor the two RESULTS.md files ({len(new)}): " + ", ".join(new))
    print(f"(2) not in the Supplement of this folder ({len(unbacked)}): " + ", ".join(unbacked))
    return 0


if __name__ == "__main__":
    sys.exit(main())
