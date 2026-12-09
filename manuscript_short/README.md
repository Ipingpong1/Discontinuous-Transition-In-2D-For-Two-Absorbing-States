# Short manuscript (2026-12-09)

"Discontinuous transition into two symmetric absorbing states in two dimensions":
a trimmed version of `../manuscript/` (commit 7ab76db), written as a new text. The folder
`../manuscript/` is not changed by anything here.

- `main.tex`: 13 pages, of which 11 are text, figures and tables and 2 are references
  (six figures, two tables). Was 20 pages.
- `supplement.tex`: 42 pages. Was 35; it now also holds what left the main text.

## Claim and scope

The main text makes one claim: in a two-dimensional parallel-update automaton with exactly two
symmetric absorbing states (Eq. 1 at p = alpha = 1/2), the direct transition is fully first
order. The evidence is, in order: the stationary disordered active phase at the front reversal;
critical droplets on both sides of the reversal (counts first, growth law second); decay by
nucleation after a quench; and the turnover of the lifetime with lattice size. Two further
conditions of the same rule (p = 0.9, and update probability r = 3/4) repeat the droplet test in
one short section. The second rule ("rule U") is not part of the claim: the main text gives it
one paragraph and the Supplement reports it in full with the reasons (Sec. "Why rule U is not
counted"). Update probabilities r <= 1/2 are stated as open. Limitations have their own section.

## What moved from the main text to the Supplement

| Item of `../manuscript/main.tex` | Now |
|---|---|
| Appendix (front crossings), Fig. `fig_flagship` | Supplement, "Coexistence point: bulk density and front crossings" (`supp_frontcross.tex`) |
| Table of the four flip tables, Eq. for rule U, snapshot figure | Supplement, "Rules and flip tables" (`supp_rules.tex`) |
| Four-column table of conditions, full table of critical radii, fates figure of the other conditions, all text on rule U | Supplement, "The four conditions: summary, and rule U" (`supp_conditions.tex`) |
| Table of critical radii at p = 1/2 | part of the full table in the Supplement; the numbers stay in the text |
| Counts of grown droplets at p = 1/2 (were listed in the text) | new Supplement table "Counts for rule V at p = 1/2" (from `../manuscript/figure_data/drop_fates/fates.csv`) |
| Quench table, Avrami exponents, preparation independence | Supplement, "Nucleation rates" |
| Comparison of B with the front noise (uses the 2026 preprint) | Supplement only, "Front noise"; the main text cites the preprint for the form of the rate and in the limitations |
| Small-lattice lifetime details | Supplement, "Lifetimes" |
| Table and figure of the update-probability series | Supplement, "Update probability r < 1" |
| Subsection "Fluctuations and wetting" | dropped from the main text; one sentence on wetting in the Discussion; Supplement sections unchanged |
| Sentence "B about three times smaller at r = 3/4" | not in the main text; the Supplement keeps the factor 2.9 to 3.3 with its caveats |

The Supplement sections copied from `../manuscript/sections/supp_*.tex` are unchanged except for
cross-references and the additions listed above. Their prose was not restyled.

## Build and checks

    make TECTONIC=/usr/lib/chatgpt/resources/tectonic/tectonic
    make check

`make check` runs `tools/check_numbers.py`: every numeric token of the main text is looked up in
the previous manuscript and in `campaign/final/analysis/section8/RESULTS.md`, and in the
Supplement of this folder. On 2026-12-09 no token of the main text is absent from the vetted
sources (the eight tokens it prints are years in citation keys). The tokens it lists as absent
from the Supplement are roundings of Supplement values (111 for 110.6, 77(2) for 76.8(2.1),
3.2(2) for 3.21(15), 7.5(3) for 7.51(26), 8.8(3) and 7.4(4) for 8.77 and 7.43, 25.4(1) for
25.38(10), 0.209 for 0.2087 to 0.2088, 1780 for 1776, the interval ends of q*), arithmetic on
tabulated values (135, 6.5), a literature value (0.73), figure window sizes and years.

`python3 fig_collapse3.py` redraws the one figure that differs from `../manuscript/figs`: the
collapse figure with three conditions (no rule U), from `../manuscript/figure_data/collapse`.
All other figures are copies of the PDFs in `../manuscript/figs`.

## Numbers that are new here

None is a new measurement. These are derived from tabulated values because the main text now
covers three conditions instead of four:

- "0.24 to 0.29" for the interface density at the reversal (was 0.22 to 0.29 with rule U).
- "at most 1 droplet of 32 at the smallest radius" for the six values of q at p = 0.9 and
  r = 3/4 (was "at most 19%" over nine values; from `../manuscript/figure_data/general_fates`).
- R_50 above the law "by 5% to 12%" (was 5% to 19%).
- Curvature coefficient of the active patches larger "by 25% to 57%" (was 25% to 75%).
- Absorbed regions "of radius 300 to 570" in the unseeded lattices (was 300 to 900).
- "eight measured speeds" of the cut bands (count of the listed values).
- Supplement only: mean rates at q = 0.04594 by radius, and the mean-to-median ratios of the
  lifetimes at q = 0.04594 (from `drop_law/droplets.csv` and `life_L/life_summary.json`), and the
  flip fraction 0.2087 to 0.2088 (from `campaign/v3/results/bulk_activity/runs.csv`).

One statement was changed for accuracy, not style: Hurtado and Munoz (2000) is now cited for a
first-order transition of Lipowski's model under parallel update, which is what its abstract
says; "shows hysteresis" came from a later thesis.

## Open before submission

- `\todo{...}`: authors, affiliation, funding, data DOI, and the AI Use Disclosure section
  (placeholder text states what APS asks for).
- References checked online on 2026-12-09: `lequin2026` (arXiv:2608.05251, title and authors
  confirmed; unrefereed preprint, theory section not re-read), `cates2023` and `wang2020`
  (Crossref metadata confirmed), `hurtado2000` (arXiv abstract confirmed; volume and page not
  confirmed).
- The Supplement is 42 pages. Sections that back nothing in this main text and could be cut:
  wetting, droplets far from the reversal, the parameter survey and the pair approximation.
