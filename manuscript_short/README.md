# Short manuscript (2026-12-09)

"Discontinuous transition into two symmetric absorbing states in two dimensions":
a trimmed version of `../manuscript/` (commit 7ab76db), written as a new text. The folder
`../manuscript/` is not changed by anything here.

- `main.tex`: 14 pages, of which 12 are text, figures and tables and 2 are references
  (six figures, two tables). Was 20 pages in `../manuscript/`, 13 before the update of 2026-12-11.
- `supplement.tex`: 45 pages. Was 35; it now also holds what left the main text.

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

## Update of 2026-12-11: the last cluster day

Source: `../campaign/oneday/analysis/RESULTS.md` (series of 2026-12-09/10, 1,904 runs, and the
checks of 2026-12-11 in `an_gap.py`). No fitted number of the paper changes; the new droplets do
not enter the pooled fits. `main.tex` is now 14 pages, `supplement.tex` 45.

Main text:

- Coexistence point, (ii): the fine series of flat fronts at p = 1/2, zero 0.0459398(4), slope
  7.6(4), next to the earlier 0.0459417(12).
- Table of the three conditions, row "flat fronts": fine-grid zeros 0.0459398(4), 0.0120192(4),
  0.0434922(5) (were 0.0459417(12), 0.012019(1), 0.043493(1), which stay in the Supplement).
- Droplets on smaller lattices: one sentence each in the methods, in the droplet section
  (R_50 = 321 and 459) and in "Other conditions" (within 10% at the four values).
- "Other conditions": the droplet fit lies 1.8 and 1.6e-6 above the front zero (was "agrees
  within 2.5e-6").
- Limitations: new item "Reversal point" (fronts below droplets by 0.8, 1.8, 1.6e-6 at 1.3, 2.5,
  2.3 SE; no shared configurations; what each value depends on; origin not established; q* good
  to about 2e-6). "Stationarity" rewritten: stationary at 3, 2 and 2 values of q, the lowest
  value of each condition not stationary, and the smallest quoted critical radius (310) is one
  of those. "Range": closest critical radius 6 to 9e-6 below q* at p = 0.9 and r = 3/4.
  "Growth law": a correction at radius below 400 is visible at p = 1/2.
- AI Use Disclosure: a draft in place of the placeholder, with `\todo` marks for what only the
  authors can state, and one draft sentence at the end of the methods.
- Style: about fifteen sentences of the form "statement: explanation" split or rejoined, and two
  aphoristic sentences made plain. The set of numeric tokens is unchanged by these edits.

Supplement: new subsection "Flat fronts on a fine grid, and droplets on smaller lattices"
(`sections/supp_fine.tex`, four tables); three rows per condition in the table of series; one row
in the table of the four conditions; pointers in "Unseeded lattices" and "Criteria fixed before
the runs".

Edits of 2026-12-11, evening (Matias, project chat: use 460, keep the title, state parallel
update early):

- Abstract and Introduction: the critical radius runs "from 460 to 1780" (was 310 to 1780). 460
  is the radius of the law at q = 0.04590 (463), the lowest value at which the active phase is
  stationary; 310 belongs to q = 0.04588, where it is not. The body and the tables keep 310.
- "Toward continuous time": "six correlation lengths ... 1300 ... 1900" (was four, 900, 1300).
  Six is R_50 / xi = 484 / 76.8 (law: 463 / 76.8) at q = 0.04590; 1300 and 1900 are six times
  216 and 320. These two products and the rounding 460 are the only new numeric tokens.
- Limitations, "Stationarity": last sentence says which range the abstract quotes.
- "under parallel (synchronous) update" now opens the claim sentence of the abstract and of the
  Introduction. The title is unchanged.

`tools/check_numbers.py` now also reads `../campaign/oneday/analysis/RESULTS.md` as a vetted
source.

## Polish pass of 2026-12-13

No measured number changes; `make check` lists only the author's e-mail and ORCID digits as new
tokens. Both PDFs build without undefined references or citations (14 and 45 pages).

- Front matter: author name, e-mail and ORCID (footnote); "no external funding"; the NYU HPC
  acknowledgment sentence with a `\todo` until its wording is confirmed.
- Data availability: rewritten for two Zenodo records (core data and code; block maps), cited as
  `dndata_core` and `dndata_maps` in `refs.bib` with `\todo` DOIs. The earlier text promised final
  configurations and a rebuild procedure with checksums.
- Terminology: "parallel update" throughout, with "(synchronous)" only as the gloss in the abstract
  and the Introduction; "update probability r" in place of "lazy", "synchrony" and "asynchrony" in
  the Supplement; live and dead defined in the main text; "second series" in place of "earlier
  series" for the cross-check droplets, as in the main text.
- Cross-references: "Appendix of the main paper" (two places; the main paper has no appendix) now
  point to Supplement sections; "Supplemental Sec." inside the Supplement is "Sec."; the table of
  structure-factor values (`tab:oz`) points to the bulk runs it comes from and is cited from the
  main text.
- Stale number: q*(1/4) = 0.03971(1) in the survey section is 0.039713(5), as everywhere else.
- Process language removed from the Supplement ("preceded", "superseded", "kept here", "left to a
  separate study", "an early series"); two paragraphs without a heading moved under one.

Second round, same day (Matias, project chat, 2026-12-14 04:15 UTC):

- Affiliation: Courant Institute of Mathematical Sciences, New York University.
- AI Use Disclosure: the author's statement on direction and verification is in, in the singular;
  the methods sentence on AI use stands without its `\todo`. Following the APS policy page (read
  2026-12-13: AI use for figure generation "should be mentioned and explained in the figure
  caption"), each of the six main-text captions ends with one sentence, and the Supplement says it
  once in its opening paragraph.
- Cost paragraph of the Supplement: about 600 GPU hours in total (the author's figure), H200 and
  L40S devices; the two recorded allocations (58.4 and 39.8 GPU hours) are kept as parts of it.
- Wetting section: the numbers and the paragraph on complete wetting that appeared twice appear
  once. Survey sections: "reversal point" and "reversal line" in place of "threshold", "invasion
  boundary" and "invasion scale"; "disk" and "hole" are defined against "active patch" and
  "absorbing droplet" where the figure legend uses them; guarded sentences shortened. The set of
  numeric tokens of the Supplement is unchanged by these edits.

Third round (Matias, project chat, 2026-12-14 04:21 UTC): the disclosure names the model versions
he listed, says that the CPU and CUDA simulators were written with the tool and that no other AI
tool was used; the methods sentence now covers the simulators as well. The period "October to
December 2026" is from the dated records of the project (earliest files 2026-10-14), not from him.

DOIs reserved by Matias on 2026-12-14 (deposit thread): core record 10.5281/zenodo.25205821, block
maps 10.5281/zenodo.25205880; both are in `refs.bib`. The record titles in `refs.bib` are
provisional and must match the titles on Zenodo.

The NYU HPC acknowledgment sentence was checked against the NYU HPC documentation page on
2026-12-14 and its `\todo` removed. No `\todo` is left in either document.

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

- `\todo{...}`: authors, affiliation, funding, data DOI, and the open items of the AI Use
  Disclosure (a draft since 2026-12-11) and of the draft sentence on AI use in the methods.
- References checked online on 2026-12-09: `lequin2026` (arXiv:2608.05251, title and authors
  confirmed; unrefereed preprint, theory section not re-read), `cates2023` and `wang2020`
  (Crossref metadata confirmed), `hurtado2000` (arXiv abstract confirmed; volume and page not
  confirmed).
- The Supplement is 45 pages. Sections that back nothing in this main text and could be cut:
  wetting, droplets far from the reversal, the parameter survey and the pair approximation.
