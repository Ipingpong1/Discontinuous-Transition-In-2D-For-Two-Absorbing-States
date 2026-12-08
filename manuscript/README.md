# Manuscript

"Discontinuous transition into two symmetric absorbing states in two dimensions":
main text (`main.tex`, 20 pages) and Supplemental Material (`supplement.tex`, 35 pages),
revtex4-2, for Phys. Rev. E.

Version of 2026-12-08: the unified paper, rewritten after the final campaign
(`campaign/final`) following `reports/unified_direction_2026-12-06.md` and
`campaign/final/analysis/section8/RESULTS.md`. One claim (the transition is first order
with coexistence and metastability), the same droplet test at four conditions (rule V at
p = 1/2 and 0.9, rule U, rule V at r = 3/4), and the limitations in their own section.
The first-order paper of 2026-11-22 ("paper 1") is the previous commit of this folder.

Main-text sections: `introduction`, `model`, `methods`, `transition` (coexistence point),
`droplets`, `nucleation`, `lifetimes`, `fluctuations` (with wetting), `generality`,
`discussion`, `app_fronts`. Supplement: `supp_protocols`, `supp_numerics`, `supp_droplets`
(series, unseeded lattices, growth-law fits, sensitivity, bands, magnetization, rates,
front noise, lifetimes, criteria fixed before the runs), `supp_firstorder` (earlier droplet
series, decay on smaller lattices), `supp_fronts` (droplets far from the reversal),
`supp_bulk`, `supp_pretrans` (fluctuations), `supp_wetting`, `supp_sync`, `supp_survey`
(shorter series for rule U, p = 0.9, other voter weights; parameter survey), `supp_model`.

## Build

    make TECTONIC=/usr/lib/chatgpt/resources/tectonic/tectonic

`tectonic` is not on the PATH of the workstation, hence the explicit path. The Makefile
compiles main and supplement alternately, twice, because each cites labels of the other.

## Layout

- `main.tex`, `supplement.tex`, `preamble.tex`, `refs.bib`, `sections/`: the text.
- `figs/`: the figure files included by the text.
- `figure_data/`: the reduced tables each figure is drawn from, with provenance records.
- `fig_*.py`: one script per figure. Without options a script plots from `figure_data/`.
  With `--copy` or `--rebuild` it first refreshes `figure_data/` from the campaign
  folders under `~/Desktop/dn/campaign`.
- `tools/v3_figs/`: the plotting code of the V3 manuscript (formerly `paper/v3/figs`),
  24 scripts copied verbatim. Eleven figures of the text are unchanged V3 figures and
  are made by these scripts: `fig_bulk05`, `fig_drop`, `fig_drop2`, `fig_gpu_bulk`,
  `fig_gpu_fronts`, `fig_gpu_fronts5m` (all three from `fig_gpu_v2.py`),
  `fig_gpu_near20m`, `fig_lifetimes_v2`, `fig_orient`, `fig_snap`, `fig_wall05`. The
  scripts take the project root to be three levels above their folder, read `data/` and
  `campaign/` there, and write next to themselves; copy the result into `figs/`. They
  were not re-run after the move of 2026-12-01, except through `fig_relabel.py`.
- `fig_relabel.py`: re-renders four more V3 figures (`fig_flagship`, `fig_gpu_wetting`,
  `fig_rough`, `fig_spatial_v2`) with the labels of this text, by running the scripts
  in `tools/v3_figs/` with label substitutions and writing to `figs/`. Its four-panel
  `fig_flagship` is overwritten by `fig_fronts.py` (three panels), which must run after it.
- Figures made for the unified paper from `campaign/final` (shared code in `figcommon.py`;
  `--rebuild` refreshes `figure_data/` from `campaign/final/analysis/section8`):
  `fig_drop_fates.py` (counts and R_50 of the one-droplet-per-lattice series; pictures from
  the earlier series), `fig_drop_law.py`, `fig_nucleation.py` (84 quenches),
  `fig_life_L.py` (with the turnover), `fig_general_fates.py`, `fig_collapse.py`,
  `fig_fronts.py`, `fig_sync.py` (correlation length and density against r).
  `fig_active_branch.py` writes the main-text `fig_active_branch` and the Supplement's
  `fig_pretrans` (the earlier three panels with the inverse susceptibility).
- `tools/make_tables.py`: writes `sections/tab_*.tex` from `campaign/firstorder/README.md`
  and `life_summary.json`.

`make figures` runs the `fig_*.py` scripts of this folder and `tools/make_tables.py`. It
does not run the scripts in `tools/v3_figs/`.

## Before submission

`\todo{...}` marks what is still missing: author names, affiliation, funding, and the
DOI of the data deposit. `grep -rn '\\todo' .` lists them.

## Not used by the text

`figs/fig_large` (`fig_large.py`, `figure_data/large_r025`), `figs/fig_eta` and
`figs/fig_bulk_traces` are not included by the text; `sections/tab_squench.tex` and
`sections/front_sensitivity.tex` are not input. The earlier draft that holds the
update-probability material in full (`focused`) is in
`_archive/old_manuscripts_2026-12-01/dn_old/V3/focused`. In `tools/v3_figs/`, the scripts
`fig_molofsky.py`, `fig_theory.py`, `fig_theory_v2.py`, `fig_voter.py`, `fig_phase.py`,
`fig_eta.py` and `fig_orient_e15.py` make figures that this text does not use.

## Open before submission (2026-12-08)

- The four new references (`hurtado2000`, `cates2023`, `lequin2026`, `wang2020`) carry the
  metadata of `reports/lit_search_2026-12-06`; recheck them against the publishers.
- Numbers for p = 0.9 use the complete ladder (528 droplets on 167 lattices; one run was
  missing from the first reduction), see the addendum of
  `campaign/final/analysis/section8/RESULTS.md`.
