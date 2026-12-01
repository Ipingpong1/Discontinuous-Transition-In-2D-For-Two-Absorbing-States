# Manuscript

"Discontinuous transition into two symmetric absorbing states in two dimensions":
main text (`main.tex`, 24 pages) and Supplemental Material (`supplement.tex`, 23 pages),
revtex4-2, for Phys. Rev. E. This is the first-order paper ("paper 1") written on
2026-11-22. Until 2026-12-01 it lived in `dn_old/V3/paper1`.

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
  in `tools/v3_figs/` with label substitutions and writing to `figs/`.
- `tools/make_tables.py`: writes `sections/tab_*.tex` from `campaign/firstorder/README.md`
  and `life_summary.json`.

`make figures` runs the `fig_*.py` scripts of this folder and `tools/make_tables.py`. It
does not run the scripts in `tools/v3_figs/`.

## Before submission

`\todo{...}` marks what is still missing: author names, affiliation, funding, and the
DOI of the data deposit. `grep -rn '\\todo' .` lists them.

## Not used by the text

`figs/fig_large` (`fig_large.py`, `figure_data/large_r025`) and `figs/fig_eta` are not
included by the text. `fig_large` belongs to the material on reduced update probability
that was held back for a second paper. The earlier draft that holds that material in
full (`focused`) is in `_archive/old_manuscripts_2026-12-01/dn_old/V3/focused`. In
`tools/v3_figs/`, the scripts `fig_molofsky.py`, `fig_theory.py`, `fig_theory_v2.py`,
`fig_voter.py`, `fig_phase.py`, `fig_eta.py` and `fig_orient_e15.py` make figures that
this text does not use.
