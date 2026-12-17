# Data and code for "Discontinuous transition into two symmetric absorbing states in two dimensions"

Matias Ortiz Diez, Courant Institute of Mathematical Sciences, New York University
(ORCID 0009-0004-1694-5532)

Version 1.0. DOI of this record: 10.5281/zenodo.25205821.
The block maps are a separate record: 10.5281/zenodo.25205880.

This record holds the simulation code, the run manifests with their seeds, the time series,
the reduced tables, and the analysis and figure scripts of the article and of its
Supplemental Material. The article studies a two-dimensional probabilistic cellular
automaton with two symmetric absorbing states under parallel update.

If you use these files, please cite the article and this record.

## Files of the record

| File | Content | Size |
|---|---|---|
| `README.md` | this file | |
| `dn-core.zip` | the tree described below | 42 MB (141 MB unpacked) |
| `timeseries_final.tar.xz` | time series of the main series, 3,204 runs; unpacks to `campaign/final/out/` | 64 MB (262 MB unpacked) |
| `timeseries_oneday.tar.xz` | time series of the control series, 1,904 runs; unpacks to `campaign/oneday/out/` | 27 MB (102 MB unpacked) |
| `SHA256SUMS` | checksums of the files of the record and of every file inside `dn-core.zip` | |

Unpack all three archives into the same folder. The paths below are relative to `dn-core/`;
the two time-series archives must be unpacked inside `dn-core/` to land in their place.

## Where the code is

| Code | Path | Used for |
|---|---|---|
| Simulator, CPU, version 1.5 | `campaign/round2/dnsim.c` | the series of `campaign/round2`, `campaign/firstorder`, `campaign/final`, `campaign/oneday`; reference for the CUDA build |
| Simulator, CUDA backend | `campaign/v2/hpc/gpu/` (`backend.cu`, `host_loop.inc`, `gpu_api.h`, `generate.py`, `build.sh`, `validate.py`) | all large lattices (8192^2 and 16384^2) |
| Simulator, CPU, version 1.3 | `dnsim.c`, `Makefile`, `profile.py` | the early series under `data/runs` |
| Job sets | `campaign/final/`, `campaign/oneday/`, `campaign/firstorder/` | manifests (`manifest.tsv`: one row per run with its full command line and seed), initial-state lists, runner, worker, reductions |
| Analysis | `campaign/final/analysis/`, `campaign/oneday/analysis/`, `campaign/firstorder/`, `campaign/v2/analysis/`, `campaign/v3/` | reductions and fits |
| Figures | `manuscript/fig_*.py`, `manuscript/tools/v3_figs/`, `manuscript_short/fig_collapse3.py` | every figure |

Build and self-test of the CPU simulator:

    gcc -O3 -march=native -fopenmp -std=gnu11 -o dnsim campaign/round2/dnsim.c -lm
    ./dnsim --selftest

The random numbers are counter based (Philox4x32-10, keyed by the seed; the counter is the
time step, row, word and draw), so a CPU run does not depend on the number of threads or on
restarts. Every cluster job built both versions, ran `validate.py`, and compared the CUDA
build with the CPU build byte for byte on one flip table of each condition
(`campaign/final/rulecheck.sh`) before it started its runs.

## Redrawing the figures

Python 3 with numpy, scipy and matplotlib (run here with Python 3.13, numpy 2.5,
scipy 1.18, matplotlib 3.11). From `dn-core/manuscript/`:

    mkdir -p figs sections
    for f in fig_active_branch fig_collapse fig_drop_fates fig_drop_law fig_eta_rule \
             fig_fronts fig_general_fates fig_lazy fig_life_L fig_nucleation fig_p09 \
             fig_phase_focused fig_sync fig_window_lifetimes; do python3 $f.py; done
    for f in fig_bulk05 fig_drop fig_drop2 fig_gpu_v2 fig_gpu_near20m fig_lifetimes_v2 \
             fig_orient fig_snap fig_wall05; do python3 tools/v3_figs/$f.py; done
    python3 fig_relabel.py && python3 fig_fronts.py
    python3 tools/make_tables.py
    (cd ../manuscript_short && python3 fig_collapse3.py)

The scripts of `manuscript/` write to `manuscript/figs/`; those of `tools/v3_figs/` write
next to themselves and also rewrite a few small result files under `campaign/v3/results`
(bootstrap intervals there can move in the last digits). `manuscript_short/figs/` holds the
29 figure files of the article and its Supplemental Material for comparison. On 2026-12-14
all 29 were redrawn from an unpacked copy of this tree and agreed with those files pixel for
pixel at 80 dpi; the six tables written by `make_tables.py` were identical.

| Figure file | Script | Input |
|---|---|---|
| `fig_active_branch`, `fig_pretrans` | `fig_active_branch.py` | `manuscript/figure_data/active_branch` |
| `fig_drop_fates` | `fig_drop_fates.py` | `figure_data/drop_fates` |
| `fig_drop_law` | `fig_drop_law.py` | `figure_data/drop_law` |
| `fig_nucleation` | `fig_nucleation.py` | `figure_data/nucleation` |
| `fig_life_L` | `fig_life_L.py` | `figure_data/life_L` |
| `fig_collapse3` | `manuscript_short/fig_collapse3.py` | `figure_data/collapse` |
| `fig_general_fates` | `fig_general_fates.py` | `figure_data/general_fates` |
| `fig_flagship` | `fig_fronts.py` | `figure_data/fronts` |
| `fig_sync`, `fig_lazy` | `fig_sync.py`, `fig_lazy.py` | `figure_data/sync`, `figure_data/lazy` |
| `fig_eta_rule`, `fig_p09`, `fig_phase` | `fig_eta_rule.py`, `fig_p09.py`, `fig_phase_focused.py` | `figure_data/eta_rule`, `p09`, `phase` |
| `fig_window_lifetimes` | `fig_window_lifetimes.py` | `figure_data/window_lifetimes` |
| `fig_gpu_bulk`, `fig_gpu_fronts`, `fig_gpu_fronts5m` | `tools/v3_figs/fig_gpu_v2.py` | `campaign/v2/results/gpu` |
| `fig_bulk05` | `tools/v3_figs/fig_bulk05.py` | `campaign/v2/results/bulk`, `data/runs/E13_bulk05` |
| `fig_drop` | `tools/v3_figs/fig_drop.py` | `data/runs/E14_drop05`, `data/runs/R2_seed22`, `campaign/v2/results/drop_fronts` |
| `fig_drop2` | `tools/v3_figs/fig_drop2.py` | `campaign/v3/results/fronts_review` |
| `fig_gpu_near20m`, `fig_rough` | `tools/v3_figs/fig_gpu_near20m.py`, `fig_rough.py` (through `fig_relabel.py`) | `campaign/v3/results/film_endpoint` |
| `fig_lifetimes_v2` | `tools/v3_figs/fig_lifetimes_v2.py` | `campaign/v2/results/cpu_lifetimes` |
| `fig_orient` | `tools/v3_figs/fig_orient.py` | `campaign/v2/results/fronts`, `data/runs/E15_orient` |
| `fig_snap` | `tools/v3_figs/fig_snap.py` | `data/snap` |
| `fig_wall05` | `tools/v3_figs/fig_wall05.py` | `campaign/v2/results/wetting`, `data/figdata/E16_wall` |
| `fig_gpu_wetting`, `fig_spatial_v2` | `fig_relabel.py` | `campaign/v2/results/gpu_wetting`, `spatial_correlations` |

The fitted values quoted in the article are collected in
`campaign/final/analysis/section8/RESULTS.md` and `campaign/oneday/analysis/RESULTS.md`,
with the script and the output file behind each.

## Conditions and run names

The article's claim concerns the first condition. The second and third repeat the droplet
test. The fourth is reported in the Supplemental Material and is not part of the claim.

| Tag in file names | Condition | Control parameter |
|---|---|---|
| `r1` | rule of Eq. (1), p = 1/2, parallel update | q |
| `p09` | the same rule at p = 0.9 | q |
| `r075` | p = 1/2, update probability r = 3/4 | q |
| `eta` | second rule ("rule U" of the Supplemental Material) | eta |

File names give the control parameter as `g`, whatever the condition: `g0.04590` is
q = 0.04590 for the first three and eta for the fourth. `L` is the linear lattice size, `R`
the initial radius of a seeded droplet, `s` the index of the run. Example:
`h2_drop_r1_g0.04590_R500_s3` is run 3 of the absorbing droplets of initial radius 500 at
q = 0.04590 on 8192^2 sites. The families (`h1_quench`, `h2_drop`, `h2_act`, `h2_twin`,
`h3_life`, `band_*`, `lad_*`, `ladact_*`, `ladtw_*`, `qn_*`, `a_*`, `st_*`) are described at
the top of `campaign/final/make_manifest.py`, those of the control series in
`campaign/oneday/README.md`.

The lowest value of the control parameter of each condition is not stationary during the
measurement (see the Limitations section of the article); fits that include it will not
return the quoted values.

## File formats

- Time series (`*.txt`): header lines starting with `#` give the simulator version, the
  lattice, the number of steps, the seed, the flip table for each state and number of live
  neighbors, and the initial condition. Columns: `t alive_frac rho_bond flip_frac iface_frac`
  (time step, fraction of live cells, density of unlike nearest-neighbor bonds, fraction of
  cells flipped in the step, fraction of cells with at least one unlike neighbor).
- Summary files (`*_summary.json`): one entry per run or per droplet with the fitted rate,
  the mean radius and the fate; the keys are explained in the analysis script that writes
  each file (`campaign/firstorder/drop/analyze_drop.py`, `analyze_quench.py`).
- `manuscript/figure_data/*/provenance.json`: the source files of each reduced table with
  their SHA-256 values. Paths are relative to `dn-core/`. A source whose text was changed
  for this record (see below) no longer has the recorded value; `SHA256SUMS` lists the
  values of the files as deposited.
- Block maps and correlation files (`*.blk.npz`, `*.corr.npz`) are in the second record.
  A block map holds, at each stored time, the number of live cells (`ones`) and of unlike
  bonds (`bond`) in each block of `block` x `block` cells.

## What is not here

Lattice configurations were not kept. The raw output of the earlier series
(`campaign/v2`, `campaign/v3`, most of `data/runs`) is represented by its reductions.
Scheduler logs are left out. Absolute paths, account names, host names and addresses in
text files were replaced by placeholders (`$HOME`, `$SCRATCH`, `USER`, `SLURM_ACCOUNT`,
`CLUSTER_HOST`); nothing else was edited. The job scripts therefore need these values set
before they can be submitted. The folders `campaign/*/README.md` are working notes kept as
written; where they differ from the article, the article holds.

## Use of AI tools

As stated in the article: the CPU and CUDA simulators and the scripts in this record that
generate and submit the jobs, reduce the output, fit the laws and draw the figures were
written with Claude (Anthropic; models Opus 5, Opus 5.5, Fable 5, Fable 5.1 and Fable 5.2)
through the Claude Code tool, under the author's direction. No other AI tool was used. The
author takes responsibility for the complete work.

## License

Code (all `.c`, `.cu`, `.h`, `.inc`, `.py`, `.sh`, `.slurm`, `.sbatch` files and
`Makefile`): MIT License, see `LICENSE-CODE`. Everything else (data, tables, figure files,
documentation): Creative Commons Attribution 4.0 International, see `LICENSE-DATA`.

## Contact

Matias Ortiz Diez, Courant Institute of Mathematical Sciences, New York University.
