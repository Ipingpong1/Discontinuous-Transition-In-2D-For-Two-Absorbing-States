# Workstation series for the PRE draft (November 2026)

Runs behind Supplemental Table SI of `~/Desktop/Projects/dn/V3/focused`: the
lifetimes below q*, the second rule, the update-probability (synchrony) series
and its controls, voter weight p = 0.9, and the 16-run front reversal.  All use
the CPU simulator `../../dnsim` (v1.3), one thread per run, on a 16-thread
workstation.  The first lifetime series is in `../window_lifetimes`.

## Layout

| File | Purpose |
| --- | --- |
| `make_tasks.py <campaign>` | writes `<campaign>/manifest.tsv` (name, stop density, simulator arguments); seeds come from a `numpy` `SeedSequence` with an entropy fixed per campaign |
| `pool.py <campaigns> --jobs 16 [--resume]` | runs the manifests, output in `<campaign>/out`, outcome of every task in `<campaign>/status.tsv` |
| `validate_out.py <campaigns>` | integrity check of every output (complete numeric records, increasing times, finished or stopped below the stop density) |
| `analyze.py bulk\|front ...` | reductions: late-window density and L^2<m^2>, half-density events, front velocities per time window and their zero; `--threshold x --tag thrx` repeats the front reduction with the band edge at another fraction of the interior density and writes `front_..._thrx.csv` |
| `lazy_reduce.sh <r>` | the two reductions for update probability r with all times scaled by 1/r; fronts with the band edge at 0.3 (main tables), 0.5 and 0.7 of the interior density |
| `lazy7_reduce.sh` | reduction of the longer runs near q*(r) |
| `qstar16_reduce.py` | the 16-run front series: fitted and end-point velocities per window, their zeros, and the fate of every band; writes `qstar16/summary.json` |
| `decay2_reduce.py` | decay below the reversal at L = 1024 and 2048 for p = 0.9 and the second rule: half-density times, their relative spread, and \|m\| at half density; writes `decay2/summary.json` |
| `long_fit.py <front.csv> <bulk.csv>` | front zero and Curie-Weiss extrapolation from the reduced tables of a long series (`lazy8` to `lazy14`) |
| `hpc_r025/` | job set for the cluster (GPU backend): bulk runs at r = 1/4 on L = 4096, 8192 and 16384 around the reversal, physical time 3e6, with snapshot correlations; run 2026-11-16 (jobs 23319944 to 23319947, all 116 runs complete, 39.8 GPU-hours); analysis `analyze_oz.py`, results in its README; Sec. V D, Fig. 10 (`fig_large.py`) |
| `long_windows.py <r> <T> <front campaigns> <bulk campaigns>` | dependence of the long-protocol estimates on the time window: front zero in successive windows (also for band edges at 0.15, 0.5 and 0.7 of the interior density), Curie-Weiss fit for chi averaged over each quarter of the runs; writes `window_checks.json` |

Set `OMP_NUM_THREADS=1` for any simulator call made by hand.  When restarting the
queue, stop the `python3 pool.py` process itself and check that only one is
running; `--resume` skips finished tasks and reruns unfinished ones from the
start with the same seed.

## Campaigns

| Directory | Content | Used in |
| --- | --- | --- |
| `eta`, `eta2` | second rule w(j) = alpha R(j) + eta [j in {1,2,4,5}], alpha = 1/2: strip fronts (2048 x 4096, 4 runs, 5e5 steps) and bulk (L = 1024, 8 runs, 1e6 steps) | Sec. VI A, `fig_eta_rule.py` |
| `eta3` | second rule, L = 2048, eta = 0.01286 and 0.01290, 4 runs, 2e6 steps | Sec. VI A |
| `lazy`, `lazy2`, `lazy3`, `lazy4` | update probability r = 1/2, 1/4, 1/8, 1/16 at p = alpha = 1/2: strip fronts to physical time 5e4, bulk L = 1024 to physical time 2e5 | Sec. V, `fig_lazy.py` |
| `lazy5` | r = 3/4, same protocol | Sec. V |
| `lazy6` | r = 1 (control of the short protocol), 0.9 and 0.6 | Sec. V |
| `lazy7` | longer runs (physical time 5e5) at two probabilities near q*(r) for r = 0.9, 3/4, 0.6, 1/2; L = 1024 (8 runs) and 2048 (4 runs, upper probability) | Sec. V, `figure_data/lazy/stationarity.csv` |
| `window2` | lifetimes below q* at r = 1: L = 1024, q = 0.04574, 0.04582; L = 2048, q = 0.04570, 0.04578, 0.04586; 8 runs, 2e6 steps | Sec. IV E, `fig_window_lifetimes.py` |
| `window3` | lifetimes below q* at r = 1: L = 4096, q = 0.04570, 0.04578; 4 runs, stopped after decay (run by a second `pool.py --jobs 8` while `eta3` used eight threads) | Sec. IV E |
| `quench` | L = 1024, equilibrated at q = 0.0462 for 5e4 steps, then continued at q = 0.04570, 0.04578, 0.04586; 8 runs, 2e6 steps | Sec. IV E |
| `p09` | voter weight p = 0.9: strip fronts (4 q, 4 runs, 1e6 steps) and bulk (L = 1024, 11 q, 8 runs, 1e6 steps) | Sec. VI B, `fig_p09.py` |
| `p09b` | voter weight p = 0.9: L = 2048, q = 0.01200, 0.01204, 0.01208; 4 runs, 2e6 steps (log `pool_queue7.log`) | Sec. VI B |
| `decay2` | decay below the reversal at L = 2048: p = 0.9, q = 0.01192 (8 runs, up to 1.5e6 steps) and the second rule, eta = 0.01270, 0.01276 (8 runs, up to 1e6 steps); run with `--jobs 4` beside `p09b` (log `pool_queue9.log`) | Sec. VI A, B, `decay2_reduce.py`, `figure_data/decay2/summary.json` |
| `lazy8` | r = 3/4 with runs of 1e6 steps (physical time 7.5e5): strip fronts at 4 q (4 runs) and bulk L = 1024 at 14 q (8 runs) (log `pool_queue8.log`) | Sec. V |
| `lazy9` | r = 1/2 with the same long protocol and physical time as `lazy8` (runs of 1.5e6 steps): strip fronts at 4 q (4 runs) and bulk L = 1024 at 14 q (8 runs) (log `pool_queue10.log`) | Sec. V |
| `lazy10` | r = 1/2, same protocol: four more strip runs at q = 0.04136 and 0.04144 and eight at 0.04140 (eight per probability with `lazy9`), and bulk L = 2048 at q = 0.04136, 0.04144, 0.04152 (4 runs) (log `pool_queue11.log`) | Sec. V |
| `lazy12` | r = 1/2, same protocol: more bulk L = 1024 runs near the reversal (24 runs in all at q = 0.04144, 0.04152, 0.04162, 0.04176; 16 at 0.04148, 0.04195, 0.04220, 0.04255, counting those of `lazy9`) (log `pool_queue12.log`) | Sec. V |
| `lazy11` | r = 1/4 with the same long protocol and physical time (runs of 3e6 steps): strip fronts at 5 q (4 runs) and bulk L = 1024 at 14 q (8 runs) (log `pool_queue13.log`) | Sec. V |
| `lazy13` | r = 1/4, same protocol: eight strip runs at q = 0.03972 and four more at 0.03968 and 0.03976 (eight per probability with `lazy11`), and bulk L = 2048 at q = 0.03968, 0.03976, 0.03984 (4 runs) (log `pool_queue14.log`) | Sec. V |
| `lazy14` | r = 1/4, same protocol: more bulk L = 1024 runs near the reversal (24 runs in all at q = 0.03976, 0.03984, 0.03992, 0.04004; 16 at 0.03980, 0.04020, 0.04042, 0.04075, counting those of `lazy11`) (log `pool_queue15.log`) | Sec. V |
| `lazy15` | r = 1/4, same protocol: eight strip runs at q = 0.03970 and eight more at 0.03968 (sixteen there with `lazy11` and `lazy13`); gives q*(1/4) = 0.039713(5) (log `pool_queue16.log`) | Sec. V |
| `qstar16` | 16 strip-front runs (2048 x 2048, 2e6 steps) at q = 0.04592, 0.04594, 0.04596 | Appendix, `qstar16_reduce.py`, `figure_data/qstar16/summary.json` |

The figure scripts of the draft copy the reduced tables into its `figure_data`
directory (`fig_lazy.py --copy`, `fig_eta_rule.py --copy`, `fig_p09.py --copy`,
`fig_window_lifetimes.py --reduce`).

Each campaign has its own seed entropy, with one exception: `window3` uses the
same entropy as `eta2`, so its eight seeds equal the first eight of that
campaign.  The two series simulate different rules on different lattices, and
the seeds within the lifetime series (`../window_lifetimes`, `window2`,
`window3`, `quench`) are all distinct.

The file-name tags of the update-probability series are `r0.5`, `r0.25`,
`r0.125`, `r0.0625`, `r0.75`, `r0.9`, `r0.6` and `r1`; time in those files is in
steps, and physical time is r times the step count.

## Short fit windows place the front zero too low

The band edge of the tracker is an outer envelope (row-averaged interface density above 0.3 of the
interior value).  While the fronts roughen the density profile across a front broadens, so this edge
moves outward relative to the mean front position and adds a positive transient to the velocity.
In the long runs at r = 1/2 the zero rises from 0.04127 (physical time 0.5-0.9e5) to 0.04138 (from
2e5 on); with the edge at 0.5 it is 0.04135 already in the first of these windows, and with 0.7 the
early zeros lie above the late ones.  Over physical time 1.9-7.5e5 edges at 0.15 to 0.7 agree to
2e-5.  The survey series (`lazy` to `lazy6`, fronts fitted over physical time 2e4-5e4) are therefore
reduced with the edge at 0.5 for the position of the reversal, and their bulk runs (physical time
2e5) are not used for the separation of the two points.

Cost: the `status.tsv` files of all campaigns in this directory and of `../window_lifetimes` sum to 1150 thread-hours on the 16-thread workstation (AMD Ryzen 7 9800X3D).
