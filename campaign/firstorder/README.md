# First-order tests at r = 1 (cluster series of 2026-11-20)

Purpose: turn the evidence that the transition of the fully parallel rule (p = alpha = 1/2,
front reversal q* = 0.04594(2), extrapolated divergence of the susceptibility q_s = 0.0457) is
discontinuous from "numerical evidence" into measurements inside the window q_s < q < q*.
Requested by the user on 2026-11-20 after a literature check (`../theory/LITERATURE.md`, section
of 11-20). All three tests are reduced; the last section before "Storage" summarises them.

## Tests

| # | What | Where | Runs | Cost (estimate) |
|---|---|---|---|---|
| 1 | L = 8192, q = 0.04580 ... 0.04600 in steps of 2e-5, 8 runs, 5e6 steps, snapshots every 1e5 steps | `gpu/`, family `scan_L8192` | 88 | 14 GPU-h |
| 2 | L = 16384, q = 0.04592 and 0.04596, 16 runs, 5e6 steps, snapshots every 1e5 steps | `gpu/`, family `seeds_L16384` | 32 | 20 GPU-h |
| 3 | lifetime against L = 64 ... 512 (steps of 64) at q = 0.04594, 0.04590, 0.04598, 64 runs each, at most 2e7 steps | `lifeA`, `lifeB`, `lifeC` (CPU) | 1536 | below 1800 core-h |

What each is meant to settle:

1. Density, susceptibility chi and correlation length xi (structure factor of the snapshots)
   measured through q* instead of extrapolated to q_s; whether the active phase at
   0.04580 ... 0.04592 holds a plateau for 5e6 steps on 8192^2 sites.
2. A stationarity bound at q* -+ 2e-5 from 16 runs (the v2 GPU series has 4, without snapshots).
3. With a line tension between the phases the lifetime of the active phase at the reversal grows
   exponentially with L; at a generalized-voter point it grows as L^2 ln L. The existing lifetimes
   above the reversal already look exponential (`../v2/results/cpu_lifetimes`: medians 1.8e4,
   3.8e5, about 1e7 steps at L = 64, 128, 192 for q = 0.046359), but there are none at q*.

Not included (tests 4 and 5 of the plan): counting nucleated absorbing droplets after a quench,
and the critical radius of absorbing holes.

## Files

- `make_tasks.py` (CPU task lists), `run_pool.py` (wraps `../strengthen/pool.py`; simulator
  dnsim v1.5, `../round2/dnsim.c`), `life_reduce.py` (lifetimes with censoring, table
  `life_summary.json`), `life_fits.py` (plateau density, shape of the lifetime distribution,
  likelihood fits against L and q; `life_fits.json`).
- `droplets.py`: absorbed regions in a final lattice state (checkpoint), with block-density maps.
- `cpu/`: CPU job set, copied from `../rodrigues/hpc` (`push.sh CAMPAIGN...`, on the cluster
  `submit.sh CPUS TIME CAMPAIGN...`, `sync.sh CAMPAIGN...`). Account `torch_pr_1342_general`,
  partition `cs`, cluster root `/scratch/mo2273/dn_fo`.
- `gpu/`: GPU job set, copied from `../strengthen/hpc_r025` with a new `make_manifest.py`, the
  rule check for the r = 1 flip table, and its own directories (`/scratch/mo2273/dn_fo/gpu_code`,
  `/scratch/mo2273/dn_fo/gpu`). `reduce.py` and `analyze_oz.py` were adapted on 2026-11-21 (see the results of test 1). Account
  `torch_pr_1342_courant`, partition `h200_courant`.
- Run names: `<family>_r1_q<q>_L<L>_s<i>` (GPU), `life_q<q>_L<L>_s<i>` (CPU).

## Checks before submission (workstation)

- `cpu/job_body.sh` on a local copy of the cluster layout with `lifetest` (8 runs, L = 64, 128):
  build, self-test passed, 8 of 8 finished, peak memory 99 MB.
- `gpu/runner.py` with the CPU binary on `manifest_test.tsv` (families `pilot`, `scan_L8192` at
  L = 256, 512): all runs complete, snapshots reduced. `gpu/rulecheck.sh` passes for two copies of
  the CPU binary. The CUDA build is validated bit for bit against the CPU build at the start of
  every job.
- Available memory on the workstation unchanged through the tests (9.9 GB before and after).

## Submission record (2026-11-20, about 23:08 local)

| Job | Content | Resources | Limit |
|---|---|---|---|
| 23924054 | `lifeA` (q = 0.04594) | 64 CPUs | 12 h |
| 23924055 | `lifeB` (q = 0.04590) | 64 CPUs | 12 h |
| 23924056 | `lifeC` (q = 0.04598) | 64 CPUs | 12 h |
| 23924057 | GPU `pilot` (two short runs) | 1 GPU | 45 min |
| 23924078_[1-3] | GPU `scan_L8192` | 3 GPUs | 6 h |
| 23924079_[1-4] | GPU `seeds_L16384` | 4 GPUs | 8 h |

The GPU partition had 166 jobs pending at submission, so the GPU jobs may wait. The production
GPU jobs were submitted without waiting for the pilot because each job stops if its own
validation fails. Resubmitting any of them is safe (finished runs are skipped; GPU runs resume
from checkpoints, CPU runs that were cut off restart with the same seed).

Status at 01:06 on 2026-11-21 (jobs still running, nothing reduced):

- GPU `pilot` completed in 3 min: rule check and CPU/GPU validation passed, 5.5e11 site updates
  per second at L = 8192 and 5.6e11 at L = 16384. All seven production GPU workers started between
  23:20 and 23:49 and passed their validation.
- `scan_L8192`: 31 of 88 runs finished (about 10 min each); expected end about 04:10, inside the
  6 h limit. `seeds_L16384`: 8 of 32 finished (37.5 min each); expected end about 04:50. No run
  absorbed so far.
- `lifeA`, `lifeB`, `lifeC`: the L = 512 runs are finished. Runs that decayed within 2e7 steps:
  26 of 64 at q = 0.04590, 4 of 64 at 0.04594, 1 of 64 at 0.04598. L = 448 is running; worst case
  about 6 h per job in total, inside the 12 h limit.

## Results: test 3 (lifetimes; jobs 23924054-56 completed 2026-11-21, 2 h 55 min to 4 h 52 min)

All 1536 outputs pass `../strengthen/validate_out.py`; no run was cut off. Lifetime = first
recorded time with the bond density below 0.14; runs still above it at 2e7 steps are censored;
tau = exposure / events. Commands:

    python3 life_reduce.py lifeA lifeB lifeC --json life_summary.json
    python3 life_fits.py lifeA lifeB lifeC --json life_fits.json

Mean lifetime tau in steps (runs that decayed, of 64, where not all did):

| L | q = 0.04590 | q = 0.04594 | q = 0.04598 |
|---|---|---|---|
| 64 | 1.95e4 | 2.05e4 | 1.97e4 |
| 128 | 1.49e5 | 1.41e5 | 2.05e5 |
| 192 | 4.55e5 | 7.43e5 | 8.36e5 |
| 256 | 1.46e6 | 2.85e6 | 4.41e6 (63) |
| 320 | 3.62e6 | 7.5e6 (59) | 2.19e7 (40) |
| 384 | 7.4e6 (61) | 1.85e7 (43) | 8.0e7 (14) |
| 448 | 1.77e7 (42) | 7.3e7 (15) | 4.2e8 (3) |
| 512 | 3.2e7 (30) | 2.0e8 (6) | 1.3e9 (1) |

Relative error 1 / sqrt(events): 12% with 64 events, 41% with 6.

What the runs show:

- The active phase sits on a plateau before it decays. Bond density at q = 0.04594: 0.2871(3),
  0.2864(2), 0.2864(2), 0.28657(9) at L = 320, 384, 448, 512 (0.303 at L = 64, 0.292 at 128).
- The decay is a rare event. Where all 64 runs decayed, the lifetimes are exponentially
  distributed: mean / median 1.38-1.42 at q = 0.04594 (exponential: 1.44), coefficient of variation
  0.88-1.04, Kolmogorov-Smirnov p = 0.04, 0.85, 0.85, 0.62 at L = 64 ... 256. The final descent
  (last record above 0.28 to the decay) takes about 0.4 L^2 steps at all three q (1.7e3 at L = 64,
  9.5e4 at L = 512), 1/2000 of the lifetime at L = 512 and q = 0.04594.
- Before the decay the density fluctuates widely (L = 384: 0.26-0.31 between samples of one run)
  and excursions below 0.25 that return are common; the time spent below 0.25 falls from 11% at
  L = 128 to 1.4% at L = 512 (q = 0.04594). A threshold of 0.20 therefore counts some returning
  excursions as decays; 0.07 and 0.14 agree within errors.

Fits (maximum likelihood with censoring; Poisson deviance / degrees of freedom), q = 0.04594:

| ln tau = | all 8 sizes | L >= 128 | L >= 192 |
|---|---|---|---|
| a + ln(L^2 ln L) (generalized voter point) | 552 / 7 | 372 / 6 | 216 / 5 |
| a + z ln L | 63 / 6, z = 4.00(7) | 16.5 / 5, z = 4.73(13) | 10.6 / 4, z = 5.11(20) |
| a + c L | 48 / 6 | 15.9 / 5 | 3.5 / 4, c = 0.0171(8) |
| a + ln(L^2 ln L) + c L | 5.4 / 6, c = 0.0098(4) | 4.1 / 5 | 3.5 / 4 |
| a + b ln L + c L | 4.5 / 5, b = 2.0(3), c = 0.011(2) | 4.0 / 4 | 3.0 / 3 |

- The law of a generalized-voter critical point, L^2 ln L, is excluded at all three q: the ratio
  tau / (L^2 ln L) grows by a factor 100 between L = 64 and 512 at q = 0.04594.
- A pure power law has no stable exponent (4.0, 4.7, 5.1 as small sizes are dropped; 4.5 to 6.7
  at q = 0.04598). A pure exponential holds only from L = 192 (L = 128 at q = 0.04598, c =
  0.0240(8)). A power-law prefactor of exponent about 2 times an exponential fits every size.
- With the prefactor L^2 ln L the exponential rate is c = 0.0064(3), 0.0098(4), 0.0136(5) per site
  at q = 0.04590, 0.04594, 0.04598. At L = 512 the lifetime changes by a factor 40 over 8e-5 in q.
- All 24 groups together: ln tau = a + b ln L + c L + d (q - 0.04594) L^2 fits with deviance
  14.5 / 20, b = 1.8(2), c = 0.012(1), d = 0.19(1) (free power of L in the last term: 1.7(2)).
- Results at the three thresholds: c of the last row of the table 0.011(2), 0.011(2), 0.009(1) for
  0.07, 0.14, 0.20.

What this does and does not settle:

- The front reversal q* = 0.04594 is not a generalized-voter critical point: there the active
  phase is a long-lived state with a size-independent density, left by a rare event, with a
  lifetime that carries an exponential factor in L.
- The lifetimes alone do not prove coexistence. Finite-size scaling at a generalized-voter point
  placed elsewhere, ln tau = ln(L^2 ln L) + g0 + g1 x + g2 x^2 with x = (q - qc) L^2 and qc free,
  gives deviance 37.6 / 20 for all sizes (p = 0.01), 21.8 / 17 for L >= 128 and 15.5 / 14 for
  L >= 192, with qc = 0.04585-0.04586 (0.045851 to 0.045857 over thresholds and size cuts). In
  that reading the three q of this test lie inside the active phase of a continuous transition
  8.5e-5 below the front reversal (4 times the error of q*) and 1.5e-4 above q_s.
- That reading is tested directly by test 1: the scan has four points at or below 0.04586
  (0.04580 ... 0.04586) on 8192^2 sites for 5e6 steps. A critical point at 0.04586 requires the
  density to decay there (as 1 / ln t at the point, faster below); coexistence at q* requires a
  plateau, or a plateau ended by growing absorbing droplets.
- Not done: lifetimes below 0.04590. With coexistence the lifetime at fixed q < q* must stop
  growing with L (nucleation); the fit above puts the turnover near L = 800 at q = 0.04590 and
  near L = 270 at 0.04582.

## Results: test 1 (scan at L = 8192; 88 of 88 runs complete 2026-11-21 04:05)

Bond density from the time series, mean of
8 runs, error of the mean in the last digits:

| q | 0.5-1e6 steps | 4-5e6 steps | |
|---|---|---|---|
| 0.04580 | 0.142 | 0.020 | decays, half-density at 7.6e5 steps |
| 0.04582 | 0.204 | 0.019 | decays, 1.08e6 |
| 0.04584 | 0.250 | 0.020 | decays, 1.73e6 |
| 0.04586 | 0.269 | 0.036 | decays, 3.0e6 (runs: 2.5-3.3e6) |
| 0.04588 | 0.28017(22) | 0.2657(45) | 3 of 8 runs lose 0.03-0.04, the others 0.004-0.013 |
| 0.04590 | 0.28305(10) | 0.28263(16) | change -4.2(1.8)e-4 |
| 0.04592 | 0.28501(5) | 0.28497(4) | stationary |
| 0.04594 | 0.28658(9) | 0.28663(6) | stationary |
| 0.04596 | 0.28800(6) | 0.28790(3) | stationary |
| 0.04598 | 0.28919(2) | 0.28923(2) | stationary |
| 0.04600 | 0.29028(2) | 0.29029(5) | stationary |

- For q >= 0.04592 the density is constant within 1e-4 over 5e6 steps on 8192^2 sites, on both
  sides of the front reversal 0.04594(2).
- The decay below is nucleation and growth of the absorbing phase, not a uniform loss of density.
  Final states (checkpoints at t = 5e6, `droplets.py`, maps in `droplets_scan.png`) at q = 0.04588:
  compact absorbed regions of both states inside an active phase whose bond density is unchanged
  (0.2775-0.2815 outside the droplets; plateau 0.2805). Run 5: one droplet of radius 1630 sites;
  run 6: three of radius 1240, 1040, 660; runs 7 and 8: none above 390; six of the eight runs
  hold a droplet of radius above 490. At q = 0.04590 (two runs looked at) the largest
  is 270, at 0.04592 180. At 0.04586 run 1 is 90% absorbed (two domains of opposite state).
- Growth speed: the density lost by run 5 at q = 0.04588 corresponds to one droplet whose radius
  grows from 550 (first seen at 2.0-2.5e6 steps) to 1580 at 4.2e-4 sites per step. The planar
  front velocity of the v2 series (-0.64(15)e-4 at 0.04593, +0.12(6)e-4 at 0.04594, L = 8192),
  extrapolated linearly, is 4.4e-4 at 0.04588.
- Shape of the decay for q <= 0.04586: rho = rho0 exp(-(t / t0)^n) with n = 1.96, 2.14, 2.33, 2.67
  at q = 0.04580 ... 0.04586 (n = 2: growth from droplets present early; n = 3: constant
  nucleation rate), and the half-density times of the 8 runs agree within 5-10%.
- Scale of the critical droplet: with the curvature coefficient D = 0.207 of
  `../v2/results/droplets/critical_radius.json` (measured for active disks above q*) and the
  extrapolated front velocity, D / |v| = 350, 470, 710, 1480 sites at q = 0.04586, 0.04588,
  0.04590, 0.04592. This was not measured here; it agrees with which droplets are seen growing.
  It also explains the lifetimes of test 3: lattices of L <= 512 cannot hold a critical droplet
  at 0.04590, so they leave the active phase through a fluctuation of the whole system, and the
  escape rate per site falls with L (1e-11 at L = 256, 1.2e-13 at L = 512, no droplet above 270 in
  3.4e14 site-steps at L = 8192).
- Consequence for the reading left open by test 3: a generalized-voter critical point at
  0.04585-0.04586 would require a uniform, critical decay there. What is seen at 0.04586-0.04588
  is two phases side by side with a sharp boundary and droplets growing at the front speed.

### Susceptibility and correlation length (structure factors; 2026-11-21)

`gpu/reduce.py` and `gpu/analyze_oz.py` are now adapted to these families (reference time 2e4
steps, `--to` for an early window, `--qc`, `--scan`). Commands:

    python3 gpu/reduce.py --fig fig_firstorder_reduce.png          # table gpu/summary.json
    python3 gpu/analyze_oz.py --from 1.5e6 --json oz_late.json --fig fig_firstorder_oz.png
    python3 gpu/analyze_oz.py --family scan_L8192 --from 1e5 --to 5e5 --json oz_early.json

Ornstein-Zernike fits of S(k) over the snapshots with t >= 1.5e6 (errors over runs):

| q | chi, L = 8192 | xi, L = 8192 | chi, L = 16384 | xi, L = 16384 | |
|---|---|---|---|---|---|
| 0.04600 | 898(7) | 41.4(4) | | | stationary |
| 0.04598 | 982(6) | 44.0(4) | | | stationary |
| 0.04596 | 1100(12) | 48.0(6) | 1100(3) | 47.6(2) | stationary |
| 0.04594 | 1240(5) | 51.5(2) | | | stationary |
| 0.04592 | 1520(39) | 60.6(2.2) | 1510(10) | 60.4(5) | stationary (halves of the window agree) |
| 0.04590 | 2080(80) | 81(4) | | | not stationary: xi 61(2) at 1e5-5e5 steps, 76 and 86 in the two halves of the late window |
| 0.04588 | - | - | | | droplets; before them (1e5-5e5 steps) chi = 2320(25), xi = 78.4(9) |

- At the reversal and 2e-5 below it, chi and xi are finite, stationary and the same at L = 8192
  and 16384 (L / xi = 135 to 320).
- They rise faster toward lower q than the Curie-Weiss law of the draft, 0.29 / (q - 0.04571)
  (1381, 1261, 1160, 1074, 1000 at 0.04592 ... 0.04600). 1/chi is a straight line over
  0.04594-0.04600 (chi2 1.2 for 2 degrees of freedom) with zero at 0.045787(4); with 0.04592 the
  line fails (chi2 37 / 3). A free exponent on the stationary points 0.04592-0.04600 (L pooled)
  gives chi ~ (q - q0)^-x with q0 = 0.045876 [0.045869, 0.045881], x = 0.50 [0.46, 0.55]
  (chi2 4.5 / 2), and xi ~ (q - q0)^-x with q0 = 0.045895 [0.045888, 0.045900], x = 0.25
  [0.22, 0.29] (chi2 8.2 / 2). Five points over a factor 1.7 in chi: the exponents are not
  established, but 1/2 and 1/4 are the mean-field values at a limit of metastability, not those
  of a generalized-voter point (1 and 1/2).
- Consequence for the draft (not edited): the extrapolated divergence depends on the range. From
  this scan it lies 0.13-0.33% below q* (0.04588-0.04579), not 0.5% (0.04571), and the free-exponent
  value 0.04588 is where droplets end the active phase within 5e6 steps. It stays below q* in
  every fit, but by 3 to 8 times the error of q* rather than 11.

## Results: test 2 (16 runs at L = 16384, q* -+ 2e-5; 32 of 32 complete 2026-11-21 05:07)

| q | density, 4-5e6 steps | drift for t >= 5e5, per 1e6 steps | alive |
|---|---|---|---|
| 0.04592 | 0.284924(21) | +0.06(1.08)e-5 (relative +0.02(0.38)e-4) | 16 of 16 |
| 0.04596 | 0.287978(21) | -0.43(0.50)e-5 (relative -0.15(0.17)e-4) | 16 of 16 |

Stationary on both sides of the reversal: at q* - 2e-5 the relative change of the density over
the 4.5e6 steps is below 3.4e-4 (two standard errors). chi and xi equal the L = 8192 values
(table above).

## Summary of tests 1-3 (2026-11-21)

1. On both sides of the front reversal 0.04594(2) the active phase is stationary on 8192^2 and
   16384^2 sites for 5e6 steps, with xi = 48-60 and no size dependence.
2. Below it the active phase ends by nucleation and growth of compact absorbing droplets inside
   an active phase of unchanged density (seen directly at 0.04588; droplet speed equal to the
   extrapolated planar front speed within 5%).
3. On lattices too small for a critical droplet (L <= 512 at q* -+ 4e-5) the active phase is left
   by a rare event with a lifetime that carries an exponential factor in L; the generalized-voter
   law is excluded.
4. Open: the extrapolated divergence of chi is closer to q* than the draft states (see above);
   lifetimes and droplet counts at q = 0.04588-0.04592 over longer times would give the
   nucleation rate against q* - q; the critical radius of absorbing holes at these q was not
   measured here (the draft has it farther from q*).

## Second series (2026-11-21, 14:17-19:07): seeded droplets (test 5) and quenches (test 4)

Time limit set by the user: five hours on the workstation and the cluster from 14:17; the
workstation free at the end.  Aim: show metastability directly.  If the transition is first order,
an absorbing droplet put into the stationary active phase below q* grows when it is larger than a
critical radius and heals when it is smaller, the critical radius grows as q approaches q*, and at
and above q* droplets of every size shrink.  At a continuous transition there is no such threshold.

### Setup

- Simulator: dnsim v1.5 (campaign/round2/dnsim.c, sha256 dd56be11...), CUDA backend of
  campaign/v2/hpc/gpu built on the workstation for the RTX 5070 (`local/build`, CUDA_ARCH=120);
  the CPU/GPU validation (validate.py) and `gpu/rulecheck.sh` passed; 3.0e11 site updates per
  second (H200 on the cluster: 5.7e11).  Nothing runs on the workstation CPU beyond the reductions.
- Initial states: the final checkpoints (t = 5e6) of the scan `scan_L8192` at q = 0.04590-0.04600,
  copied to `drop/ckpt/` (48 files, 385 MB).  `drop/carve.py` sets discs or bands of such a state to
  one absorbing state and writes it with time 0; every run has its own seed.
- `drop/run_drop.py TASKS.tsv --stop-at HH:MM`: workstation queue, one GPU run at a time; snapshots
  every 5e4 steps are reduced to block maps (`drop/blockmap.py`, unlike pairs and ones per block of
  16 x 16 sites, `drop/out/NAME.blk.npz`) and deleted.  Task lists from `drop/make_drop_tasks.py`:
  `tasks_drop.tsv` (first list: four droplets per lattice; stopped after its five runs at
  q = 0.04590, which showed that the critical radius is below the 710 sites predicted from
  campaign/v2 and that single droplets fluctuate strongly), `tasks_drop2.tsv` (flat bands, 3 x 3
  and 4 x 4 droplets per lattice, the remaining runs of the first list), `tasks_drop3.tsv`
  (active droplets above the reversal, repeats near the critical radii, second bands),
  `tasks_drop4.tsv` (two more lattices at q = 0.04592, radii 1200 and 1100, in the last minutes),
  `tasks_drop5.tsv` (active patches at the predicted critical radii for q = 0.04598 and 0.04600),
  `tasks_quench.tsv` (workstation quenches; not run, the cluster did them on 16384^2).
  The switch from the first to the second list stopped the whole chain by mistake; the GPU was
  idle from 14:52 to 14:56.
- Analysis, in `drop/`: `analyze_drop.py` (radius of each droplet from the missing bonds in a
  window that follows the droplet; flat-front speed from bands; active droplets from the bonds
  present), `fit_drop.py` (pooled growth law), `fig_fates.py`, `montage.py`, `patches.py`
  (absorbed patches of the stationary states), `analyze_quench.py` (absorbed fraction and droplet
  counts after a quench), `fit_rate.py` (nucleation rate against q* - q), `quench_oz.py`,
  `report.py` and `fill_prose.py` (tables and text of this section).  To repeat everything:

      cd drop
      python3 analyze_drop.py tasks_drop.tsv tasks_drop2.tsv tasks_drop3.tsv tasks_drop4.tsv tasks_drop5.tsv --json drop_summary.json
      python3 analyze_drop.py ../gpu2/tasks_dropbig.tsv --out ../gpu2/out --tmin 2e5 --json dropbig_summary.json
      python3 fit_drop.py drop_summary.json dropbig_summary.json --json fit_drop.json --fig fig_drop_law.png
      python3 fig_fates.py drop_summary.json dropbig_summary.json --fit fit_drop.json --png fig_drop_fates.png
      python3 analyze_quench.py ../gpu2/out/quench_*.blk.npz --rmin 200,300,500 --json quench_summary.json --fig fig_quench.png
      python3 fit_rate.py --json rate_fit.json
      python3 report.py --readme ../README.md && python3 fill_prose.py --readme ../README.md

- Cluster batch `gpu2/` (copy of the job set `gpu/` with initial states written inside the job by
  `prep_init.py` and the reduction `reduce_chain.py` = block maps of 32 x 32 sites, then
  `reduce_snap.py`); code in `/scratch/mo2273/dn_fo/gpu_code2`, outputs in
  `/scratch/mo2273/dn_fo/gpu2`; dry run of the whole flow on the workstation at L = 8192 passed.
  Families (16384^2 sites, initial states from the series `seeds_L16384`):
  `dropbig`  discs of radius 2000, 3000 (four per lattice), 4000, 5000 (two) at q = 0.04593, and
             3000 at q = 0.04594; 5e6 steps;
  `quench`   stationary states of q = 0.04596 run at q = 0.04582, 0.04584, 0.04585, 0.04586,
             0.04587, 0.04588, 0.04590 for 2.5e6 to 1e7 steps, two states each.

### Submission record

| Job | What | Limit | State |
|---|---|---|---|
| 23991780_[1-2] | `dropbig`, 5 runs | 2:30 h each | both started 14:28; family complete and reduced 16:28 |
| 23991782_[1-3] | `quench`, 14 runs | 4:30 h each | started 14:29, 14:29, 14:38; all 14 runs complete 18:07, last reduction 18:40; no job of this series is left in the queue |

Account `torch_pr_1342_courant`, partition `h200_courant`, one GPU each (at most 18.5 GPU hours).
No CPU job was submitted (the general account has the lowest fairshare, 0.23).

### Results (tables written by `drop/report.py`)

<!-- prose:begin -->
**Seeded droplets (test 5).** Discs of an absorbing state were cut into stationary states of the
active phase and the runs continued with new seeds; the radius of each droplet was followed for
0.6e6 to 5e6 steps (`analyze_drop.py`; tables below; figures `drop/fig_drop_fates.png`,
`drop/fig_drop_radius.png`, `drop/fig_drop_law.png`, pictures `drop/fig_montage_*.png`).

1. Below the reversal a droplet heals when it is small and grows when it is large.  Droplets that
   are larger at the end of the run than at the start, by seeded radius (most of the others have
   vanished, see the table):
   - q = 0.04588: 2 of 16 (radius 250), 10 of 16 (radius 350), 4 of 4 (radius 400), 4 of 4 (radius 600).
   - q = 0.04590: 0 of 16 (radius 250), 3 of 20 (radius 350), 11 of 16 (radius 450), 7 of 13 (radius 500), 12 of 13 (radius 700), 4 of 4 (radius 1000), 4 of 4 (radius 1400).
   - q = 0.04592: 0 of 16 (radius 350), 2 of 9 (radius 500), 5 of 13 (radius 700), 7 of 9 (radius 900), 4 of 8 (radius 1100), 5 of 8 (radius 1200), 3 of 4 (radius 1500).
   - q = 0.04593: 0 of 9 (radius 700), 1 of 4 (radius 1100), 1 of 4 (radius 1500), 2 of 4 (radius 2000), 4 of 4 (radius 3000), 2 of 2 (radius 4000), 2 of 2 (radius 5000).
2. The radius at which the fate changes grows towards the reversal: about 300 sites at
   q = 0.04588, about 450 at 0.04590 and about 2000 at 0.04593.  At q = 0.04592 the change is
   spread over 700 to 1500 sites and the counts scatter from lattice to lattice (list above): the
   first four droplets of radius 1200, all in one lattice, shrank (1 of 4 grew) where the law of
   point 5 predicts slow growth; a second lattice, run for that reason, gave 4 of 4.  At the
   critical radius of that law the droplets are marginal: the mean of (dA/dt) / 2 pi is -0.006(0.017)
   for the droplets seeded with radius 450 at q = 0.04590 and +0.019(0.024) for radius 900 at
   q = 0.04592, against -0.06 to -0.09 for the smallest and +0.2 to +0.3 for the largest droplets
   of the table.  Of the droplets of radius 700, 12 of 13 grow at q = 0.04590, 5 of 13 at
   q = 0.04592 and 0 of 9 at q = 0.04593.
3. At the reversal and above it no droplet grows, whatever its size: 0 of 41 at q = 0.04594 (radii 350 to 3000); 0 of 29 at q = 0.04596 (radii 350 to 1000); 0 of 4 at q = 0.04600 (radius 1000).
4. The droplets are not smooth discs.  They wander, change shape, merge with the small absorbed
   patches that the active phase forms by itself (radius up to 270 at q = 0.04590, 120 at
   q = 0.04594; `patches.py`), and their radius moves by tens of sites within 1e5 steps, so near
   the critical radius the fate of one droplet is a matter of chance.  The scatter of
   (dA/dt) / 2 pi among equivalent droplets is about 0.066 whatever the radius; statements about
   a radius therefore rest on counts and means, not on single droplets.
5. One law describes all of it.  With the front of a droplet of radius R advancing at
   a(q) - D / R and a(q) = s (q* - q), the mean rates of 259 droplets (radius 200 to 5000) and
   the speeds of 24 flat fronts are fitted by s = 7.42 (7.17 .. 7.71), q* = 0.045940 (0.045939 .. 0.045941), D = 0.132 (0.126 .. 0.139) (`fit_drop.py`).
   The flat-front speed of this fit agrees with the planar fronts of campaign/v2, which were
   measured in another way (strips from random initial states on 8192^2: slope 7.6, zero at
   0.045938).  The critical radius D / [s (q* - q)] is 298 sites at q = 0.04588, 449 at 0.04590,
   910 at 0.04592, 1865 at 0.04593 and diverges at q*.  The coefficient D is smaller than the
   0.207 that campaign/v2 found for active droplets far above the reversal (q >= 0.0468).
6. Mirror test above the reversal (active droplets in the absorbing phase): patches of the stationary active state were kept and the rest of the lattice set to an absorbing state.
   - q = 0.04600 (critical radius predicted 294): 1 of 16 grew and 15 died out (radius 200), 4 of 16 grew and 10 died out (radius 300), 8 of 9 grew and 0 died out (radius 450).
   - q = 0.04598 (critical radius predicted 439): 0 of 16 grew and 14 died out (radius 300), 8 of 16 grew and 3 died out (radius 450), 7 of 9 grew and 0 died out (radius 650).
   - q = 0.04596 (critical radius predicted 868): 2 of 9 grew and 3 died out (radius 500).

   These runs are not used in the fit.  The law of the absorbing droplets, with the sign of the front
   speed reversed, gives the critical radii quoted and the mean rates (dA/dt) / 2 pi without any further
   parameter; measured against predicted: -0.075(0.023) against -0.067 (q = 0.04596, mean radius 429); -0.087(0.016) against -0.055 (q = 0.04598, mean radius 255); -0.005(0.022) against +0.005 (q = 0.04598, mean radius 455); +0.061(0.027) against +0.069 (q = 0.04598, mean radius 670); -0.051(0.017) against -0.004 (q = 0.04600, mean radius 286); +0.101(0.026) against +0.114 (q = 0.04600, mean radius 549).
   Patches seeded at the predicted critical radius are marginal at q = 0.04598 (radius 450: 8 of 16 grew,
   rate -0.005(0.022) against +0.005) and mostly die at q = 0.04600 (radius 300: 4 of 16 grew, rate
   -0.051(0.017) against -0.004), so there the critical radius lies somewhat above the predicted 294.
   Above the reversal a small active patch dies although the flat front favours the active phase, as a
   small absorbing droplet heals below the reversal although the flat front favours the absorbing phase.

**Quenches (test 4).** Stationary states of q = 0.04596 on 16384^2 sites were run at lower q
(`analyze_quench.py`, `fit_rate.py`, figure `drop/fig_quench.png`).

1. For q <= 0.04588 the active phase ends by nucleation and growth.  Compact droplets of both
   absorbing states appear at random places and grow until they meet.  The bond density of the
   active phase outside the droplets stays at one value (0.2659 at q = 0.04582 to 0.2802 at
   0.04588) while the absorbed part of the lattice goes from 3% to 70%: two phases, each with its
   own density, side by side.  The Avrami exponent of the area in droplets is 2.3 to 3.0 (3 for
   a constant nucleation rate and a constant front speed in two dimensions; the curvature term
   slows small droplets).
2. The rate at which droplets of radius above 300 appear falls from 3.4e-13 per site and step at
   q = 0.04582 to 4.7e-15 at q = 0.04588, the two states of a q agreeing within their counting errors (table), and follows
   ln(rate) = c - B / (q* - q) with
   B = 4.83(0.22)e-4, chi^2 = 8.1 for 10 degrees of freedom (weights from the droplet counts; the same within errors for
   radius thresholds 200 and 500).  This is the classical form for two dimensions, where the cost
   of a critical droplet is proportional to its radius: ln(rate) = c - 0.027 R_c.
3. Extrapolated, the law gives 0.26 droplets in a run of 1e7 steps on 16384^2 sites at
   q = 0.04590 and 1e-06 at q = 0.04592.  The two runs at q = 0.04590 (1e7 steps each) are in line with that.  In the first the
   bond density is 0.28265 for 2e6 < t < 6e6 and 0.28262 after; the largest absorbed patch reached
   a radius of 480 sites at t = 6.6e6, just above the critical radius, and was gone by t = 8e6.
   In the second the density is 0.28270 and 0.28236, and a droplet that passed 450 sites at
   t = 9.0e6 has a radius of about 580 at the end of the run (620 at most): one droplet above the
   critical radius at the end of 5.4e15 site-steps, its further fate unknown.
   The susceptibility and the correlation length of that state are stationary while no large
   patch is present: chi = 2040, 2090, 1930 and xi = 78, 80, 73 sites in three windows of 2.5e6
   steps of the first run (3780 and 191 in the window that holds the patch of radius 480;
   `quench_oz.py`).  In the scan of test 1, which started from random states, xi at this q was
   still moving (61 to 86).

**What this adds.** Between about 0.04588 and the reversal the flat front moves in favour of the
absorbing phase, yet the homogeneous active phase stays (at q = 0.04590, in 5.4e15 site-steps,
one spontaneous patch passed the critical radius and healed and one droplet is above it at the
end), heals an absorbing droplet smaller than a critical radius and is consumed by a larger one.  That is metastability behind a nucleation barrier, measured from three sides that
agree: the fates of seeded droplets, the growth law with its diverging critical radius, and the
spontaneous nucleation rate with its exponential dependence on 1 / (q* - q).  A continuous
transition has no such threshold: above its critical point the active phase invades absorbing
regions of every size.  The reversal itself comes out of the pooled fit as q* = 0.045940, the same
point as the zero of the planar front speed.

**Limits.**
- The droplet counts are small (2 to 20 per point) and the intervals are from a bootstrap over the
  runs; droplets of one lattice share the background state.  The error of q* is statistical; it
  assumes a(q) linear in q and D independent of q over 0.04588-0.04596.
- Droplets in one lattice are 500 to 2700 sites apart at the start (6 to 30 correlation lengths)
  and closer once they have grown; at q = 0.04588 and 0.04593 the background state is a stationary
  state of the neighbouring q.
- The second fit (integrated law fitted to the final radii) gives D = 0.114 instead of 0.132; its
  bootstrap is unstable because fates near the critical radius are random.
- The rate law rests on 12 runs at six values of q (two states each), and the count of
  droplets depends on the block size (32) and on the radius threshold.
- For q <= 0.04588 the susceptibility of the metastable phase between the droplets was not
  measured: the structure factor of the whole lattice is dominated by the droplets as soon as
  they appear.
- Nothing here was done at other update probabilities r.

**Open after this series.**
- The flag of tests 1-3 stands: the extrapolated divergence of the susceptibility lies 0.13-0.33%
  below q*, not the 0.5% of the draft.  The quenches add that the active phase has no sharp end
  there: the metastable branch continues below 0.04588 with a density that falls smoothly
  (0.2802 at 0.04588 to 0.2659 at 0.04582) and a lifetime set by the nucleation rate.
- The draft was not edited.  What it could take from this series: the critical radius and its
  divergence at q* (figure `drop/fig_drop_fates.png`), the growth law with s, q*, D, and the
  nucleation-rate law, which resolve the regime its discussion lists as open.
- Not done: the same droplet test at r = 1/2 and r = 1/4 (where the separation shrinks), more
  droplets per point near the critical radii, and a local measurement of chi between droplets.

<!-- prose:end -->

<!-- tables:begin -->
Absorbing droplets in the stationary active phase. 'grew': larger at the end of the run than at
t = 1e5 (2e5 on the cluster); 'gone': radius below 100 sites before the end; rates are means over the
droplets with their standard errors, A = pi R^2.

| q | seeded radius | droplets | grew | gone | mean radius, start -> end | (dA/dt) / 2 pi | steps | lattice |
|---|---|---|---|---|---|---|---|---|
| 0.04588 | 250 | 16 | 2 | 14 | 187 -> 87 | -0.041(0.021) | 8.0e+05 | workstation, 8192^2 |
| 0.04588 | 350 | 16 | 10 | 2 | 319 -> 352 | +0.032(0.021) | 8.0e+05 | workstation, 8192^2 |
| 0.04588 | 400 | 4 | 4 | 0 | 393 -> 523 | +0.077(0.041) | 8.0e+05 | workstation, 8192^2 |
| 0.04588 | 600 | 4 | 4 | 0 | 582 -> 874 | +0.298(0.046) | 8.0e+05 | workstation, 8192^2 |
| 0.04590 | 250 | 16 | 0 | 15 | 222 -> 49 | -0.060(0.012) | 1.5e+06 | workstation, 8192^2 |
| 0.04590 | 350 | 20 | 3 | 17 | 346 -> 110 | -0.043(0.021) | 1.5e+06 | workstation, 8192^2 |
| 0.04590 | 450 | 16 | 11 | 5 | 445 -> 433 | -0.006(0.017) | 2.0e+06 | workstation, 8192^2 |
| 0.04590 | 500 | 13 | 7 | 1 | 499 -> 514 | +0.025(0.025) | 1.5e+06 | workstation, 8192^2 |
| 0.04590 | 700 | 13 | 12 | 0 | 698 -> 881 | +0.106(0.017) | 1.5e+06 | workstation, 8192^2 |
| 0.04590 | 1000 | 4 | 4 | 0 | 997 -> 1246 | +0.201(0.045) | 1.5e+06 | workstation, 8192^2 |
| 0.04590 | 1400 | 4 | 4 | 0 | 1390 -> 1619 | +0.241(0.039) | 1.5e+06 | workstation, 8192^2 |
| 0.04592 | 350 | 16 | 0 | 16 | 311 -> 68 | -0.089(0.017) | 1.5e+06 | workstation, 8192^2 |
| 0.04592 | 500 | 9 | 2 | 5 | 465 -> 209 | -0.072(0.021) | 1.5e+06 | workstation, 8192^2 |
| 0.04592 | 700 | 13 | 5 | 1 | 685 -> 599 | -0.021(0.016) | 2.0e+06 | workstation, 8192^2 |
| 0.04592 | 900 | 9 | 7 | 0 | 879 -> 916 | +0.019(0.024) | 2.0e+06 | workstation, 8192^2 |
| 0.04592 | 1100 | 8 | 4 | 0 | 1097 -> 1091 | -0.006(0.039) | 2.0e+06 | workstation, 8192^2 |
| 0.04592 | 1200 | 8 | 5 | 0 | 1186 -> 1182 | -0.002(0.034) | 2.0e+06 | workstation, 8192^2 |
| 0.04592 | 1500 | 4 | 3 | 0 | 1493 -> 1570 | +0.059(0.030) | 2.0e+06 | workstation, 8192^2 |
| 0.04593 | 700 | 9 | 0 | 4 | 687 -> 255 | -0.114(0.023) | 2.0e+06 | workstation, 8192^2 |
| 0.04593 | 1100 | 4 | 1 | 0 | 1063 -> 967 | -0.040(0.037) | 2.0e+06 | workstation, 8192^2 |
| 0.04593 | 1500 | 4 | 1 | 0 | 1483 -> 1400 | -0.043(0.051) | 2.0e+06 | workstation, 8192^2 |
| 0.04593 | 2000 | 4 | 2 | 0 | 1997 -> 1986 | +0.007(0.026) | 5.0e+06 | cluster, 16384^2 |
| 0.04593 | 3000 | 4 | 4 | 0 | 2995 -> 3113 | +0.071(0.039) | 5.0e+06 | cluster, 16384^2 |
| 0.04593 | 4000 | 2 | 2 | 0 | 3997 -> 4173 | +0.136(0.057) | 5.0e+06 | cluster, 16384^2 |
| 0.04593 | 5000 | 2 | 2 | 0 | 4993 -> 5140 | +0.097(0.025) | 5.0e+06 | cluster, 16384^2 |
| 0.04594 | 350 | 16 | 0 | 16 | 294 -> 45 | -0.125(0.015) | 1.0e+06 | workstation, 8192^2 |
| 0.04594 | 500 | 9 | 0 | 7 | 466 -> 112 | -0.115(0.018) | 1.5e+06 | workstation, 8192^2 |
| 0.04594 | 700 | 4 | 0 | 3 | 676 -> 134 | -0.211(0.029) | 1.5e+06 | workstation, 8192^2 |
| 0.04594 | 1000 | 4 | 0 | 0 | 986 -> 727 | -0.154(0.027) | 1.5e+06 | workstation, 8192^2 |
| 0.04594 | 1400 | 4 | 0 | 0 | 1390 -> 1292 | -0.075(0.010) | 1.5e+06 | workstation, 8192^2 |
| 0.04594 | 3000 | 4 | 0 | 0 | 2972 -> 2762 | -0.105(0.022) | 5.0e+06 | cluster, 16384^2 |
| 0.04596 | 350 | 16 | 0 | 15 | 285 -> 36 | -0.147(0.019) | 6.0e+05 | workstation, 8192^2 |
| 0.04596 | 500 | 9 | 0 | 9 | 459 -> 33 | -0.210(0.023) | 1.0e+06 | workstation, 8192^2 |
| 0.04596 | 1000 | 4 | 0 | 0 | 954 -> 618 | -0.274(0.040) | 1.0e+06 | workstation, 8192^2 |
| 0.04600 | 1000 | 4 | 0 | 0 | 943 -> 684 | -0.447(0.059) | 6.0e+05 | workstation, 8192^2 |

Flat fronts (bands of width 2000 of state 0 and of state 1 in one lattice, two fronts each):
speed of the absorbing phase, mean over the bands, in 1e-4 sites per step.

| q | bands | front speed (1e-4) |
|---|---|---|
| 0.04588 | 2 | +4.97(0.23) |
| 0.04590 | 4 | +2.86(0.21) |
| 0.04592 | 4 | +1.52(0.25) |
| 0.04593 | 2 | +1.39(0.07) |
| 0.04594 | 4 | +0.15(0.28) |
| 0.04596 | 4 | -1.49(0.01) |
| 0.04598 | 2 | -2.64(0.33) |
| 0.04600 | 2 | -4.47(0.30) |

Pooled fit of (dA/dt) / 2 pi = s (q* - q) R - D to 259 droplets and of the speed s (q* - q) to 24 bands:
s = 7.42 (7.17 .. 7.71), q* = 0.045940 (0.045939 .. 0.045941), D = 0.132 (0.126 .. 0.139); intervals: 68% of a bootstrap over the runs.
Fit of the integrated law to the final radii of all 296 droplets seeded above 200 sites: s = 7.23, q* = 0.045938, D = 0.114; it gives survival or disappearance correctly for 261 of 296.

| q | flat-front speed s (q* - q) (1e-4) | critical radius D / [s (q* - q)] | 68% interval |
|---|---|---|---|
| 0.04588 | +4.42 | 298 | 286 .. 311 |
| 0.04590 | +2.93 | 449 | 432 .. 467 |
| 0.04592 | +1.45 | 910 | 873 .. 949 |
| 0.04593 | +0.71 | 1865 | 1724 .. 2017 |
| 0.04594 | -0.04 | none: every droplet shrinks | |
| 0.04596 | -1.52 | none: every droplet shrinks | |
| 0.04598 | -3.00 | none: every droplet shrinks | |
| 0.04600 | -4.49 | none: every droplet shrinks | |

Active droplets in the absorbing phase (not used in the fit), against the same law with the sign of the
front speed reversed, (dA/dt) / 2 pi = -s (q* - q) R - D:

| q | mean radius | droplets | (dA/dt) / 2 pi measured | predicted | critical radius predicted |
|---|---|---|---|---|---|
| 0.04596 | 429 | 9 | -0.075(0.023) | -0.067 | 868 |
| 0.04598 | 255 | 13 | -0.087(0.016) | -0.055 | 439 |
| 0.04598 | 455 | 16 | -0.005(0.022) | +0.005 | 439 |
| 0.04598 | 670 | 9 | +0.061(0.027) | +0.069 | 439 |
| 0.04600 | 286 | 15 | -0.051(0.017) | -0.004 | 294 |
| 0.04600 | 282 | 2 | +0.042(0.066) | -0.005 | 294 |
| 0.04600 | 549 | 9 | +0.101(0.026) | +0.114 | 294 |

Active droplets in the absorbing phase, fates:

| q | seeded radius | droplets | grew | gone | mean radius, start -> end | steps |
|---|---|---|---|---|---|---|
| 0.04596 | 500 | 9 | 2 | 3 | 498 -> 283 | 1.0e+06 |
| 0.04598 | 300 | 16 | 0 | 14 | 291 -> 38 | 8.0e+05 |
| 0.04598 | 450 | 16 | 8 | 3 | 461 -> 399 | 1.0e+06 |
| 0.04598 | 650 | 9 | 7 | 0 | 658 -> 715 | 1.0e+06 |
| 0.04600 | 200 | 16 | 1 | 15 | 118 -> 24 | 6.0e+05 |
| 0.04600 | 300 | 16 | 4 | 10 | 305 -> 128 | 8.0e+05 |
| 0.04600 | 450 | 9 | 8 | 0 | 477 -> 627 | 1.0e+06 |

Quenches from the stationary state of q = 0.04596 (16384^2 sites unless noted): time at which the bond density
has fallen to half, largest number of droplets of radius above 300 at one time, rate at which such
droplets appear (per site and step, until 30% of the lattice is absorbed), bond density of the active
phase outside the droplets while 3% to 70% of the lattice is absorbed (mean and scatter over the snapshots),
and the Avrami exponent of the droplet area fraction.

| q | state | steps | half time | droplets R > 300 | rate R > 300 | active density during the decay | Avrami n | absorbed at the end |
|---|---|---|---|---|---|---|---|---|
| 0.04582 | s1 | 2.5e+06 | 1.10e+06 | 59 | 3.4e-13 | 0.2659(0.0026) | 2.41 | 0.884 |
| 0.04582 | s2 | 2.5e+06 | 1.20e+06 | 57 | 2.9e-13 | 0.2665(0.0031) | 2.60 | 0.879 |
| 0.04584 | s1 | 3.5e+06 | 1.70e+06 | 42 | 1.7e-13 | 0.2707(0.0013) | 2.58 | 0.892 |
| 0.04584 | s2 | 3.5e+06 | 1.70e+06 | 45 | 1.7e-13 | 0.2717(0.0018) | 2.71 | 0.888 |
| 0.04585 | s1 | 4.5e+06 | 2.30e+06 | 33 | 8.2e-14 | 0.2740(0.0011) | 2.54 | 0.901 |
| 0.04585 | s2 | 4.5e+06 | 2.30e+06 | 41 | 1.1e-13 | 0.2742(0.0020) | 2.44 | 0.886 |
| 0.04586 | s1 | 6.0e+06 | 3.20e+06 | 27 | 4.2e-14 | 0.2763(0.0011) | 2.52 | 0.910 |
| 0.04586 | s2 | 6.0e+06 | 3.10e+06 | 29 | 4.9e-14 | 0.2764(0.0013) | 2.58 | 0.898 |
| 0.04587 | s1 | 8.0e+06 | 5.20e+06 | 20 | 1.5e-14 | 0.2786(0.0009) | 2.95 | 0.945 |
| 0.04587 | s2 | 8.0e+06 | 4.40e+06 | 22 | 2.5e-14 | 0.2786(0.0010) | 2.34 | 0.915 |
| 0.04588 | s1 | 1.0e+07 | 8.40e+06 | 10 | 4.8e-15 | 0.2802(0.0007) | 2.90 | 0.728 |
| 0.04588 | s2 | 1.0e+07 | 8.50e+06 | 12 | 4.7e-15 | 0.2803(0.0009) | 2.95 | 0.694 |
| 0.04590 | s1 | 1.0e+07 | not reached | 2 | - | - | - | 0.010 |
| 0.04590 | s2 | 1.0e+07 | not reached | 2 | - | - | - | 0.015 |

<!-- tables:end -->

## Summary after the second series (2026-11-21)

1. Metastability is shown directly.  Below the front reversal an absorbing droplet in the
   stationary active phase heals when it is smaller than a critical radius and grows when it is
   larger; the critical radius grows from about 300 sites at q = 0.04588 to about 2000 at
   q = 0.04593 and no droplet of any size grows at q = 0.04594 or above.
2. One law, front speed = s (q* - q) - D / R, describes the droplets and the flat fronts, with
   the reversal q* of the fit equal to the zero of the planar front speed (0.04594).
3. Above the reversal the same law, without a new parameter, gives the radius below which a
   patch of active phase inside the absorbing phase dies (mirror test).
4. After a quench the active phase ends by nucleation and growth of droplets in an active phase
   of unchanged density; the nucleation rate follows ln(rate) = c - B / (q* - q), which makes
   the metastable phase last longer than any run for q within about 3e-5 of q*.
5. Unchanged from tests 1-3: xi stays finite (about 51 sites) at q*; the extrapolated divergence
   of chi lies 0.13-0.33% below q*, not the 0.5% of the draft.  The draft was not edited.

## Storage

Cluster: `/scratch/mo2273/dn_fo` holds 3.3 GB: the first series (2.1 GB) and `gpu2/` (time series, block maps, reduced correlations and final checkpoints of the 19 runs of the second series; snapshots and initial states were deleted after reduction).  Workstation: `gpu/out` 175 MB, `lifeA`-`lifeC` 142 MB, `drop/out` 1.1 GB (55 runs: time series, block maps, final checkpoints), `drop/ckpt` 385 MB (the 48 stationary states used as initial states; copies of cluster files), `gpu2/out` 0.6 GB, `local/build` 7 MB.  Nothing is committed to git.
