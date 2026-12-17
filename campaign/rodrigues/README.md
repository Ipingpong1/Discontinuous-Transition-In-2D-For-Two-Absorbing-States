# Pilot: the model of Rodrigues et al. (2015) on the triangular lattice

Started 2026-11-20. Question: is the paramagnetic-absorbing line that Rodrigues, Chatelain, Tome
and de Oliveira [J. Stat. Mech. P01035 (2015)] draw as discontinuous on the triangular lattice
discontinuous by the criteria used for the Day & Night rule (front reversal at a finite, stationary
density; divergence of the susceptibility extrapolated from the active phase lying beyond the
reversal), or continuous?

## Model

Triangular lattice (six neighbours). A site with j disagreeing neighbours flips at rate

    w(j) = 0, 1 - p1, 1 - p2, 1/2, p2, p1, 1      for j = 0 ... 6

(their table 1 with p0 = 1). Voter model: (p1, p2) = (5/6, 2/3). Their dynamics is random
sequential. Mean field puts the paramagnetic-absorbing line at 8 p1 + 5 p2 = 10 for p2 < 2/3, with
the active (paramagnetic) phase at smaller p1.

Here each site flips with probability r w(j) per parallel step (`--ftab`, as in the
update-probability series of `../strengthen`), so their model is the limit r -> 0 at fixed physical
time r t. The pilot uses r = 1/8 and p2 = 1/2 (where w(2) = w(3) = w(4) = 1/2).

## Simulator

`dnsim.c` is `../round2/dnsim.c` (v1.5) plus `--nbhd tri` (v1.6): the triangular lattice as the
square lattice with neighbours N, S, W, E, NW, SE. Build: `gcc -O3 -march=native -fopenmp -Wall
-Wextra -std=c11 -o dnsim dnsim.c -lm`.

- `./dnsim --selftest` passes, with two new tests: the bit-sliced six-neighbour count against a
  naive count for six deterministic rules on four lattice shapes (2.15e6 cells, no mismatch), and
  the flip frequencies of a table of this model per class (max |z| = 1.1).
- The Moore path is unchanged: a D&N run gives the same time series as the v1.5 binary.
- Measured quantities are unchanged: `rho_bond` counts the W and N bonds (two of the three
  equivalent directions), `iface_frac` and the profiles use the Moore neighbourhood.
- Not done: the CUDA backend (`../v2/hpc/gpu/generate.py` would need `count_eq_tri` in its list of
  extracted functions, and the CPU/GPU validation rerun on the cluster).

Voter point (`checks/`, L = 1024, physical time 2e4): the slope of 1/rho against ln(r t) is 0.510
at r = 1/8 (16 runs) and 0.535 at r = 1/32 (8 runs); the continuous-time value for the triangular
lattice is sqrt(3)/pi = 0.551. The decrease with r is the size expected for simultaneous moves of
the two dual walkers (about 6% at r = 1/8), so amplitudes at r = 1/8 differ from continuous time
by several percent.

## Files

| File | Purpose |
| --- | --- |
| `make_tasks.py <campaign>` | writes `<campaign>/manifest.tsv` |
| `run_pool.py <campaigns> --jobs 16 [--resume]` | `../strengthen/pool.py` with this directory and this binary |
| `reduce.py bulk\|front <campaign> <prefix> x ...` | the reductions of `../strengthen/analyze.py`; x is p1; times are in steps |
| `pilot_fit.py <bulk table> [--xmax 0.920]` | extrapolations of 1/chi and fits of the stationary density |

The cautions of `../strengthen/README.md` apply (one runner at a time; `OMP_NUM_THREADS=1` for
manual runs; front zeros from short windows are biased).

## Campaigns (p2 = 1/2, r = 1/8)

| Directory | Content |
| --- | --- |
| `scan0` | bulk L = 512, physical time 2.5e4, p1 = 0.84 ... 0.99 in steps of 0.01, 2 runs |
| `scan1` | bulk L = 512 (physical time 5e4) and strip fronts 1024 x 2048 (2e4), p1 = 0.910 ... 0.930 in steps of 0.002, 2 runs |
| `pilotA` | bulk L = 1024, physical time 2e5, 18 values of p1 from 0.900 to 0.923, 8 runs |
| `pilotB` | strip fronts 2048 x 4096, physical time 1e5, p1 = 0.9200 ... 0.9230 in steps of 0.0005, 4 runs |
| `pilotC` | bulk L = 2048, physical time 2e5, p1 = 0.920, 0.9205, 0.921, 0.9215, 4 runs (grid moved onto the transition after `pilotA`) |

## Results so far

`scan0`, `scan1` (short runs, two per point; orientation only):

- The active phase is stationary for p1 <= 0.920 and decays for p1 >= 0.922 (half-density at
  physical time 2-3.5e4 at 0.922, about 5e3 from 0.924 on). Mean field: 0.9375.
- Strip fronts advance at p1 = 0.920 (+1.5e-3 sites per step) and are stationary or retreat slowly
  at 0.922; the zero is near 0.9217 for band edges at 0.3 and 0.5 of the interior density. For
  p1 >= 0.924 the interior of the band decays within the window.
- Density of the active phase: 0.246, 0.237, 0.227, 0.216, 0.201, 0.174 at p1 = 0.910 ... 0.920;
  chi = 86, 119, 176, 230, 460 at 0.910 ... 0.918 and of order 4e3 at 0.920 (L = 512). A straight
  line through 1/chi at 0.910-0.918 reaches zero near 0.9195, on the active side of the front zero:
  the opposite ordering from the D&N rule. Two short runs per point do not establish this.

`pilotA` (bulk, L = 1024, physical time 2e5, 8 runs per point; all 144 outputs pass
`../strengthen/validate_out.py`; table `pilotA/bulk_rod_r0.125_y0.5_bulk.csv`, averages over the
second half of the run):

| p1 | rho | chi | state |
| --- | --- | --- | --- |
| 0.900 | 0.27640(2) | 41.6(1.0) | stationary |
| 0.910 | 0.24548(4) | 94.6(2.3) | stationary |
| 0.916 | 0.21600(5) | 245(10) | stationary |
| 0.918 | 0.20068(7) | 451(20) | stationary |
| 0.919 | 0.19036(9) | 730(32) | stationary |
| 0.9195 | 0.1838(2) | 1240(150) | stationary |
| 0.920 | 0.1755(4) | 1780(300) | stationary |
| 0.9205 | 0.1642(5) | 5200(800) | stationary from physical time 2e4 |
| 0.921 | 0.138(1) | 1.8(6)e4 | 0.140 between 6e4 and 1.6e5, then 0.135; \|m\| of single runs rises to 0.4 and returns |
| 0.9215 | - | - | decays from the start in all 8 runs, half-density at physical time 2.7e4-7.7e4 |
| 0.922 | - | - | decays, 1.6e4-3.8e4 |
| 0.923 | - | - | decays, 0.9e4-1.9e4 |

- No plateau at 0.9215: the density falls from the first few 1e3 of physical time while \|m\|
  grows steadily. The active phase is therefore not metastable at 0.9215, which is on the active
  side of the front zero of `scan1` (0.9217, short windows).
- 1/chi is convex in p1. Straight lines through successive ranges cross zero at 0.9186
  (0.900-0.912), 0.9196, 0.9202, 0.9206 (0.916-0.920), all inside the range where the active phase
  is stationary with finite chi. A power law 1/chi = A (xc - p1)^gamma fits (chi2 7.6 for 7 degrees
  of freedom, p1 >= 0.908) with xc = 0.9210(2), gamma = 1.22(5).
- Density for p1 <= 0.920: 1/rho = a + b ln[1/(xc - p1)] fits best (rms residual 0.4e-4 for
  p1 >= 0.910; xc = 0.9212, b = 0.72); a constant plus a power law with xc fixed at 0.9212 gives
  rho_c = 0.10 and exponent 0.30 (rms 0.9e-4); a pure power law gives beta = 0.18, xc = 0.9218
  (rms 2.2e-4). The pilot does not separate a jump of 0.10 from a logarithm.
- The density at the transition is not a discriminator at these times: the voter model on the same
  lattice at r = 1/8 has rho = 0.138 at physical time 2e4 and 0.119 extrapolated to 2e5.
- The Binder cumulant of the magnetization is zero within errors (0.1-0.2) up to 0.921: no ordered
  active phase before the decay.
- Runs stop at rho < 0.05, so the late approach to the absorbing state is not recorded.

So at L = 1024 the decay of the bulk, the divergence of chi and the vanishing of the fitted
logarithm all fall between 0.9210 and 0.9215, and no window with a stationary active phase past the
extrapolated divergence is seen. `pilotB` (fronts) and `pilotC` (L = 2048) test the front zero and
the size dependence.

`pilotB` (strip fronts 2048 x 4096, physical time 1e5, 4 runs per point; 28 outputs valid).
Front velocity in sites per step, band edge at 0.3 of the interior density, window 1.6e5-4e5 steps:

| p1 | v | interior density / value at physical time 1e3 |
| --- | --- | --- |
| 0.9200 | +1.44(10)e-3 | 0.93 |
| 0.9205 | +0.93(13)e-3 | 0.89 |
| 0.9210 | +0.19(8)e-3 | 0.77 |
| 0.9215 | -0.42(10)e-3 | 0.62 |
| 0.9220 | -0.31(20)e-3 | 0.41 |

- Zero of the velocity: 0.92141, 0.92136, 0.92124 for the windows 0.8-2.4e5, 1.6-4e5, 4-8e5 steps
  (edge at 0.3), and 0.92111, 0.92117, 0.92123 (edge at 0.5); bootstrap errors 0.5-1.2e-4. The
  zero moves down with later windows for the lower edge, as in the D&N series. Estimate
  0.9212(2); the 0.9217 of `scan1` was a short-window value.
- For p1 >= 0.9215 the interior of the band decays during the window (interior ratio falling to
  0.2-0.5), so those velocities are not fronts of a stationary phase.

The front zero, 0.9212(2), coincides with the divergence of chi from the power-law fit,
0.9210(2), and with the point where the fitted logarithm of the density vanishes, 0.9212. The
ordering that defines the D&N result (reversal first, at a stationary density with finite chi, and
the extrapolated divergence beyond it) is not seen: any separation is below about 3e-4 in p1.

`pilotC` (bulk, L = 2048, physical time 2e5, 4 runs per point; 16 outputs valid), against `pilotA`:

| p1 | rho, L = 1024 | rho, L = 2048 | chi, L = 1024 | chi, L = 2048 | |
| --- | --- | --- | --- | --- | --- |
| 0.9200 | 0.1755(4) | 0.1757(1) | 1780(300) | 1200(100) | stationary, no growth of chi with L |
| 0.9205 | 0.1642(5) | 0.1642(5) | 5200(800) | 5000(1500) | stationary, no growth of chi with L |
| 0.9210 | 0.138(1), drifting | 0.131(2), drifting | 1.8(6)e4 | 3.9(2.8)e4, 6e4 in the last fifth | chi grows with L and with time |
| 0.9215 | decays | decays | - | - | half-density at 2.7-7.7e4 (L = 1024), 5.4-5.9e4 (L = 2048) |

- The decay at 0.9215 is not a finite-size effect: the mean density follows the same curve at both
  sizes (0.141, 0.110, 0.082, 0.063 against 0.143, 0.112, 0.079, 0.064 at physical times 0.75, 3,
  7 and 11 x 1e4) and the spread of half-density times narrows from a factor 3 to 8%.
- At 0.9205 the active phase is stationary with a size-independent chi of about 5e3; at 0.9210 chi
  is not converged at L = 2048 and the density is still falling (0.155 to 0.131).

## Summary of the pilot (p2 = 1/2, r = 1/8)

The active phase is stationary with finite chi up to p1 = 0.9205 and decays, independently of the
size, at 0.9215. The front zero 0.9212(2), the power-law divergence of chi 0.9210(2) and the zero
of the logarithmic fit of the density 0.9212 all lie in between and agree within errors. There is
no interval in which fronts have reversed while a stationary active phase with finite chi persists:
the D&N signature is absent to within about 3e-4 in p1 (0.03% of p1, 0.3% of the distance to the
voter point). The data are those expected of a continuous transition with a logarithmically
vanishing density; a discontinuous transition with a window narrower than this, and a density jump
of 0.10-0.13, is not excluded.

Not covered: other points of the line (only p2 = 1/2 was run; smaller p2 is farther from the voter
point), the limit r -> 0 of their sequential dynamics, and the decay law at the
transition (runs stop at rho < 0.05).

## Cluster series (Torch, CPU), started 2026-11-20

Job files in `hpc/` (settings in `hpc/config.sh`: account `torch_pr_1342_general`, partition `cs`,
everything under `/scratch/mo2273/dn_rod`; nothing is written to /home there, which is at its
file-count quota).

    hpc/push.sh CAMPAIGN...                       # workstation: source, runner, job files, manifests
    ssh torch /scratch/mo2273/dn_rod/rodrigues/hpc/submit.sh CPUS TIME CAMPAIGN...
    hpc/sync.sh CAMPAIGN...                       # workstation: out/, status.tsv, logs -> here

A job builds `dnsim.c` on its node inside the apptainer image, runs `--selftest` (the job stops if
it fails), then runs the campaigns with `run_pool.py --resume`, CPUS single-threaded simulators at
a time. Resubmitting after a time limit continues a campaign; a task that was cut off restarts
from its beginning with the same seed. Checked on the workstation with `maptest` (8 tiny runs;
peak memory 105 MB); the same runs in job 23909220 give identical densities.

Throughput in job 23909220 (Xeon Platinum 8592+, 48 simulators on one node): 7.8e8 site updates
per second per simulator at L = 512, about half of a workstation thread running alone.

### `map0`: where the line ends (job 23909220, 262 runs, 12 minutes; all outputs valid)

Bulk L = 512, physical time 5e4, two runs per point, r = 1/8.

- p2 = 0, 0.1, 0.2, 0.3: active and far from any transition for all p1 up to 1 (density at
  p1 = 1: 0.496, 0.459, 0.408, 0.326; chi <= 15). The line does not reach these p2.
- p2 = 0.4: stationary up to p1 = 0.975 (rho 0.214, chi about 300), slowly decaying at 0.980
  (rho 0.115 with chi of order 4e4), decayed or decaying from 0.985.
- p1 = 1: stationary up to p2 = 0.36 (rho 0.213, chi about 200), decays from p2 = 0.38.

So the line runs from the voter point (5/6, 2/3) through (0.9212, 0.5) and (about 0.979, 0.4) to
the edge of the square at (1, about 0.37). Mean field, 8 p1 + 5 p2 = 10, ends at (1, 0.4).

### Far-end pilot (submitted 2026-11-20 about 22:10 local; all three jobs COMPLETED)

| Job | Campaign | Content | Allocation |
| --- | --- | --- | --- |
| 23910559 | `farB` | p2 = 0.4, strip fronts 2048 x 4096, physical time 1e5, p1 = 0.9775 ... 0.9815 in steps of 5e-4, 4 runs | 36 CPUs, 8 h limit |
| 23910560 | `farC` | p2 = 0.4, bulk L = 2048, physical time 2e5, p1 = 0.9780 ... 0.9805, 4 runs | 24 CPUs, 8 h limit |
| 23910561 | `farA`, then `edgeA` | p2 = 0.4, bulk L = 1024, physical time 2e5, 19 p1 from 0.955 to 0.9815, 8 runs; then p1 = 1, same protocol, 20 p2 from 0.30 to 0.376, 8 runs | 64 CPUs, 8 h limit |

Bulk runs of these series stop at rho < 0.02 (0.05 in `pilotA`, `pilotC`).

All 372 outputs pass `validate_out.py`. Wall times: `farB` 1 h 59 min, `farC` 2 h 00 min, `farA` +
`edgeA` 2 h 54 min. Reductions as for the p2 = 1/2 pilot (`reduce.py`, `pilot_fit.py --xc ... --lo
... --lines ...`).

#### p2 = 0.4 (`farA`, `farC`, `farB`)

| p1 | rho, L = 1024 | rho, L = 2048 | chi, L = 1024 | chi, L = 2048 | |
| --- | --- | --- | --- | --- | --- |
| 0.970 | 0.24043(2) | | 108(5) | | stationary |
| 0.977 | 0.19800(8) | | 465(17) | | stationary |
| 0.9780 | 0.1870(2) | 0.1870(1) | 725(36) | 890(150) | stationary |
| 0.9785 | 0.1802(1) | 0.1802(1) | 1380(190) | 1160(80) | stationary |
| 0.9790 | 0.1713(2) | 0.1713(2) | 1750(180) | 2500(600) | stationary |
| 0.9795 | 0.1573(7) | 0.1579(6) | 5900(1200) | 7800(1900) | stationary |
| 0.9800 | 0.121(3), drifting | 0.116(2), drifting | 3.9(1.2)e4 | 9.3(4.6)e4 | chi grows with L |
| 0.9805 | decays | decays | - | - | half-density at 2.4-3.7e5 steps (L = 1024), 3.0-4.8e5 (L = 2048) |

- 1/chi is convex: straight lines cross zero at 0.9753 (0.955-0.968), 0.9778, 0.9792, 0.9798
  (0.975-0.979), all inside the stationary range. Power law: xc = 0.9804(2), gamma = 1.35(6) for
  p1 <= 0.979, and xc = 0.9800(1), gamma = 1.26(3) including 0.9795 (chi2 27 to 36 for 9 to 12
  degrees of freedom: the points scatter more than their errors).
- Density for p1 <= 0.979: the logarithm fits best (rms 0.8e-4 for p1 >= 0.970) and vanishes at
  0.9801; a constant plus a power law with xc = 0.9802 gives rho_c = 0.09-0.10 (rms 1.6e-4).
- Fronts (`farB`): velocity +0.61(11)e-3, +0.13(6)e-3, -0.35(15)e-3 sites per step at
  p1 = 0.9795, 0.9800, 0.9805 (edge at 0.3, window 1.6-4e5 steps). Zero: 0.98043, 0.98056, 0.98006
  for the windows 0.8-2.4e5, 1.6-4e5, 4-8e5 steps (edge at 0.3) and 0.97993, 0.98000, 0.97996
  (edge at 0.5); estimate 0.9800(2). For p1 >= 0.9805 the interior of the band decays.

Front zero 0.9800(2), divergence of chi 0.9800-0.9804(2), zero of the logarithm 0.9801, and loss
of the stationary bulk between 0.9800 and 0.9805: the same coincidence as at p2 = 1/2.

#### p1 = 1 (`edgeA`, bulk only)

- Stationary up to p2 = 0.367 (rho 0.1666(3), chi 2500(400)); at 0.368 rho = 0.144(1) with
  chi = 1.6(6)e4; decays in all 8 runs from 0.369 (half-density at 3.2-6.4e5 steps), with no
  plateau.
- 1/chi convex: straight-line zeros 0.3604 (0.30-0.35) to 0.3681 (0.365-0.367); power law
  xc = 0.3687(3), gamma = 1.35(6) (chi2 4.4 for 6 degrees of freedom).
- Density: the logarithm fits best and vanishes at 0.3685; constant plus power law with xc = 0.3685
  gives rho_c = 0.10-0.12.

## Summary along the line (r = 1/8)

| point | bulk stationary up to | decays from | front zero | chi divergence (power law) | gamma | zero of log fit |
| --- | --- | --- | --- | --- | --- | --- |
| p2 = 0.5 | p1 = 0.9205 | 0.9215 | 0.9212(2) | 0.9210(2) | 1.22(5) | 0.9212 |
| p2 = 0.4 | p1 = 0.9795 | 0.9805 | 0.9800(2) | 0.9800-0.9804(2) | 1.26-1.35 | 0.9801 |
| p1 = 1 | p2 = 0.367 | 0.369 | not run | 0.3687(3) | 1.35(6) | 0.3685 |

At the two points with fronts, the reversal coincides with the extrapolated divergence of chi
within about 3e-4 in p1, and at all three the bulk loses stationarity, without a plateau, where
chi diverges. The density of the last stationary point is 0.16-0.17 everywhere and does not grow
toward the far end of the line. Nothing along the line shows the D&N signature. As before, this
is at r = 1/8, and a discontinuous transition with a window below the resolution and a jump of
about 0.10 is not excluded.
