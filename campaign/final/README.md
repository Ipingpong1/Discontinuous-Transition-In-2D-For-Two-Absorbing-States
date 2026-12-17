# Final experiments before submission (designed 2026-12-01)

Job set for the series of the design "Day & Night: final experiments before submission"
(Claude Doc, https://claude.ai/artifact/K1wPJRGMtVtSRP84TKSG2t).  Purpose: widen the first-order
claim of `manuscript/` beyond p = alpha = 1/2 with parallel update, and harden its core.

**State on 2026-12-01: stage 0 and stage 1 submitted (see "Launch record" below); stage 2 waits for its
sources; stage 3, H3 and S2 are not generated.**

## What is here

Copied from `../firstorder/gpu2` (runner, worker, reductions) and `../firstorder/drop/carve.py`
(discs, bands, active patches), with these changes:

- `make_manifest.py`: four conditions (r1, p09, eta, r075) with their flip tables, 16 families in
  stages 0 to 2; writes `manifest.tsv`, `inits.tsv`, `tasks.tsv`, `families.json`,
  `rulecheck_tables.txt`; `--test` writes the `*_test.*` versions on 512^2 sites.
- `prep_init.py`: a source is either `fo:FILE` (states of 2026-11-20 in SRC_STATES) or the final
  checkpoint of a run of this campaign, which must be complete; a source that ended absorbed
  gives a `NAME.skip` marker instead of an initial state.
- `runner.py`: leaves out tasks with a `.skip` marker.  `reduce_chain.py`: block size per family.
- `rulecheck.sh`: CPU against GPU, byte for byte, for one flip table of each condition.
- `config.sh`: new cluster directories `/scratch/mo2273/dn_final/{code,run}`; account and
  partition still as in November.

## Families (production manifest: 1668 tasks, about 333 GPU-hours on H200)

| Stage | Family | Tasks | GPU-h | Content |
|---|---|---|---|---|
| 0 | pilot | 4 | 0.1 | throughput and pipeline check per condition |
| 1 | h1_quench | 84 | 76 | H1: quenches from q = 0.04596 to 0.04580 ... 0.04590 on 16384^2 |
| 1 | h2_states, h2_states16 | 120 | 19 | H2: stationary states from random initial conditions |
| 1 | a_p09, a_eta, a_r075 (+ `_16`) | 248 | 58 | stage A: bulk scans of G1, G2, S1 |
| 2 | h2_drop, h2_drop16, h2_act, h2_twin | 672 | 124 | H2: one droplet or patch per lattice, 16 lattices per point, controls |
| 2 | band_p09, band_eta, band_r075 | 540 | 56 | stage A2: flat fronts in the scan states, with twins |

Not generated yet: the droplet ladders and quenches of G1, G2, S1 (stage 3; they follow from the
reversal, front slope, curvature coefficient and correlation length of stages 1 and 2), H3
(lifetime turnover, partly CPU), and S2 (r = 1/2, only if S1 succeeds).

## Dry run (2026-12-01, workstation CPU, dnsim v1.5 of `../firstorder/local/build`)

    python3 make_manifest.py --test
    export OMP_NUM_THREADS=1 FAMILIES_JSON=families_test.json
    for fam in pilot h2_states h2_states16 h1_quench a_p09 a_p09_16 a_eta a_eta_16 a_r075 \
               h2_drop h2_drop16 h2_act h2_twin band_p09 band_eta band_r075; do
      python3 prep_init.py --inits inits_test.tsv --family $fam --src /nonexistent --out dryrun/out
      python3 runner.py --manifest manifest_test.tsv --family $fam --binary BIN --root $PWD/dryrun --slots 6
    done

All 133 test tasks completed and were reduced (42 s).  Checked in the block maps: a seeded disc has
no unlike bonds inside, an active patch has bonds only inside, a band empties the intended rows, a
twin is untouched; the flip tables in the output headers are those intended.  The dry-run outputs
were deleted.  Not yet checked: the CUDA build with the new flip tables (the worker's rule check
does this at the start of every job) and the throughput at r < 1.

## To launch (after the user's yes)

    ./push.sh                      # workstation: copies code and manifests to the cluster
    ./submit.sh pilot              # cluster, in CODE: one GPU, validation, rule check, four short runs
    ./submit.sh h1_quench 4        # then stage 1: h2_states, h2_states16, a_p09, a_p09_16, a_eta, a_eta_16, a_r075
    ./sync.sh                      # workstation: time series, block maps, correlations, logs

Stage 2 families are submitted when their sources are complete.  Resubmitting is always safe.

## Launch record

2026-12-01, about 02:20 Eastern.  The user chose tiers 1 and 2, the general account, and said yes to
submitting (project chat, 07:14 UTC).  Findings before submission:

- The scheduler accepts `torch_pr_1342_general` for GPU jobs only on the public partitions.  `h200`
  and `h200_courant` answer "GPU job setup is not valid".  `sbatch --test-only` estimated a start at
  08:43 the same day on `l40s_public` and on 2026-12-04 on `h200_public`.
- QOS `gpu48`: at most 16 GPUs per user at a time, 2 days per job.
- dnsim has not run on an L40S before.  The worker now picks the nvcc architecture from the GPU it
  gets (L40S 89, H200 90); every job validates the CUDA build against the CPU build before it runs.
- The four flip tables passed `rulecheck.sh` (CPU against CUDA, byte for byte) on the workstation.

| Job | Family | Workers | Partition | Limit |
|---|---|---|---|---|
| 25300884 | pilot | 1 | l40s_public | 0:45 |
| 25300885 | a_p09 | 3 | l40s_public | 14 h |
| 25300886 | a_r075 | 3 | l40s_public | 14 h |
| 25300887 | a_eta | 3 | l40s_public | 14 h |
| 25300888 | h2_states | 2 | l40s_public | 14 h |
| 25300889 | h2_states16 | 2 | l40s_public | 14 h |
| 25300891 | a_p09_16 | 2 | l40s_public | 14 h |
| 25300893 | a_eta_16 | 2 | l40s_public | 14 h |
| 25300894 | h1_quench | 8 | l40s_public | 14 h |
| 25300895 | h1_quench | 4 | h200_public | 14 h |

Code `/scratch/mo2273/dn_final/code`, outputs `/scratch/mo2273/dn_final/run`.  To do after the pilot:
read the throughput on the L40S, then size the remaining workers.  Stage 2 follows stage 1.

Pilot (job 25300884, L40S): CPU/GPU validation and the four rule checks passed; 3.2 to 3.5e11 site
updates per second at L = 8192 and 16384 (0.62 of an H200).  All l40s_public jobs within the 16-GPU
limit started within three minutes of submission (02:18 to 02:21), not at the scheduler's estimate.

H3 (lifetime turnover), submitted 02:22:

| Job | Content | Resources | Limit |
|---|---|---|---|
| 25301123 | `../firstorder` lifeD: q = 0.04586, L = 64 ... 1024, 64 runs, at most 1e8 steps | 64 CPUs, partition cs | 40 h |
| 25301124 | `../firstorder` lifeE: q = 0.04588, L = 64 ... 512, 64 runs, at most 1e8 steps | 32 CPUs, partition cs | 24 h |
| 25301143 | family h3_life: q = 0.04588, L = 768 ... 4096 and q = 0.04586, L = 1536 ... 4096, 32 runs | 2 workers, 4 slots, l40s_public | 14 h |

The CPU campaigns use the job set of `../firstorder/cpu` (root `/scratch/mo2273/dn_fo`), with the
same protocol as lifeA to lifeC.  L = 8192 of the design was dropped: it lies in the regime of many
droplets, costs most, and adds nothing to the turnover.  Expected lifetimes (small-lattice law of
lifeB with the exponential rate extrapolated in q, and 1 / (J L^2) from the measured nucleation
rates): a maximum near L = 1024, about 1.4e8 steps at q = 0.04588 and 1.7e7 at q = 0.04586.

## State on 2026-12-01, 19:45 Eastern (after a workstation outage of about 16 hours)

All stage 1 families and both CPU campaigns completed without a failed run; `h3_life` had 182 of 256
runs done.  The GPUs were idle from 19:12 except for `h3_life`.  Stage 2 submitted at 19:30 (limit 36 h):

| Job | Family | Workers | Partition |
|---|---|---|---|
| 25366898 | band_p09 | 2 | l40s_public |
| 25366899 | band_eta | 2 | l40s_public |
| 25366900 | band_r075 | 3 | l40s_public |
| 25366901 | h2_drop16 | 4 | l40s_public |
| 25366902 | h2_drop | 1 | l40s_public |
| 25366904 | h2_act | 1 | l40s_public |
| 25366905 | h2_twin | 1 | l40s_public |
| 25366906 | h2_drop16 | 4 | h200_public |

First reductions (preliminary; files in `analysis/`):

- Scans (density over the last fifth of the run, chi and xi from Ornstein-Zernike fits of S(k)):
  p = 0.9: stationary for q >= 0.01202 (rho 0.2750, xi 101(1); 104.0(7) on 16384^2), slow decay at
  0.01200, decay for q <= 0.01198.  Second rule: stationary for eta >= 0.01285 (rho 0.2204, xi 110(3)),
  decay at 0.01283.  r = 3/4: stationary for q >= 0.04349 (rho 0.2353, xi 131(13); 106(4) at 0.04350),
  slight drift at 0.04348, decay for q <= 0.04347.  The metastable windows below the reversal are
  narrower than the design assumed (about 2e-5 at p = 0.9 and for the second rule, about 1.5e-5 at
  r = 3/4), and the scan steps of 2e-5 are too coarse for p = 0.9 and the second rule: a finer set of
  states is needed before the ladders.
- H1 (`analysis/h1_quench_summary.json`, analyze_quench.py unchanged): droplets above radius 500:
  42 in the 12 runs at q = 0.04589; at q = 0.04590, 8 of 16 runs formed one (9 in all) and 5 hold a
  droplet above radius 1000 at the end.  Expected from the November fits: 37 and 4 (draft's form), 20
  and 1 (inverse square), 1 and 0 (power law vanishing at 0.04589).  Refit to 68 rates (q <= 0.04589):
  exp[-B/(q*-q)] with q* fixed at 0.0459395 gives chi2 86 for 66 and B = 4.64e-4; with q* free, 80.9
  for 65 and q* = 0.045949.  A power law and the inverse-square form still fit as well with a free
  end point (82 for 65 each), but only with end points 0.045905 and 0.045995, outside the bracket of
  the front reversal [0.04592, 0.04596]; the power law with q* fixed gives 162 for 66.
- H3, CPU part (`analysis/h3_cpu_summary.json`): at q = 0.04586 the lifetime rises to 1.23e7 steps at
  L = 768 and falls to 9.2e6 at L = 1024; at q = 0.04588 it still rises at L = 512 (1.13e7).

## State on 2026-12-02, 11:45 Eastern; stage 3

Stage 2 waited in the queue (fairshare of the general account fell to 0.13 after stage 1): band_p09
started 02:24, band_eta and band_r075 06:30 to 08:15, the H2 families about 08:15.  No failed run.
At 11:07: band_p09 171/180, band_eta 95/180, band_r075 39/180, h2_drop 23/288, h2_drop16 8/128,
h2_act 37/240, h2_twin 6/16, h3_life 256/256.  The four h200_public workers have not started.

Flat fronts (analyze_drop.py on `analysis/tasks_band_*.tsv`, speed per step, positive when the
absorbing phase advances; fits from t >= 5e5 steps, r = 3/4 from 1.33e6 steps; band_eta and
band_r075 incomplete):
- p = 0.9: +3.05(22)e-4 at q = 0.01200, -0.25(14)e-4 at 0.01202, -3.85(22)e-4 at 0.01204: zero at
  0.012018(1), slope about 17.  Values at q >= 0.01206 are not speeds (the band closes).
- second rule: -0.06(11)e-4 at eta = 0.01285, -2.40(10)e-4 at 0.01287: zero at 0.012850(1), slope 11.7.
- r = 3/4: +1.70(11), +1.22(19), +0.30(17), -0.42(17), -1.42(12) e-4 at q = 0.04347 ... 0.04351: zero
  near 0.043494, slope 7.8 per step (10.4 per unit of physical time).

Stage 3 (make_manifest.py; families st_r075_16, lad_*, ladtw_*, ladact_*, qn_*; 1,012 tasks, about
400 H200 GPU-hours).  Critical radii predicted as K / (s dq) with K = 0.13 assumed (0.118 at r = 3/4):
p = 0.9: q = 0.012003, 0.012008, 0.012013 (R_c 510, 765, 1530); second rule: eta = 0.012835, 0.012840,
0.012845 (740, 1110, 2220); r = 3/4: q = 0.043475, 0.043480, 0.043485 (600, 810, 1260).  Seven radii
from 0.4 to 2.5 R_c, 8 lattices of 16384^2 with four, two or one disc according to the radius; no
separate pilot ladder (the stop rule's single extension covers a wrong K).  The states are those of
q = 0.01202, eta = 0.01285 and, at r = 3/4, new states at q = 0.04350 (st_r075_16), carved and run
at the target value, with unseeded twins.  Dry run of all stage 3 families passed.

Submitted 11:40 (limit 36 h): st_r075_16 25429681 (2 workers), lad_p09 25429682 (3), lad_eta 25429683
(3), ladtw_p09 25429684, ladtw_eta 25429685, ladact_p09 25429686, ladact_eta 25429687, ladact_r075
25429688, qn_p09 25429689, qn_eta 25429690, and a second h2_drop worker 25429692.
Still to submit when st_r075_16 is complete: lad_r075, ladtw_r075, qn_r075.

H3 complete (`analysis/h3_all_summary.json`; lifetime = first time the density is below 0.14):
q = 0.04586: 6.4e6, 1.23e7, 9.2e6, 7.0e6, 4.7e6, 3.2e6 steps at L = 512, 768, 1024, 1536, 2048, 4096;
q = 0.04588: 1.13e7, 4.0e7, 6.0e7, 3.3e7, 2.2e7, 9.3e6.  The lifetime turns over near L = 768 and 1024.
Beyond the maximum it falls by a factor 2.3 to 2.8 per doubling of L, less than the 4 of 1 / (J L^2),
because the growth time of a droplet adds; tau L^2 at q = 0.04588, L = 4096 is 1.55e14 against
1 / J = 1.52e14 from the H1 rate.

## H2 reduced (2026-12-04, preliminary)

`analysis/h2_drop.log`, `analysis/h2_drop16.log` (analyze_drop.py unchanged; t_min 1e5 on 8192^2, 2e5
on 16384^2; one droplet per lattice, 16 lattices per point, 8 at q >= 0.04594 on 16384^2).

- Growing droplets against seeded radius are monotonic at every q below the reversal:
  q = 0.04588: 1, 4, 7, 10, 14, 16 of 16 at R = 200, 250, 300, 350, 450, 600;
  q = 0.04590: 0, 3, 6, 10, 14, 16 at R = 300, 375, 450, 525, 650, 900;
  q = 0.04592: 0, 4, 9, 11, 12, 16 at R = 500, 700, 900, 1100, 1300, 1600;
  q = 0.04593: 1, 2, 7, 15, 16 at R = 1000, 1400, 1900, 2600, 3600.
- At q = 0.04594: 0, 0, 1 of 8 at R = 1000, 2000, 3600; at q = 0.04596: 0 of 24.
- Per-q fits (dA/dt)/2pi = a R - D: critical radius D / a = 312, 467, 950, 1805 at q = 0.04588,
  0.04590, 0.04592, 0.04593 (manuscript, pooled law: 298, 449, 910, 1865); D = 0.163(18), 0.181(12),
  0.152(13), 0.149(14), and 0.141(30), 0.135(21) at 0.04594, 0.04596 (manuscript: 0.132(6)); a = 5.24(38),
  3.87(19), 1.60(12), 0.83(6), -0.04(13), -1.52(11) e-4.
- Active patches: q = 0.04596: 1, 0, 9, 14, 13 of 16 at R = 520, 700, 870, 1200, 1650 (predicted
  critical radius 868); q = 0.04598: 0, 2, 7, 13, 15 at R = 260, 350, 440, 600, 830 (439);
  q = 0.04600: 0, 1, 2, 13, 16 at R = 175, 235, 295, 410, 560 (294; the change is nearer 350).
Not yet done: the pooled fit (fit_drop.py) with the new droplets, the twins, a bootstrap over lattices.

## 2026-12-04, 14:20 Eastern: Courant account

The user approved moving pending work to the Courant account (project chat, 19:17 UTC).  By then the
general queue had opened: 16 general workers were running on l40s_public (the per-user limit of QOS
gpu48), with only lad_r075 worker 3 and qn_r075 pending.  Those two were cancelled, and Courant workers
on h200_courant were added: qn_r075 25683050 (1), lad_r075 25683051 (3), lad_eta 25683052 (3),
lad_p09 25683053 (1).  `submit.sh` now takes ACCT, PART and GPU from the environment.  Progress at
14:17: lad_p09 84/192, lad_eta 24/192, lad_r075 8/192, ladact 105, 68, 53 of 160, qn_p09 12/20,
qn_eta 13/20.

## Ladders at p = 0.9 and for the second rule (2026-12-05, first reduction)

`analysis/lad_p09.log`, `analysis/lad_eta.log` (analyze_drop.py unchanged, t_min 3e5 steps), twins from
the time series (density over 5-25% and 80-100% of the run).  lad_p09 lacked one run (g0.01203_R1600_s2,
cut at a time limit, resubmitted as job 25770970).  Against the rules fixed in the design:

p = 0.9 (reversal 0.012018(1) from the bands)
- growing / seeded, smallest to largest radius: q = 0.012003: 0, 0, 0, 5, 5, 25, 28 of 32 (R = 200 ... 1280);
  0.012008: 0, 0, 4, 6, 12, 23 of 32 and 14 of 16 (310 ... 1910); 0.012013: 0, 1, 4, 12 of 32, 13, 13 of 16,
  8 of 8 (610 ... 3820).  Twins change by -0.06%, -0.40%, -0.08%.  Rule 1 and 2 met at three distances.
- q = 0.01202 and 0.01203: 0 of 76 grow.  Rule 3 met.
- per-q fits: a = 3.25(22), 2.17(17), 1.33(8), -0.12(18), -1.13(23) e-4, D = 0.19 to 0.25 (0.225(20) at
  0.012003); D / a = 693, 999, 1717; a(q) vanishes near 0.012019.  Rule 4 met.
- active patches: q = 0.01203: 0, 0, 1, 4, 8 of 16 at R = 380 ... 1220; q = 0.01204: 0, 0, 0, 2, 6 of 16 at
  210 ... 660.  A threshold is visible but the radii stop at about half growing; larger patches needed.

Second rule (reversal 0.012850(1))
- eta = 0.012835: 5, 16, 27, 29, 31, 32 of 32, 16 of 16 (R = 300 ... 1850), but the twins lose 3.1% of their
  density: this distance fails rule 2.  eta = 0.012840: 3, 16, 21, 26, 30 of 32, 16, 16 of 16 (440 ... 2780),
  twins -0.53%.  eta = 0.012845: 6, 13 of 32, 9, 13, 15 of 16, 8, 8 of 8 (890 ... 5550), twins -0.33%.
  Rules 1 and 2 met at two distances.
- eta = 0.01285 (the reversal): 0, 3 of 16, 2 of 8 at R = 800, 1600, 3000; eta = 0.01286: 0 of 40.  Rule 3 met
  (25% at the largest radius at the reversal itself).
- per-q fits: a = 1.76(9), 1.04(5), 0.50(3), -0.02(14), -1.27(11) e-4, D = 0.064(9), 0.071(7), 0.076(8);
  D / a = 364, 683, 1526; a(q) vanishes at 0.012850.  Rule 4 met.
- active patches: eta = 0.01287: 1, 6, 15, 16, 16 of 16 at R = 330 ... 1050; eta = 0.01286: 10, 14, 15, 16, 16
  at 670 ... 1600.
Not yet done: bootstrap over lattices, pooled fits (fit_drop.py), quench analysis, r = 3/4.

Extension, 2026-12-05 19:10 Eastern (the single extension of the stop rule; asked for by the project
coordinator, within tier 1): larger active patches at p = 0.9.  Families ladact2_p09 (q = 0.01204,
R = 900, 1250, 1700 on 8192^2, 16 lattices; job 25773584) and ladact2_p09_16 (q = 0.01203, R = 1600, 2100,
2800 on 16384^2, 16 lattices; job 25773585, 3 workers), Courant account, about 16 H200 GPU-hours.

## All conditions reduced (2026-12-06)

All 3,204 runs are complete (one lad_r075 run, g0.043495_R800_s3, was cut at a time limit and resubmitted
as job 25849939; the numbers below lack it).  No run failed.  New script `analysis/pooled_fit.py`: one fit
y = s (g* - g) R - D to every droplet with a rate, (16%, 84%) intervals from 2000 resamplings of lattices.
Speeds and D are per step (at r = 3/4 divide by 0.75 for physical time).

| condition | droplets / lattices | s | g* | D | critical radii (below the reversal) |
|---|---|---|---|---|---|
| p = 1/2, r = 1 (H2) | 388 / 388 | 8.05 [7.88, 8.23] | 0.0459406 [0.0459401, 0.0459411] | 0.151 [0.146, 0.157] | 310, 463, 913, 1776 |
| p = 0.9 | 524 / 166 | 16.7 [15.8, 17.6] | 0.0120209 [0.0120203, 0.0120216] | 0.217 [0.209, 0.225] | 724, 1004, 1636 |
| second rule | 588 / 191 | 11.9 [11.6, 12.2] | 0.0128490 [0.0128487, 0.0128492] | 0.066 [0.062, 0.070] | 394, 613, 1381 |
| second rule without eta = 0.012835 | 398 / 136 | 11.2 [10.8, 11.6] | 0.0128493 [0.0128491, 0.0128497] | 0.072 [0.068, 0.077] | 688, 1481 |
| r = 3/4 | 575 / 177 | 8.21 [7.99, 8.44] | 0.0434938 [0.0434933, 0.0434943] | 0.113 [0.109, 0.117] | 734, 1000, 1568 |

Manuscript values at p = 1/2: s = 7.42, q* = 0.045940, D = 0.132 (different droplets, flat bands included).
Flat-front zeros: 0.012018(1) (p = 0.9), 0.012850(1) (second rule), about 0.043494 (r = 3/4).

Active patches fitted alone give a larger D: 0.189 [0.180, 0.198] (p = 1/2), 0.278 [0.262, 0.295] (p = 0.9, with
the extension), 0.115 [0.106, 0.125] (second rule), 0.177 [0.167, 0.188] (r = 3/4), with g* 2e-6 to 4e-6 lower.
The mirror test therefore holds for the existence of the threshold and to 15-40% for its radius, not with
one coefficient.

r = 3/4 against the rules (`analysis/lad_r075.log`, t_min 4e5 steps): growing / seeded at q = 0.043475:
0, 1, 4, 10, 18, 23, 30 of 32 (R = 240 ... 1500); 0.043480: 0, 0, 3, 5, 15, 23 of 32, 16 of 16 (320 ... 2020);
0.043485: 1, 1, 6, 12 of 32, 6, 11, 15 of 16 (500 ... 3150); twins -0.42%, -0.20%, +0.03%; at q = 0.043495 and
0.04351: 0 of 92.  All four rules met.  Active patches: q = 0.04351: 0, 1, 3, 9, 13 of 16 (430 ... 1350);
q = 0.04352: 0, 2, 3, 6, 13 of 16 (260 ... 840).

p = 0.9 larger patches (`analysis/ladact2_p09.log`): q = 0.01203: 10, 12, 14 of 16 at R = 1600, 2100, 2800;
q = 0.01204: 10, 14, 16 of 16 at R = 900, 1250, 1700.  With the first set the threshold is crossed.

Quenches (`analysis/qn_*.log`, analyze_quench.py unchanged, four runs per value on 16384^2): compact droplets
nucleate and grow in all three conditions, more of them the farther below the reversal (droplets above
radius 500: p = 0.9, 0-2 per run at q = 0.01200 to 23-31 at 0.01196; second rule 12-18 at 0.01283 to 31-42 at
0.01279; r = 3/4, 1-4 at 0.04347 to 26-31 at 0.04343).  The density outside the droplets stays within 0.5% of
its initial value at p = 0.9 and r = 3/4; for the second rule it falls by 2% at 0.01283 and 7% at 0.01279.
No rate law was fitted (four runs per value, absorbed fraction 0.03 to 0.6 at the end).
