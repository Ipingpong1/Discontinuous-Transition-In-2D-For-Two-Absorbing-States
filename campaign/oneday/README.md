# One more cluster day (2026-12-09)

Experiments 1 and 2 of the Claude Doc "Day & Night: one more cluster day"
(https://claude.ai/artifact/8CCEC7ud3LmiASfeive3q9). Matias approved experiments 1 and 2 on 2026-12-09
(project chat, 19:57 UTC), to be done by 2026-12-10. Experiment 3 is not run.

Job set: copied from `../final` (runner, worker, reductions, carve, prep_init; unchanged). New here:
`make_manifest.py` (families and numbers; machinery from `base_manifest.py`, a copy of
`../final/make_manifest.py`) and `config.sh` (cluster directories `/scratch/mo2273/dn_oneday/{code,run}`,
sources `fo:` = final states in `/scratch/mo2273/dn_final/run/out`). 1,904 tasks, about 95 H200 GPU-hours
(about 150 on L40S). Dry run of all 16 families on 512^2 with the CPU build: 98 of 98 complete and reduced;
flip tables identical to those of `../final` for the same values.

## Rules fixed before the runs (2026-12-09, before any submission)

Analysis scripts are used unchanged: `../firstorder/drop/analyze_drop.py` (growth criterion, band speeds),
the logistic fit of counts and the twin measures of `../final/analysis/section8` (`s8_common.py`,
`s8_1`, `s8_2`, `s8_3`). `t_min` as in the series compared with: 1e5 steps (p = 1/2 droplets), 3e5 (p = 0.9),
4e5 (r = 3/4); bands 5e5 steps (p = 1/2, p = 0.9) and 1.33e6 (r = 3/4).

Experiment 1 (small lattices at q = 0.04588, 0.04590; 0.012003, 0.012008; 0.043475, 0.043480)

1. Controls. An unseeded lattice is "nucleated" if at any snapshot its largest absorbed region (measure of
   `s8_2`) exceeds the critical radius of that value (310, 463; 726, 1004; 734, 1000). A value is clean if
   at least 3/4 of its unseeded lattices are not nucleated and the mean xi of those lattices changes by
   less than 15% from early (5 to 35% of the run) to late (70 to 100%), or by less than two standard errors.
2. Critical radius. R_50 from the counts on the small lattices against R_50 of the large lattices
   (313, 484; 803, 1107; 773, 1119, with their 68% intervals): agreement if the difference is below two
   combined standard errors, a resolved difference above three. Six comparisons are made, so one value
   between two and three is expected by chance and is reported as such.
3. Size. Counts at the radii run on two sizes (2048^2 and 4096^2 at q = 0.04588; 4096^2 and 8192^2 at
   R = 920, 990, 1080, 1050) are compared by Fisher's exact test per radius. A droplet edge is at least
   8 correlation lengths from its periodic image in every run.
4. The new droplets are a control. They do not enter the pooled fits of s, q* and D of the manuscript.

Experiment 2 (flat fronts)

5. A value of q enters if no band has closed and the bulk density of the unseeded twins changes by less
   than 1% (rule of `s8_3`). The zero is a weighted straight line through the admitted speeds; the error
   is a bootstrap over source states (both bands of a state together).
6. The zero is compared with the droplet value (0.0459406(5), 0.0120210(6), 0.0434938(5)): agreement below
   two combined standard errors, a resolved difference above three. The new zero is reported on its own
   and next to the old one (0.0459417(12), 0.012019(1), 0.043493(1)); it is combined with the old one only
   if the two agree within two standard errors.
7. The new bands at p = 0.9 and r = 3/4 start from the same source states as the bands of `../final`
   (at other values of q), and half of the p = 0.9 and a third of the r = 3/4 states come from the next
   value above the reversal. This is stated wherever the zeros are combined.

## Launch record

2026-12-09, 15:10 Eastern. General account (`torch_pr_1342_general`, Matias's choice of 2026-12-01; he did not
name another), partition `l40s_public`, fairshare 0.31 at submission. Stage 1:

| Job | Family | Workers | Slots | Limit |
|---|---|---|---|---|
| 26139419 | fb_r1 | 3 | 1 | 8 h |
| 26139420 | fb_p09 | 2 | 1 | 10 h |
| 26139421 | fb_r075 | 3 | 1 | 10 h |
| 26139423 | ss_r1_2048 | 1 | 4 | 1.5 h |
| 26139425 | ss_r1_4096 | 1 | 4 | 2 h |
| 26139426 | ss_p09_4096 | 1 | 2 | 3 h |
| 26139427 | ss_p09_8192 | 2 | 1 | 4 h |
| 26139428 | ss_r075_4096 | 1 | 2 | 3.5 h |
| 26139429 | ss_r075_8192 | 2 | 1 | 4.5 h |

Stage 2 (sd_C, stw_C) is submitted when the ss families of its condition are complete.

2026-12-09, 15:20 Eastern: moved to the Courant account at Matias's request (thread, 19:58 UTC). The general
jobs 26139419 to 26139429 were cancelled (two fb_r1 workers had just started; no run was complete) and the
same families resubmitted with `ACCT=torch_pr_1342_courant PART=h200_courant GPU=gpu:h200:1`: fb_r1 26139547
(3 workers), fb_p09 26139550 (2), fb_r075 26139554 (3), ss_r1_2048 26139556, ss_r1_4096 26139561, ss_p09_4096
26139565, ss_p09_8192 26139571 (2), ss_r075_4096 26139576, ss_r075_8192 26139579 (2). Stage 2 goes to Courant too.

2026-12-09, 15:45 Eastern. h200_courant has 24 GPUs, 22 of them held by other users for 1 to 5 hours (one job
for 38 h); only two fb_r1 workers started (6.1e11 site updates per second, 5.5 min per band run). The Courant
account is also accepted on l40s_public (`sbatch --test-only`). The pending fb_p09, fb_r075 and third fb_r1
worker on h200_courant were cancelled and requeued behind the ss families, and Courant-account workers were
added on l40s_public: ss_r1_2048 26141681, ss_r1_4096 26141683, ss_p09_4096 26141684, ss_p09_8192 26141685 (2),
ss_r075_4096 26141686, ss_r075_8192 26141687 (2), fb_p09 26141688 (2), fb_r075 26141689 (3); on h200_courant
fb_p09 26141690, fb_r075 26141691. Workers of one family share it through the claims, on either partition.

2026-12-09, 16:44 Eastern: 16 GPUs running since about 15:47, no failed run, no absorbed source. ss_r1_2048 and
ss_r1_4096 complete; stage 2 for p = 1/2 submitted (Courant account, l40s_public): sd_r1 (2 workers, 2 slots)
and stw_r1 (1 worker, 2 slots). Several slots give no speed-up on 4096^2 (4 x 7.5e10 site updates per second).

2026-12-09, 17:29 Eastern: no failed run. Complete: fb_r1 47/108, fb_p09 28/144, fb_r075 15/84, ss_r1 64/64,
ss_p09 48/48, ss_r075 32/48, sd_r1 24/512, stw_r1 10/96. Submitted (Courant, l40s_public): sd_p09 (3 workers),
stw_p09 (1); they wait for the 16-GPU limit (QOSMaxGRESPerUser).

2026-12-09, 18:25 Eastern: no failed run, no absorbed source. Complete: fb_r1 67/108, fb_p09 53/144, fb_r075
30/84, all ss families (160/160), sd_r1 124/512, stw_r1 65/96, sd_p09 29/304, stw_p09 7/96. Submitted (Courant,
l40s_public): sd_r075 (6 workers), stw_r075 (3); they start as the 16-GPU limit frees GPUs. All families are
now submitted.

## Results (2026-12-10; all 1,904 runs complete by 02:57 Eastern, none failed, no absorbed source)

Analysis: `analysis/an_bands.py` (s8_3_bands.py with the new task lists, otherwise unchanged) and
`analysis/an_drops.py` (analyze_drop.py unchanged; counts, R_50 and twin measures as s8_1, s8_2). Logs
`analysis/bands.log`, `analysis/drops.log`; JSON beside them. Outputs in `out/` (11 GB, not tracked).

Experiment 2, zero of the flat-front speed (rules 5, 6; every value admitted)

| condition | new zero (bootstrap 68%) | slope per step | old zero | droplets | new against droplets |
|---|---|---|---|---|---|
| p = 1/2 | 0.0459398 [394, 402] | 7.6(4) | 0.0459417(12) | 0.0459406(5) | -0.8e-6, 1.3 SE: agreement |
| p = 0.9 | 0.0120192 [188, 196] | 15.7(1.5) | 0.012019(1) | 0.0120210(6) | -1.8e-6, 2.3 SE: neither |
| r = 3/4 | 0.0434921 [918, 927] (0.0434919 to 0.0434922 with t_min) | 9.7(9) | 0.043493(1) | 0.0434938(5) | -1.7e-6, 2.4 SE: neither |

New and old zeros agree within two standard errors at every condition (1.5, 0.2, 0.5) and may be combined:
0.0459400(4), 0.0120192(4), 0.0434923(4). The front zero lies below the droplet value at all three conditions
(1.3, 2.3, 2.4 SE; about 3.4 SE together): a systematic offset of 1 to 2e-6 between the reversal point
extrapolated with the leading-order growth law and the flat front. It is inside the uncertainties the paper
quotes for q* (4e-6 at p = 1/2, "span 3 to 4e-6" elsewhere). At r = 3/4 the reference strips lose 0.3 to 0.6%
of their density (admitted, below 1%), and the slope 9.7(9) is above the old 7.4 to 7.9 (1.6 SE).

Experiment 1, critical radii on small lattices (rules 2, 3): all six agree with the large lattices

| condition | q | R_50 small lattices | R_50 large lattices | ratio | combined SE |
|---|---|---|---|---|---|
| p = 1/2 | 0.04588 | 321 [311, 331] (4096^2); 336 [320, 358] (2048^2) | 313 [298, 328] | 1.03; 1.07 | +0.4; +0.9 |
| | 0.04590 | 459 [446, 471] | 484 [465, 504] | 0.95 | -1.1 |
| p = 0.9 | 0.012003 | 767 [739, 798] | 803 [770, 838] | 0.96 | -0.8 |
| | 0.012008 | 1062 [1003, 1134] | 1107 [1053, 1170] | 0.96 | -0.5 |
| r = 3/4 | 0.043475 | 779 [751, 809] | 773 [738, 813] | 1.01 | +0.1 |
| | 0.043480 | 1011 [974, 1052] | 1119 [1072, 1170] | 0.90 | -1.7 |

Size tests (same radius on two sizes): eight comparisons, Fisher p from 0.32 to 1.00.

Experiment 1, unseeded copies (rule 1): met at the middle value of each condition, not at the deepest

| condition | q | L | not nucleated | xi early to late (those lattices) | rule 1 |
|---|---|---|---|---|---|
| p = 1/2 | 0.04588 | 2048 | 32/32 | 71(4) to 92(8), +48(19)% | not met |
| | 0.04588 | 4096 | 23/32 | 92(6) to 90(6), +3(8)%; all lattices +33(19)% | not met (72% < 75%) |
| | 0.04590 | 4096 | 32/32 | 102(13) to 99(22), 0(8)% | met |
| p = 0.9 | 0.012003 | 4096 | 32/32 | 136(8) to 148(8), +18(8)% | not met |
| | 0.012003 | 8192 | 16/16 | 144(9) to 168(21), +20(12)% | met only by the two-SE clause |
| | 0.012008 | 4096 | 32/32 | 119(5) to 117(6), +5(7)% | met |
| | 0.012008 | 8192 | 16/16 | 118(7) to 137(11), +21(13)% | met only by the two-SE clause |
| r = 3/4 | 0.043475 | 4096 | 32/32 | 135(5) to 165(13), +30(13)% | not met |
| | 0.043475 | 8192 | 16/16 | 157(11) to 187(13), +22(8)% | not met |
| | 0.043480 | 4096 | 32/32 | 129(6) to 137(11), +12(9)% | met |
| | 0.043480 | 8192 | 16/16 | 132(5) to 141(7), +9(7)% | met |

Reading: no unseeded lattice at p = 0.9 or r = 3/4 formed a region above the critical radius (0 of 192); at
p = 1/2 nine of 32 did at q = 0.04588 on 4096^2 and none elsewhere. The deepest value of each condition still
fails rule 1, because xi grows by 20 to 50% during the run without a supercritical region. Stationary
distances are now 0.04590, 0.04592, 0.04593 (p = 1/2), 0.012008, 0.012013 (p = 0.9), 0.043480, 0.043485
(r = 3/4). xi from 4096^2 and 2048^2 lattices is noisy (errors 5 to 20%). Per rule 4 none of the new droplets
enters the pooled fits. The manuscript was not edited.

## Checks of the front against droplet difference (2026-12-11; existing data, no new runs)

`analysis/an_gap.py` (log `analysis/gap.log`, numbers `analysis/gap.json`). Question: do the two estimates of
the reversal point share inputs, and can either carry a bias of one sign?

Shared inputs. No source state feeds both the new bands and the absorbing droplets of the pooled fits, at any
of the three conditions (checked by name; the 8192^2 states of p = 0.9 and r = 3/4 that the bands use also
carry active patches, which are a separate fit). The grids of q differ. Common to both: the simulator, the
cutting tool, and the definition of area and width as a deficit of pairs against the far density
(`analyze_drop.py`). The three conditions share nothing with each other.

Droplet side.

| condition | g* for R >= 200 (paper) | R >= 400 | R >= 600 | R >= 1000 | with a term -E/R: E, g* | error of g*: lattices, source states |
|---|---|---|---|---|---|---|
| p = 1/2 | 0.0459406 [401, 410] | 0.0459399 [393, 405] | 0.0459400 [394, 407] | 0.0459404 [396, 412] | 11.1 [6.6, 15.6], 0.0459393 [386, 401] | 4.8e-7, 4.7e-7 (64 states) |
| p = 0.9 | 0.0120210 [204, 216] | 0.0120212 [205, 218] | 0.0120206 [199, 213] | 0.0120203 [194, 212] | -1.9 [-9.8, 6.9], 0.0120211 [203, 219] | 6.0e-7, 7.5e-7 (8 states) |
| r = 3/4 | 0.0434938 [933, 943] | 0.0434938 [932, 944] | 0.0434933 [927, 940] | 0.0434934 [924, 943] | 0.6 [-2.9, 4.1], 0.0434937 [930, 945] | 5.1e-7, 4.8e-7 (8 states) |

At p = 1/2 the droplet value falls onto the front zero (0.0459398(4)) once droplets of mean radius below 400
are left out, and a term -E/R is resolved (2.5 SE): the leading-order law is biased by the small droplets.
At p = 0.9 and r = 3/4 the cut moves the value by 0.4 to 0.7e-6 of the 1.6 to 1.8e-6 and no such term is
resolved. Resampling source states in place of lattices does not widen the errors.

Front side.

- Start of the fit: zero 0.0459397 to 0.0459400 for t_min from 1e5 to 1.5e6 (p = 1/2); 0.0120192 for 1e5 to 1e6
  (p = 0.9); 0.0434926, 0.0434924, 0.0434922, 0.0434919, 0.0434921 for 4e5 to 2.67e6 (r = 3/4). No transient of
  the size of the difference at the t_min of the droplets.
- Bootstrap with each state resampled jointly at all g: half widths 2.4e-7, 2.8e-7, 4.8e-7 (not larger than
  the 4, 4, 5e-7 of `an_bands.py`); the speeds of one state at different g are uncorrelated.
- Source states by the g at which they were prepared (same band g, common slope): at p = 0.9 the bands cut
  into states of 0.01204 give a zero 1.3(8)e-6 below those of 0.01202; at r = 3/4 those of 0.04351 lie
  1.2(7)e-6 below those of 0.04350. Same sign, 1.6 and 1.7 SE. Zeros of the states prepared closest to the
  reversal alone: 0.0120199 and 0.0434926, which leaves 1.1 and 1.2e-6 to the droplets. At p = 1/2 all states
  are of 0.04594.
- Symmetry: bands of the dead and of the live state must give the same zero. They differ by -1.6(8)e-6
  (2.0 SE) at p = 1/2 and by 0.0(1.1) and 0.1(6)e-6 at the two other conditions.

Reading. The "3.4 SE together" above counts statistical errors only. Both estimates move by about 1e-6 under
choices that should not matter (radius cut, source value), and a comparison that is zero by symmetry comes out
at 2 SE in one of three conditions. The sign of the difference is the same at the three conditions, its cause
is not identified by these data (small droplets at p = 1/2; partly the source states of the bands at the two
others), and the reversal point is known to about 2e-6 at each condition.

Unrounded values (base windows): front zeros 0.04593978(40), 0.01201921(42), 0.04349219(46); droplets 0.04594058(48),
0.01202102(60), 0.04349380(51); differences 0.80, 1.80, 1.61e-6 at 1.3, 2.5, 2.3 combined SE (3.5 together). The
manuscript therefore gives the zero at r = 3/4 as 0.0434922(5) and the differences as 0.8, 1.8 and 1.6e-6; the
table of the Results section rounds the same numbers to 0.0434921, 1.7e-6 and 2.3, 2.4 SE.

Correction to an earlier summary: the uncertainty the manuscript quotes for the reversal at p = 1/2 is 4e-6
(0.045940(4)), not 2e-5. The differences are 2 to 5 times smaller than it, not 10 to 20.
