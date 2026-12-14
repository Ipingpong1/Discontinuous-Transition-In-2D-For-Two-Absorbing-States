# Section 8 analyses on existing data (2026-12-08)

Analysis tasks 1 to 7 of `reports/unified_direction_2026-12-06.md`, Section 8. No new simulations.
The manuscript was not edited. One run was fetched from the cluster (`lad_r075_g0.043495_R800_s3`,
job 25849939, complete), and the r = 3/4 ladder and all three band families were reduced again with
`analyze_drop.py` unchanged.

All speeds, s and D are per step unless "physical time" is written. Brackets are (16%, 84%)
bootstrap intervals over lattices. "Plan" means the plan file above.

## Files

| Script | Task | Output (local, git-ignored) |
|---|---|---|
| `s8_common.py` | loading, fits, bootstrap | |
| `s8_1_growth_law.py` | 1: Section 2 of the plan | `s8_1_growth_law.json`, `.log` |
| `s8_2_twins.py` | 2: xi and chi of the twins | `s8_2_twins.json`, `.log` |
| `s8_3_bands.py` | 3: zeros of the flat-front speed | `s8_3_bands.json`, `.log` |
| `s8_4_magnetization.py` | 4: magnetization, droplets by state | `s8_4_magnetization.json`, `.log` |
| `s8_5_h1.py` | 5: nucleation rate table | `s8_5_h1.json`, `.log` |
| `s8_6_h3.py` | 6: lifetime turnover | `s8_6_h3.json`, `.log` |
| `s8_7_framing.py` | 7: D with the reversal held fixed, rough rate laws | `s8_7_framing.json`, `.log` |
| `s8_8_separation.py` | issue 13: droplet separations | `.log` |

Run order: `s8_1` first (`s8_4`, `s8_6`, `s8_7` read its JSON). Inputs: the summaries in
`campaign/final/analysis/`, the block maps and time series in `campaign/final/out/`,
`campaign/firstorder/drop/*_summary.json`, `campaign/firstorder/lifeD`, `lifeE`. New reductions:
`lad_r075_summary_full.json` (848 droplets, replaces `../lad_r075_summary.json`), `band_*_full.json`.
The repository tracks scripts and notes only, so the JSON and log files stay on the workstation.

## What contradicts the plan or the campaign notes

1. **Band zero at r = 3/4 is 0.0434926(8), not "about 0.043494".** `../band_r075.json` was written
   when 39 of 144 bands were done, and `../band_eta.json` when about 95 were. With all 144 bands
   (Section 3 below): r = 3/4 0.043493(1); second rule 0.012849(1), not 0.012850(1); p = 0.9
   0.0120185(8) or 0.0120194(7) depending on t_min.
2. **Rule 2 ("no trend in xi" of the twins) is not met at the deepest distance of every condition,
   p = 1/2 included.** The twins keep their density but nucleate droplets, and xi and chi from S(k)
   rise by 50 to 180% (Section 2 below). The plan says no log reports xi of the twins; now one does,
   and the result is not clean.
3. **H1: the quoted fit (B = 4.64e-4, chi2 86 for 66, free end point 9e-6 above the droplets) uses
   radius threshold 300, which is below the critical radius for q >= 0.04588.** With threshold 500:
   B = 4.38(9)e-4, chi2 54.7 for 61, and the free end point is 0.045940(5), on the reversal. B is
   known to 4.3 to 4.9e-4, not to 2%.
4. **H1 out of sample: "9 against 4 to 5" compares a threshold-500 count with the November fit.**
   A fit and a count at the same threshold predict 6 to 8 and see 9 (p about 0.4). The November
   prediction (4.2, made before the runs) stands as the honest prior test: Poisson p = 0.03.
5. **The inverse-square form is not excluded by the out-of-sample counts** (it predicts 5 to 10
   droplets at 0.04590 with a free end point; 9 seen). Only its end point excludes it (0.04597 to
   0.04598, 3e-5 to 4e-5 above the reversal). The power law is excluded out of sample (p < 0.001).
6. **Count at q = 0.04589**: the campaign notes say 42 droplets above radius 500 in 12 runs. The
   summary file gives 48 (largest number seen per run, summed) or 43 (at the end). 42 is not
   reproduced.
7. **Second rule at the reversal**: 5 of 40 droplets count as grown at eta = 0.01285 (3 of 16 at
   R = 1600, 2 of 8 at 3000), and 0.01285 is 1e-6 *above* the pooled reversal 0.0128490. "At the
   reversal and above no droplet grows" is false for this rule as counted.
8. **p = 0.9, state at q = 0.01200**: passes the 2% density test but has chi = 25,000(13,000),
   xi = 287(76) and a Binder cumulant of -0.53. It is decaying. The p = 0.9 band zero interpolates
   between this value and 0.01202, so it is the least reliable of the three band zeros, and its
   2.4 sigma distance from the droplets (plan, issue 7) should not be read as a failure of rule 4.
9. **Per-q critical radii**: the plan quotes R_c (q* - q) = 0.0189, 0.0190, 0.0196, 0.0191. With the
   same cut as the pooled fit (mean radius >= 200) the per-q fits give 0.0193, 0.0194, 0.0196,
   0.0191. The statement "constant to 2 to 3%" holds either way; the first two values move by 2%
   with the cut.
10. **xi at the reversal, r = 3/4**: the plan's "106 to 131" mixes sizes and values of q. At
    q = 0.04350: 103(5) on 8192^2 and 102.6(2.0) on 16384^2. At 0.04349: 130(12). Twin at 0.043495:
    113(6) early, 109(3) late. At the reversal 0.043493 to 0.043494, about 115(10).

Nothing else in Sections 0 and 2 of the plan failed to reproduce.

## 1. Growth law (task 1)

p = 1/2, r = 1, data sets (R_c at q = 0.04588, 0.04590, 0.04592, 0.04593):

| data | droplets / lattices | s | q* | D | R_c |
|---|---|---|---|---|---|
| H2 droplets | 388 / 388 | 8.05 [7.87, 8.24] | 0.0459406 [0.0459401, 0.0459410] | 0.151 [0.145, 0.157] | 310, 463, 913, 1776 |
| old droplets alone | 259 / 41 | 7.40 [7.03, 7.96] | 0.0459387 [0.0459377, 0.0459399] | 0.127 [0.121, 0.136] | 292, 443, 918, 1973 |
| old droplets + 24 bands (manuscript) | 259 / 41 | 7.42 [7.19, 7.70] | 0.0459395 [0.0459386, 0.0459406] | 0.132 [0.126, 0.139] | 298, 449, 910, 1865 |
| H2 droplets + old bands | 388 / 388 | 7.91 [7.77, 8.07] | 0.0459407 [0.0459402, 0.0459411] | 0.149 [0.144, 0.155] | 311, 465, 914, 1772 |
| all droplets, no bands | 647 / 429 | 7.76 [7.58, 7.96] | 0.0459399 [0.0459394, 0.0459404] | 0.139 [0.135, 0.145] | 300, 450, 903, 1818 |
| all droplets + bands | 647 / 429 | 7.71 [7.56, 7.87] | 0.0459400 [0.0459396, 0.0459405] | 0.140 [0.135, 0.145] | 302, 452, 904, 1805 |
| bands alone (24; 14 within 3e-5) | | 7.51(26); 7.83(75) | 0.0459417(12); 0.0459418(15) | | |

Cuts of H2 (three free parameters; then D with q* held at 0.0459406; then with q* and s = 8.05 held):

| cut | n | s | q* | D | D, q* fixed | D, q* and s fixed |
|---|---|---|---|---|---|---|
| R < 600 | 142 | 8.21 | 0.0459546 | 0.202 | 0.162 [0.151, 0.173] | 0.155 [0.150, 0.159] |
| R >= 600 | 246 | 7.96 | 0.0459400 | 0.141 | 0.148 [0.143, 0.153] | 0.149 [0.145, 0.153] |
| R >= 400 | 306 | 7.94 | 0.0459399 | 0.138 | 0.146 [0.142, 0.150] | 0.147 [0.144, 0.151] |
| q <= 0.04593 | 340 | 8.96 | 0.0459399 | 0.168 | 0.169 [0.161, 0.176] | 0.152 [0.149, 0.156] |
| q >= 0.04594 | 48 | 7.28 | 0.0459393 | 0.138 | 0.153 [0.140, 0.165] | 0.143 [0.134, 0.152] |

With q* fixed and s free, s is 8.77 [8.42, 9.09] below the reversal and 7.43 [7.04, 7.82] above.
That 15% difference of the slope on the two sides stands at about 2.5 sigma and belongs in the
systematic range of s (7.3 to 9.0).

All four conditions (pooled fit of absorbing droplets; active patches fitted alone):

| | p = 1/2, r = 1 | p = 0.9 | second rule | second rule without 0.012835 | r = 3/4 |
|---|---|---|---|---|---|
| droplets / lattices | 388 / 388 | 524 / 166 | 588 / 191 | 398 / 136 | **579 / 178** |
| s | 8.05 [7.87, 8.24] | 16.66 [15.85, 17.68] | 11.91 [11.61, 12.21] | 11.22 [10.87, 11.58] | 8.21 [7.99, 8.44] |
| g* | 0.0459406 [401, 410] | 0.0120209 [203, 215] | 0.0128490 [487, 493] | 0.0128493 [490, 496] | 0.0434938 [933, 943] |
| D | 0.151 [0.145, 0.157] | 0.217 [0.209, 0.224] | 0.066 [0.061, 0.070] | 0.072 [0.067, 0.077] | 0.113 [0.110, 0.117] |
| D / s | 0.01879 | 0.01299 | 0.00551 | 0.00642 | 0.01381 |
| R_c below the reversal | 310, 463, 913, 1776 | 724, 1004, 1636 | 394, 613, 1381 | 688, 1481 | 734, 1000, 1568 |
| active patches: n | 207 | 203 | 154 | | 143 |
| active: s | 8.05 [7.69, 8.38] | 17.92 [16.39, 19.30] | 11.00 [10.13, 11.84] | | 8.70 [7.45, 9.89] |
| active: g* | 0.0459370 [349, 390] | 0.0120196 [180, 210] | 0.0128464 [450, 477] | | 0.0434903 [869, 931] |
| active: D | 0.189 [0.180, 0.198] | 0.278 [0.263, 0.294] | 0.115 [0.105, 0.125] | | 0.177 [0.167, 0.187] |
| g*(active) - g*(absorbing) | -3.6e-6 (1.7 sigma) | -1.4e-6 (0.8) | -2.6e-6 (1.8) | | -3.5e-6 (1.1) |

- The last r = 3/4 run changes nothing: s 8.2109 to 8.2108, g* and D unchanged to seven digits.
- The difference of the two reversal points has the same sign in all four conditions but is not
  resolved in any single one. "1e-6 to 4e-6 lower" is right; "a systematic error" is an
  interpretation, at about 2.7 sigma combined.
- Old active patches alone (84 droplets on 7 lattices) give g* = 0.04591 and are not usable alone.

Per value of g: per-q fit y = a R - D, and R_50, the seeded radius at which half of the droplets
count as grown (logistic fit to the counts, new in this analysis; it uses no rate and no law):

| condition | g | a (1e-4) | D | D / a | (D / a)(g* - g) | R_50 [68%] | R_50 (g* - g) |
|---|---|---|---|---|---|---|---|
| p = 1/2 | 0.04588 | 5.39(40) | 0.172(20) | 319 | 0.0193 | 313 [298, 328] | 0.0189 |
| | 0.04590 | 4.02(20) | 0.193(13) | 479 | 0.0194 | 484 [465, 504] | 0.0196 |
| | 0.04592 | 1.60(12) | 0.152(13) | 950 | 0.0196 | 914 [865, 964] | 0.0188 |
| | 0.04593 | 0.83(6) | 0.149(14) | 1805 | 0.0191 | 1866 [1766, 1972] | 0.0197 |
| | 0.04594 | -0.04(13) | 0.141(30) | | | | |
| | 0.04596 | -1.52(10) | 0.135(21) | | | | |
| p = 0.9 | 0.012003 | 3.25(22) | 0.225(20) | 693 | 0.0124 | 803 [770, 838] | 0.0144 |
| | 0.012008 | 2.17(17) | 0.217(18) | 999 | 0.0129 | 1107 [1053, 1170] | 0.0143 |
| | 0.012013 | 1.33(8) | 0.229(12) | 1717 | 0.0136 | 1714 [1638, 1801] | 0.0136 |
| | 0.01202 | -0.12(18) | 0.194(28) | | | | |
| | 0.01203 | -1.13(23) | 0.246(34) | | | | |
| second rule | 0.012835 (fails the twin control) | 1.75(9) | 0.063(9) | 362 | 0.0051 | 433 [412, 454] | 0.0061 |
| | 0.012840 | 1.04(5) | 0.071(7) | 683 | 0.0061 | 727 [688, 764] | 0.0065 |
| | 0.012845 | 0.50(3) | 0.076(8) | 1526 | 0.0061 | 1465 [1373, 1563] | 0.0059 |
| | 0.01285 | -0.02(14) | 0.077(23) | | | | |
| | 0.01286 | -1.27(11) | 0.062(16) | | | | |
| r = 3/4 | 0.043475 | 1.59(9) | 0.119(10) | 751 | 0.0141 | 773 [738, 813] | 0.0145 |
| | 0.043480 | 1.19(7) | 0.120(7) | 1013 | 0.0140 | 1119 [1072, 1170] | 0.0154 |
| | 0.043485 | 0.70(5) | 0.107(8) | 1529 | 0.0135 | 1648 [1540, 1776] | 0.0145 |
| | 0.043495 | -0.24(8) | 0.097(12) | | | | |
| | 0.04351 | -1.33(10) | 0.111(13) | | | | |

- p = 1/2: both products are constant to 3 to 4% over a factor of six in radius. This is the
  statement to lead with, and the counts confirm it without any fit of a rate.
- New conditions: the products are constant to 6 to 10% over a factor of two in radius. The radii
  from the counts lie 0 to 16% above those from the rates (p = 0.9 at 0.012003: 803 against 693).
  Quote a 10 to 15% systematic uncertainty for the critical radii at the new conditions.
- The per-q D at p = 1/2 runs from 0.149 to 0.193. D is not constant to better than 25% in per-q
  fits; only the ratio D / a is.

Active patches, radius at which half grow against the prediction of the absorbing law with no
further parameter, D / [s (g - g*)]:

| condition | g | R_50 [68%] | absorbing law | ratio |
|---|---|---|---|---|
| p = 1/2 | 0.04596 | 954 [896, 1018] | 967 | 0.99 |
| | 0.04598 | 476 [452, 503] | 477 | 1.00 |
| | 0.04600 | 350 [334, 366] | 316 | 1.11 |
| p = 0.9 | 0.01203 | 1377 [1277, 1488] | 1435 | 0.96 |
| | 0.01204 | 776 [729, 826] | 682 | 1.14 |
| second rule | 0.01286 | 614 [527, 671] | 501 | 1.23 |
| | 0.01287 | 451 [434, 468] | 263 | 1.71 |
| r = 3/4 | 0.04351 | 968 [909, 1035] | 853 | 1.13 |
| | 0.04352 | 638 [593, 693] | 527 | 1.21 |

This is the cleanest form of the mirror test and I recommend it for the text: at p = 1/2 and
p = 0.9 the threshold of large patches (radius near 1000 and above) is predicted to 1 to 4%; small
patches and the other two conditions need a larger radius, by 11 to 23%, and by 71% for the second
rule at 0.01287.

Droplets counted as grown at the reversal or above: p = 1/2 1 of 24 at 0.04594 (R = 3600) and 0 of
24 at 0.04596; p = 0.9 0 of 40 at 0.01202 and 0 of 36 at 0.01203; second rule 5 of 40 at 0.01285 and
0 of 40 at 0.01286; r = 3/4 0 of 40 at 0.043495 and 0 of 40 at 0.04351.

## 2. Twins: xi and chi (task 2)

Four lattices per value. "Early" is 5 to 35% of the run, "late" 70 to 100%. The last column is the
radius of the largest absorbed region in each lattice at the end (32-site blocks); in a stationary
state at the reversal this measure already gives 150 to 250.

| condition | g | density change | xi early | xi late | change of xi | chi early to late | largest absorbed region |
|---|---|---|---|---|---|---|---|
| p = 0.9 | 0.012003 | +0.02% | 155(19) | 127(6) | -15(10)% | 8500 to 7600 | 250, 388, 274, 165 |
| | 0.012008 | -0.26% | 152(36) | 217(45) | +52(33)% | 7800 to 11000 | 549, 308, 336, 551 |
| | 0.012013 | -0.06% | 112(3) | 122(6) | +9(8)% | 5950 to 6320 | 341, 141, 313, 329 |
| | 0.01202 | +0.03% | 105(4) | 104(3) | -1(4)% | 5320 to 5210 | 172 to 194 |
| | 0.01203 | 0.00% | 92(2) | 92(3) | 0(3)% | 4390 to 4350 | 130 to 176 |
| second rule | 0.012835 | -2.57% | 175(17) | 316(13) | +84(11)% | 12800 to 36100 | 476, 698, 890, 715 |
| | 0.012840 | -0.42% | 145(9) | 172(16) | +19(9)% | 9400 to 11400 | 347, 325, 430, 372 |
| | 0.012845 | -0.27% | 126(7) | 143(6) | +14(4)% | 7250 to 8430 | 310, 375, 548, 344 |
| | 0.01285 | -0.19% | 105(5) | 116(5) | +11(6)% | 5540 to 6140 | 232, 240, 343, 212 |
| | 0.01286 | +0.07% | 86(1) | 87(2) | 0(3)% | 4110 to 4130 | 140 to 225 |
| r = 3/4 | 0.043475 | -0.35% | 165(8) | 280(51) | +73(35)% | 10400 to 17100 | 501, 552, 570, 377 |
| | 0.043480 | -0.22% | 137(4) | 165(13) | +22(13)% | 8000 to 9500 | 362, 352, 327, 474 |
| | 0.043485 | +0.09% | 136(6) | 141(24) | +4(18)% | 7700 to 7600 | 223, 470, 401, 235 |
| | 0.043495 | -0.09% | 113(6) | 109(3) | -3(7)% | 5860 to 5770 | 180 to 300 |
| | 0.04351 | +0.02% | 96(1) | 93(2) | -3(3)% | 4500 | 154 to 211 |
| p = 1/2 | 0.04588 | -0.87% | 85(13) | 175(32) | +110(34)% | 2400 to 6400 | 366, 362, 454, 198 |
| | 0.04590 | -0.22% | 76(7) | 128(54) | +59(54)% | 2000 to 3900 | 123, 192, 100, 424 |
| | 0.04592 | -0.05% | 60(1) | 62(4) | +4(7)% | 1475 to 1530 | 140 to 260 |
| | 0.04593 | -0.01% | 56.5(8) | 55.8(4) | -1(2)% | 1375 to 1360 | 150 to 189 |

Reading:
- The rise of xi goes with the appearance of absorbed regions of radius 350 to 900, that is with
  nucleation in the twin, not with a drift of the bulk. At p = 1/2, q = 0.04590 three lattices keep
  xi near 75 and one, with a region of radius 424, has 290.
- The density is a weak control: it changes by less than 1% where chi more than doubles.
- Against rule 2 as written: one distance per condition is clean at p = 0.9 (0.012013) and r = 3/4
  (0.043485); two at p = 1/2 (0.04592, 0.04593); none for the second rule, where xi and chi rise by
  11 to 16% even at 0.012845 and at the reversal (the source states at eta = 0.01285 were not fully
  relaxed, or the reversal state itself drifts).
- At p = 0.9, q = 0.012003 there is no trend, but xi starts at 155 against 105 at the reversal, and
  the run is the shortest (2e6 steps).
- The droplet law does not show the damage: R_c (g* - g) is the same at the clean and the unclean
  distances (Section 1). The honest sentence is that the seeded droplets at the deepest distance of
  each condition grow in a phase that is itself nucleating on the time scale of the run.

## 3. Flat-front zeros with all bands (task 3)

16 bands per value on 8 source states (two bands per state, resampled together). A value enters
only if no band has closed and the bulk density of the reference strip changes by less than 1%.

| condition | admitted values, speed (1e-4 per step) | zero | slope per step |
|---|---|---|---|
| p = 0.9, t_min 5e5 | 0.01200: +3.05(23); 0.01202: -0.25(14) | 0.0120185 [0.0120178, 0.0120193] | 16.5(1.3) |
| p = 0.9, t_min 1e6 | +3.04(34); -0.10(11) | 0.0120194 [0.0120188, 0.0120200] | 15.7(1.8) |
| second rule, t_min 5e5 | 0.01285: -0.13(11); 0.01287: -2.32(9) | 0.0128488 [0.0128478, 0.0128498] | 11.0(7) |
| second rule, t_min 1e6 | -0.14(12); -2.42(12) | 0.0128488 [0.0128477, 0.0128498] | 11.4(9) |
| r = 3/4, t_min 1.33e6 | 0.04348: +1.04(9); 0.04349: +0.14(8); 0.04350: -0.50(12) | 0.0434926 [0.0434920, 0.0434934] | 7.9(7) |
| r = 3/4, t_min 2.0e6 | +0.97(10); +0.19(8); -0.57(12) | 0.0434925 [0.0434919, 0.0434933] | 7.7(8) |
| r = 3/4, t_min 2.67e6 | +0.92(11); +0.25(9); -0.58(13) | 0.0434928 [0.0434920, 0.0434937] | 7.4(8) |

- **r = 3/4: 0.0434926(8)**; all variants (t_min, two or three values) lie in 0.0434922 to 0.0434930.
  Quote 0.043493(1). The droplets give 0.0434938(5): 1.2e-6 apart, 1.3 combined sigma. Slope 7.4 to
  7.9 per step (9.9 to 10.5 per physical time) against 8.21 from the droplets.
- Second rule: 0.012849(1), an extrapolation by 1e-6 below the lowest admitted value. Droplets
  0.0128490(3).
- p = 0.9: 0.012019(1) with a t_min dependence of 0.9e-6, from two values 2e-5 apart, one of which
  (0.01200) is a decaying state (Section 4). Droplets 0.0120209(6): 2.4 sigma (t_min 5e5) or
  1.6 sigma (t_min 1e6).
- Speeds at values not admitted are not front speeds (the phase decays or the band closes).

## 4. Magnetization and droplets by state (task 4)

Bulk runs from random initial conditions, second half of each run, m = 2n - 1. U is the Binder
cumulant (0 disordered, 2/3 ordered).

| condition | g | L | runs | <m> (1e-4) | chi = L^2 <m^2> | U | chi (OZ) | xi (OZ) |
|---|---|---|---|---|---|---|---|---|
| p = 1/2 | 0.04590 (metastable) | 8192 | 16 | +7.0(4.1) | 2137(160) | -0.13 | 2030(45) | 76.8(2.1) |
| | 0.04592 | 8192 | 16 | +1.2(2.1) | 1441(48) | -0.05 | 1486(19) | 60.0(9) |
| | 0.04593 | 16384 | 16 | -0.8(1.2) | 1318(39) | -0.04 | 1360(14) | 55.6(7) |
| | 0.04594 | 8192 | 16 | -1.8(1.8) | 1228(43) | -0.02 | 1236(11) | 51.1(5) |
| | 0.04594 | 16384 | 8 | -0.3(9) | 1241(54) | +0.04 | 1242(7) | 51.5(3) |
| | 0.04596 | 8192 | 16 | -2.9(1.9) | 1101(32) | -0.04 | 1087(9) | 47.2(6) |
| p = 0.9 | 0.01200 (decaying) | 8192 | 8 | +32(56) | 25100(13100) | -0.53 | 24900(11300) | 287(76) |
| | 0.01202 | 8192 | 8 | +1.4(5.6) | 5459(358) | +0.03 | 5146(79) | 100.5(1.3) |
| | 0.01202 | 16384 | 8 | -1.2(1.8) | 4936(287) | +0.07 | 5214(34) | 103.3(9) |
| second rule | 0.01285 | 8192 | 8 | +3.2(7.7) | 4310(504) | +0.01 | 5714(158) | 106.7(2.6) |
| | 0.01285 | 16384 | 8 | +9.7(4.0) | 6289(409) | +0.09 | 5896(101) | 109.5(1.6) |
| r = 3/4 | 0.04348 (metastable) | 8192 | 8 | +9(12) | 7258(667) | +0.02 | 8099(364) | 141(7) |
| | 0.04349 | 8192 | 8 | -1.0(6.1) | 6579(1151) | -0.08 | 6996(561) | 130(12) |
| | 0.04350 | 8192 | 8 | -2.9(8.7) | 5196(542) | +0.07 | 5185(206) | 103.3(4.8) |
| | 0.04350 | 16384 | 8 | -4.0(6.1) | 5052(281) | +0.07 | 5177(79) | 102.6(2.0) |

- At the reversal the magnetization is zero within one to two standard errors, U is zero within
  noise, and chi and xi are the same on 8192^2 and 16384^2. The staggered magnetization times L is
  2 to 3 at both sizes (no sublattice order).
- One blemish: for the second rule at 0.01285 the susceptibility from the time series is 4310(504)
  on 8192^2 and 6289(409) on 16384^2, 3 sigma apart, with <m> = +9.7(4.0)e-4 on the larger size
  (2.4 sigma). The fits of S(k) agree (5714(158), 5896(101)). Eight runs each; use the S(k) values.
- Below the reversal chi stays finite where the phase is metastable (p = 1/2 at 0.04590: 2030(45)).

Nucleated absorbed regions of radius above 300 after a quench, by absorbing state (counted at the
snapshot with the most regions while the absorbed fraction is below 0.3):

| condition | runs | state 0 | state 1 | mixed | binomial p |
|---|---|---|---|---|---|
| p = 1/2 (H1, nine values of q) | 84 | 1077 | 1072 | 0 | 0.93 |
| p = 0.9 | 20 | 225 | 231 | 0 | 0.81 |
| second rule | 20 | 564 | 527 | 0 | 0.28 |
| r = 3/4 | 20 | 243 | 255 | 0 | 0.62 |

No value of g departs from equal numbers beyond chance (smallest p of 24: 0.04 at q = 0.04586).
Every region is purely of one state. Droplets of both absorbing states nucleate at equal rates in
the disordered phase, so there is no ordered active phase between it and the absorbing states.

Seeded droplets by state, below the reversal: grown / seeded 95/184 against 99/184 (p = 1/2), 83/304
against 90/296 (p = 0.9), 189/272 against 167/256 (second rule), 102/304 against 98/304 (r = 3/4);
Fisher p 0.31 to 0.80. D by state agrees within 1.4 sigma except at p = 0.9: 0.228 [0.222, 0.234]
against 0.205 [0.199, 0.212], 2.6 sigma, one of four comparisons. I take it as a fluctuation, and
it should be mentioned if a table by state is shown.

## 5. H1 (task 5)

Weighted fits of ln J (weights as `fit_rate.py`), runs with q <= 0.04589. "Scaled" errors are
multiplied by sqrt(chi2/dof) where that exceeds 1.

| threshold | form | end point | chi2 / dof | B (or exponent x) | c |
|---|---|---|---|---|---|
| 300 (68 rates) | exponential | 0.0459395 (manuscript) | 86.3 / 66 | 4.64(8)e-4 | -24.83(8) |
| | exponential | 0.0459406 (H2) | 84.9 / 66 | 4.76(8)e-4 | -24.76(8) |
| | exponential | 0.0459417 (bands) | 83.8 / 66 | 4.89(8)e-4 | -24.69(8) |
| | exponential | free: 0.045949 [0.045944, 0.045953] | 80.9 / 65 | 5.72e-4 | -24.26 |
| | inverse square | 0.0459406 | 263 / 66 | | |
| | inverse square | free: 0.045995 [0.045988, 0.046002] | 81.9 / 65 | | |
| | power law | 0.0459406 | 165 / 66 | x = 5.30(12) | |
| | power law | free: 0.045905 [0.045904, 0.045907] | 82.1 / 65 | x = 3.12 | |
| 500 (63 rates) | exponential | 0.0459395 | 54.7 / 61 | 4.27(9)e-4 | -25.45(10) |
| | **exponential** | **0.0459406 (H2)** | **54.7 / 61** | **4.38(9)e-4** | **-25.38(10)** |
| | exponential | 0.0459417 | 54.8 / 61 | 4.50(9)e-4 | -25.31(10) |
| | exponential | free: 0.045940 [0.045935, 0.045945] | 54.7 / 60 | 4.27e-4 | -25.44 |
| | inverse square | 0.0459406 | 110.6 / 61 | | |
| | inverse square | free: 0.045979 [0.045972, 0.045988] | 53.3 / 60 | | |
| | power law | 0.0459406 | 120.4 / 61 | x = 4.94(15) | |
| | power law | free: 0.045903 [0.045901, 0.045905] | 61.7 / 60 | x = 2.71 | |

Bootstrap over runs gives the same errors of B (for example [4.31, 4.46]e-4 for the bold row).

Recommendation: make threshold 500 the primary fit. The critical radius is 310 at q = 0.04588 and
371 at 0.04589, so threshold 300 counts regions that are not yet supercritical at the top of the
range, and it is the threshold-300 fit that has chi2 above its degrees of freedom and a free end
point off the reversal. Quote B = 4.4(1)e-4 (statistical) with a systematic range 4.3 to 4.9e-4
from the threshold and the reversal point, and c = -25.4(1) with the same caveat (c moves by 0.6
between thresholds).

Out of sample (regions above 500; expected = J L^2 T times runs, lower value with the 2.2e6 steps a
region needs to appear subtracted):

| fit to | form, end point | q = 0.04589 (48 seen, 12 runs) | q = 0.04590 (9 seen in 8 of 16 runs) |
|---|---|---|---|
| q <= 0.04588 | exponential, 0.0459406 | 40 to 51 | 6.1 to 7.8 (p = 0.38) |
| q <= 0.04588 | inverse square, 0.0459406 | 12 to 15 (p < 0.001) | 0.2 to 0.3 (p < 0.001) |
| q <= 0.04588 | power law, 0.0459406 | 107 to 137 (p < 0.001) | 51 to 65 (p < 0.001) |
| q <= 0.04588 | exponential, free (0.045931) | 29 to 37 (p = 0.04) | 2.5 to 3.2 (p = 0.005) |
| q <= 0.04588 | inverse square, free (0.045971) | 33 to 43 (p = 0.23) | 4.8 to 6.1 (p = 0.17) |
| q <= 0.04588 | power law, free (0.045894) | 10 to 12 (p < 0.001) | 0 |
| q <= 0.04589 | exponential, 0.0459406 | | 6.5 to 8.3 (p = 0.46) |
| q <= 0.04589 | inverse square, free (0.045979) | | 7.7 to 9.9 (p = 0.47) |
| q <= 0.04589 | power law, free (0.045903) | | 0.8 to 1.0 (p < 0.001) |
| November fit (12 runs, threshold 300), made before the runs | exponential, 0.0459395 | | 4.2 (p = 0.03) |

- With the end point at the reversal, only the exponential form survives, in sample and out of
  sample. That is the supportable sentence.
- With a free end point the inverse-square form fits and predicts as well as the exponential form.
  It is excluded only because its end point lies 3e-5 to 4e-5 above a reversal known to 1e-6 to
  4e-6. The free-end-point exponential fit is unstable (0.045931 without q = 0.04589, 0.045940 with).
- At q = 0.04590 the critical radius is 463, so "regions above 500" are marginal there: 7 remain at
  the end and 5 runs hold a region above radius 1000.

## 6. H3 (task 6)

Lifetimes recomputed per run (first time the bond density is below 0.14; runs start from random
initial conditions; every run decayed). CV is the coefficient of variation over runs.

| q | L | L / R_c | runs | mean lifetime | median | CV | mean / quench half-time |
|---|---|---|---|---|---|---|---|
| 0.04586 (R_c = 233) | 512 | 2.2 | 64 | 6.4(7)e6 | 5.7e6 | 0.87 | 1.95 |
| | 768 | 3.3 | 64 | 1.23(12)e7 | 1.02e7 | 0.79 | 3.76 |
| | 1024 | 4.4 | 64 | 9.2(1.2)e6 | 6.8e6 | 1.01 | 2.80 |
| | 1536 | 6.6 | 32 | 7.0(7)e6 | 6.1e6 | 0.60 | 2.12 |
| | 2048 | 8.8 | 32 | 4.7(5)e6 | 3.8e6 | 0.57 | 1.44 |
| | 4096 | 17.6 | 32 | 3.21(15)e6 | 3.0e6 | 0.27 | 0.98 |
| 0.04588 (R_c = 310) | 512 | 1.7 | 64 | 1.13(14)e7 | 7.7e6 | 0.99 | 1.41 |
| | 768 | 2.5 | 32 | 4.0(7)e7 | 3.07e7 | 0.93 | 5.05 |
| | 1024 | 3.3 | 32 | 6.0(1.2)e7 | 3.07e7 | 1.08 | 7.53 |
| | 1536 | 5.0 | 32 | 3.3(5)e7 | 2.14e7 | 0.93 | 4.10 |
| | 2048 | 6.6 | 32 | 2.2(4)e7 | 1.29e7 | 1.08 | 2.71 |
| | 4096 | 13.2 | 32 | 9.3(7)e6 | 8.4e6 | 0.42 | 1.16 |

Quench half-times on 16384^2: 3.28(5)e6 steps at q = 0.04586 and 8.0(2)e6 at 0.04588 (8 runs each).

- Maximum (parabola in ln L through three sizes): L = 776 [750, 817] = 3.33 [3.21, 3.50] R_c at
  0.04586, and L = 1048 [989, 1092] = 3.38 [3.19, 3.52] R_c at 0.04588. The plan's "about 3.3 R_c"
  is confirmed, but the sizes are spaced by factors 1.33 to 1.5, so write "between 2.2 and 5.0 R_c,
  near 3.3 at both values".
- At q = 0.04588 the means at 768 and 1024 differ by 1.4 sigma and the medians are equal. The
  maximum is "at 768 to 1024". The fall from the maximum to L = 4096 is a factor 6.5 and beyond doubt.
- Large-L level: the mean lifetime at L = 4096 equals the quench half-time at 0.04586 (ratio 0.98)
  and is 16% above it at 0.04588, still falling. The two start from different states (random
  against a stationary state at 0.04596), which matters at the few-percent level only.
- New and worth one clause: the coefficient of variation falls from about 1 (one rare event) to
  0.27 and 0.42 at L = 4096 (many droplets).
- As the plan says, drop tau L^2 = 1 / J.

## 7. Framing checks (task 7)

D per unit of physical time with g* and s held at the pooled values of the absorbing droplets:

| | absorbing, all R | absorbing, R < 600 | absorbing, R >= 600 | active, all R | active, R < 600 | active, R >= 600 |
|---|---|---|---|---|---|---|
| p = 1/2, r = 1 | 0.151 [0.148, 0.154] | 0.155 [0.150, 0.159] | 0.149 [0.146, 0.153] | 0.169 [0.165, 0.173] | 0.184 [0.179, 0.189] | 0.155 [0.149, 0.161] |
| r = 3/4 | 0.151 [0.148, 0.154] | 0.156 [0.152, 0.160] | 0.148 [0.144, 0.153] | 0.199 [0.193, 0.205] | 0.217 [0.208, 0.226] | 0.180 [0.171, 0.187] |
| p = 0.9 | 0.217 [0.212, 0.221] | 0.224 [0.217, 0.230] | 0.213 [0.207, 0.219] | 0.228 [0.220, 0.238] | 0.286 [0.275, 0.298] | 0.205 [0.193, 0.217] |
| second rule | 0.066 [0.063, 0.068] | 0.078 [0.075, 0.082] | 0.062 [0.060, 0.065] | 0.099 [0.096, 0.103] | 0.120 [0.114, 0.127] | 0.095 [0.091, 0.099] |

This is the table of Section 0 of the plan, reproduced to 0.001. Slopes per physical time: 8.05,
10.95, 16.66, 11.91. Caveat a referee can raise: these are one-parameter fits. With g* fixed and s
free, the active patches at R >= 600 give D = 0.133 [0.116, 0.147] at s = 7.33 (p = 1/2) and
0.218 [0.195, 0.242] (p = 0.9), which is consistent but twice as wide.

Rough rate laws (B from ln J = c - B / (g* - g), error scaled by sqrt(chi2/dof); range of B for g*
moved by 3e-6 either way; noise = pi D^2 / (B s) per physical time):

| condition | threshold | rates | chi2 / dof | B (1e-4) | B for g* -3e-6, +3e-6 | implied noise |
|---|---|---|---|---|---|---|
| p = 1/2 | 300 | 68 | 85 / 66 | 4.76(8) | 4.42, 5.11 | 18.7 [17.5, 20.2] |
| | 500 | 62 | 50 / 60 | 4.35(9) | 4.04, 4.68 | 20.5 [19.1, 22.1] |
| r = 3/4 | 300 | 20 | 30 / 18 | 1.45(8) | 1.21, 1.70 | 45 [39, 54] |
| | 500 | 17 | 9.5 / 15 | 1.50(12) | 1.28, 1.73 | 44 [38, 51] |
| | 800 | 13 | 16 / 11 | 1.59(30) | 1.40, 1.79 | 41 [37, 47] |
| p = 0.9 | 300 | 18 | 20 / 16 | 1.52(8) | 1.27, 1.78 | 58 [50, 70] |
| | 500 | 16 | 9.9 / 14 | 1.61(12) | 1.39, 1.85 | 55 [48, 64] |
| | 800 | 14 | 11 / 12 | 1.29(18) | 1.11, 1.48 | 68 [60, 79] |
| second rule | 300 | 20 | 28 / 18 | 0.85(3) | 0.68, 1.03 | 13 [11, 17] |
| | 500 | 20 | 9.7 / 18 | 0.77(4) | 0.62, 0.94 | 15 [12, 18] |
| | 800 | 15 | 4.5 / 13 | 0.65(7) | 0.51, 0.80 | 18 [14, 22] |

- At the three new conditions the critical radius at the shallowest quench is 575 (r = 3/4), 620
  (p = 0.9) and 290 (second rule), so thresholds 300 and 500 are below it for r = 3/4 and p = 0.9.
  Only threshold 800 counts supercritical regions everywhere, and it has the largest errors. Treat
  B at the new conditions as known to 20 to 30%, and the barriers there are only 1.3 to 7.
- The drop of B from r = 1 to r = 3/4 is a factor 2.9 to 3.3 at thresholds 300 and 500. That statement
  survives; a noise value at the new conditions is not worth quoting to better than 25%.

## 8. Issue 13: droplet separations

At p = 1/2 (H2) every lattice holds one droplet. At the new conditions the smallest gap between
seeded edges is 4992 sites, 43 to 48 correlation lengths (four discs of radius 1600 on 16384^2).

## 9. Front-noise validation run (Section 0 of the plan)

Finished on 2026-12-07 (`campaign/ripple/README.md`); nothing is running on the workstation.
Against the criteria fixed before the result was read:

| | criterion | r = 1 | r = 3/4 |
|---|---|---|---|
| D from ripples (physical time) | within 15% of 0.151 | 0.149(15): passes | 0.104(30), two sets 0.084 and 0.162: fails (31% low, error 30%) |
| noise | within a factor 1.5 of 19 to 20, and of 44 to 45 | 13.6(8) early growth, 17 to 20 static: passes | 27(8) early growth: fails (factor 1.65); 25 to 31 static with the droplet D: at the limit (1.45 to 1.8) |
| B predicted against measured | | 4.9 to 5.0e-4 against 4.3 to 4.9e-4 | 1.6 to 2.3e-4 against 1.4 to 1.6e-4 |

Verdict: passed at r = 1, not passed at r = 3/4. By the plan's own rule the subsection on front
noise does not enter the paper as a test at r = 3/4; the theory is cited for the form, and the r = 1
agreement (10%) can be reported as one data point. The robust result at r = 3/4 is that the free
fronts are about 1.9 times rougher at the same wave number.

Decision 9 made the r = 1/2 and r = 1/4 runs conditional on a pass. I did not launch them. The
estimator lost its precision already at r = 3/4 (xi about 115, fronts wandering by 300 sites); at
r = 1/2 and 1/4 (xi 216 and 320) the 31-hour design would not return a usable D.

## Not done

- Sensitivity of the growth criterion (issue 12: radius definition, t_min, block size) for the new
  series. R_50 from the counts and the per-q fits bound it at 10 to 15% for the critical radii.
- Figures. The JSON files hold everything the listed figures need (counts, R_50, per-q fits, rates).

## Addendum of 2026-12-08 (written during the rewrite of the manuscript)

1. **p = 0.9: one run was missing from the reduction.** `../lad_p09_summary.json` (2026-12-05) lacks
   `lad_p09_g0.01203_R1600_s2` (four droplets; cut at a time limit, resubmitted as job 25770970,
   complete on disk). `lad_p09_summary_full.json` is the same reduction (`analyze_drop.py` unchanged,
   t_min 3e5) with all 192 runs, and `s8_common.py` now uses it. `s8_1`, `s8_4` and `s8_7` were run
   again; the earlier outputs are kept as `*.before_p09_full.*`. Changes at p = 0.9: 528 droplets on
   167 lattices (was 524 / 166); s = 16.48 [15.72, 17.49] (was 16.66); g* = 0.0120210
   [0.0120204, 0.0120216] (was 0.0120209); D = 0.215 [0.208, 0.224] (was 0.217); D / s = 0.01307;
   critical radii 726, 1004, 1631; 0 of 40 droplets grown at q = 0.01203 (was 0 of 36); active
   patches against the absorbing law: 1377 / 1455 = 0.95 and 776 / 689 = 1.13 (were 0.96 and 1.14);
   per-q fit at 0.01203: a = -1.11(22)e-4, D = 0.242(33); D with g* and s fixed: absorbing 0.215,
   0.224 (R < 600), 0.211 (R >= 600); active 0.224, 0.285, 0.199; by state 0.227 against 0.204
   (2.7 sigma). Everything else in this file is unchanged. All changes are inside the quoted
   intervals. The manuscript uses the new values.
2. **Issue 12, sensitivity of the growth criterion** (`s8_9_sensitivity.py`, `.log`, `.json`; cache
   `s8_9_series.npz`): the radius of every absorbing droplet (992 runs) was recomputed from the
   block maps with `analyze_drop.radii`, also with doubled blocks, and the counts repeated under
   seven variants (t_min doubled and halved, positive fitted rate, final radius above the seeded
   radius, run cut at 3/4, connected absorbed region, doubled blocks). The base criterion
   reproduces the R_50 of Section 1 exactly. Largest change of R_50: 6% (p = 1/2), 10% (p = 0.9),
   12% (second rule; 15% at eta = 0.012835), 7% (r = 3/4). Fit parameters change by at most 2%
   (p = 1/2) and 6% (second rule, run cut at 3/4: s 11.43, D 0.062); g* moves by at most 7e-7.
   Droplets counted as grown at eta = 0.01285: 2 to 7 of 40 depending on the variant.
3. **Reversal point from the counts alone** (`s8_10_r50_line.py`): a weighted straight line through
   1 / R_50 against g vanishes at 0.0459403(8) (p = 1/2), 0.0120219(11) (p = 0.9), 0.0128493(5)
   (second rule), 0.0434938(15) (r = 3/4), within 1e-6 of the values from the rates. It uses no
   growth rate. For the active patches (two or three values each) the same line gives 0.0459371(28),
   0.0120171(29), 0.012832(13), 0.0434907(57).
