# Ripple test: curvature coefficient and front noise (2026-12-07, workstation RTX 5070)

Asked for by Matias (project chat, 2026-12-07 00:12 UTC: "go ahead and start the validation").
Purpose: measure the curvature coefficient D and the front noise Tg of the active/absorbing front
directly, and test the front-based nucleation theory of Lequin, Biroli and Scalliet
(arXiv:2608.05251): B = pi D^2 / (Tg s) for ln(rate) = c - B / (q* - q).  Pre-stated criteria
(reports/unified_direction_2026-12-06.md, Section 0): ripple D within 15% of the droplet value
(0.151 per unit physical time at r = 1 and r = 3/4); noise within a factor 1.5 of the value implied
by the measured B (19-20 at r = 1, 44-45 at r = 3/4, physical time).

Method (ripple.py, pooled.py): a band of an absorbing state is cut into a stationary active state
at q*; both edges carry A cos(2 pi x / lam).  The ripple mode decays at D k^2 (q*-independent).
The free modes of the edges start flat; early growth S = 2 Tg t gives Tg without D; saturated
modes give k^2 S = Tg / D (static capillary spectrum).  Edges from 16 x 16 block activity at half
the bulk level.  All times and coefficients below are per unit physical time (steps times r).

Runs (8 lattices each, 8192 wide):
- r = 1, q = 0.0459406: strips of the 5e6-step states of ../firstorder/drop/ckpt (q = 0.04594),
  8192 x 2048, band 768: lam 1024 (A 64 and A 32, 2e5 steps), lam 2048 (A 128, 7.2e5 steps).
- r = 3/4, q = 0.0434938: eight states prepared from random initial conditions (8192 x 2048,
  1.33e6 steps, bond density 0.233-0.240 at the end).  First design (run_r075.sh, band 768) failed:
  the band edges wander by up to 300 sites and the band thinned below the ripple amplitude (nan
  edges up to 10%).  Second design (run_r075b.sh): two states stacked to 8192 x 4096, band 1536:
  lam 2048 (A 128, 9.6e5 steps) and lam 4096 (A 256, 2.25e6 steps).
GPU time: about 5 min (r = 1), 12 min prep + 30 min (first r = 3/4 design), 50 min (second).

## Results

| | r = 1 | r = 3/4 (second design) |
|---|---|---|
| D from ripples, per set | 0.132 [0.113, 0.152] (lam 1024, A 64); 0.185 [0.159, 0.210] (lam 2048); 0.107 [0.063, 0.175] (lam 1024, A 32) | 0.084 [0.050, 0.121] (lam 2048); 0.162 [0.102, 0.222] (lam 4096) |
| D, weighted | 0.149 +- 0.015 | 0.104 +- 0.030 |
| D from droplets (campaign/final) | 0.151 | 0.151 |
| Tg from early growth (no D) | 13.6 +- 0.8 (14 modes) | 27 +- 8 (3 modes) |
| k^2 S = Tg / D, saturated modes | 115 to 130 at k < 0.008, 88 to 103 at k = 0.008-0.02 | 165 to 200 at k < 0.008, 186 to 215 at k = 0.008-0.02 |
| Tg = (Tg / D) x droplet D, long waves | about 17 to 20 | about 25 to 30 |
| B predicted, droplet D, static spectrum (k < 0.008) | 5.0e-4 | 2.3e-4 |
| B predicted, ripple D, static spectrum (k < 0.008) | 4.9e-4 | 1.6e-4 |
| B measured (quench rates) | 4.4e-4 to 4.8e-4 | 1.4e-4 to 1.5e-4 (rough, four runs per q) |

Against the criteria: r = 1 passes both (D 1% low; noise 14-17 against 19-20).  r = 3/4: D from the
ripples is too imprecise (30%) to pass the 15% test; the noise passes only with the droplet D
(about 31 against 44-45) and fails with the early-growth estimate (27, three modes).

Robust finding: at the same k the free fronts at r = 3/4 are about 1.9 times rougher than at r = 1
(k^2 S ratio 1.5 to 2.3 over k = 0.0045-0.02).  With D unchanged (droplets) and s up by 1.36, the
predicted drop of B from r = 1 to r = 3/4 is about 2.2; with the ripple D it is about 3.1; measured
3.1 to 3.4.

Caveats: the ripple D at r = 3/4 rests on 16 edges per set and two sets that differ by 1.7 sigma;
r = 3/4 early growth has only three modes (k xi <= 0.2 on 8192 columns); the static spectrum at
r = 3/4 uses k xi 0.5-2, outside the strict long-wavelength regime (it is flat in k there, as at r = 1).

Files: out/fit_*.json, out/pooled_r1.json, out/pooled_r075b.json, out/*.edges.npz (edge profiles),
out/*.txt (time series).  Snapshots were deleted after reduction; carved checkpoints are kept.
