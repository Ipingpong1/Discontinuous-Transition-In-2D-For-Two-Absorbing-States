# Videos of the model (2026-12-14)

Five videos of the rule of the short manuscript, Eq. (1) at p = alpha = 1/2 under parallel update,
made with the paper's simulators (dnsim v1.5, `../round2/dnsim`, and its CUDA backend in
`../firstorder/local/build`) and the flip table of `../firstorder/drop/run_drop.py`.

| File in `mp4/` | Content | Runs |
|---|---|---|
| `1_absorbing_droplets_below.mp4` | q = 0.04590: absorbing disks of radius 350 and 1000 cut into the stationary active phase | `drop_q0.04590_R350`, `_R1000` |
| `2_active_patches_above.mp4` | q = 0.04598: patches of the active phase of radius 350 and 1000 in an absorbing background | `patch_q0.04598_R350`, `_R1000` |
| `3_flat_fronts.mp4` | absorbing band 2000 wide cut into the active phase at q = 0.04590, 0.04594, 0.04598 | `band_q*` |
| `4_nucleation_after_quench.mp4` | stationary state of q = 0.04596 continued at q = 0.04584 | `quench_q0.04584` |
| `5_transition_single_sites.mp4` | 512^2 sites from random spins at q = 0.04500, 0.04594, 0.04700, single sites | `micro/` |

Videos 1 to 4: 8192^2 sites, sources are the stationary checkpoints in `../firstorder/drop/ckpt`
(5e6 steps from random spins at the q of the run; q = 0.04596 for the quench), 3e6, 2.5e6 and 4e6
steps, one frame per 5000 steps. Seeds 2026121401 to 2026121408 in `tasks.tsv`, fixed before the
runs. Every run made is shown; none was repeated or selected.

Rebuild: `python3 run.py tasks.tsv` (about 90 minutes on the RTX 5070; block maps of 8 x 8 sites
in `out/`, 4 GB, not in git), the three `dnsim` calls for `micro/` (seed 11, 300 steps with a
snapshot every step, then 120000 steps with one every 300), then `v_drop.py drop`,
`v_drop.py patch`, `v_band.py`, `v_quench.py`, `v_micro.py`.

Drawing: blocks of 16 x 16 sites without an unlike nearest-neighbour pair are light gray (state 0)
or black (state 1); the other blocks are coloured by the interface density averaged over 32 x 32
sites. Measured radii, widths and densities are defined in the docstrings of the scripts. Dashed
curves use s = 8.05, q* = 0.0459406, D = 0.151 of the paper without adjustment.

## What the single runs give, next to the paper

- Absorbing disk of radius 350 at q = 0.04590: healed after 3.6e5 steps; the growth law gives
  9.4e5. Disk of radius 1000: radius 1591 after 3e6 steps; the law gives 1624.
- Active patch of radius 350 at q = 0.04598: gone after 4.2e5 steps (law 9.0e5). Patch of radius
  1000: 1352 after 3e6 steps, not monotonic; the law gives 1592.
- Bands, front speed for t >= 5e5: 3.07e-4 (law 3.27e-4) at 0.04590, 0.49e-4 at 0.04594 (paper:
  0.15(28)e-4 from its bands), -2.98e-4 (law -3.17e-4) at 0.04598.
- Quench to 0.04584: half-density time 1.59e6 steps; density of the active phase outside the
  droplets 0.285 at the first frame after the quench, 0.272 to 0.276 between 5e5 and 1.5e6 steps,
  0.267 when 70% of the lattice is absorbed.
