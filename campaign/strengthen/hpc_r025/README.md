# Large-lattice series at update probability r = 1/4 (cluster, GPU backend)

Prepared 2026-11-16 on the workstation; pushed to the cluster and submitted the same night
(record in "Submission record" at the end).

## Question

The workstation series (`lazy11`, `lazy13`, `lazy14`; L = 1024 and 2048, physical time 7.5e5) give
the front reversal q*(1/4) = 0.03971(1) and a separation between the extrapolated divergence of the
susceptibility and the reversal of about 0.05%, which is not resolved. This series asks what the
active phase does at the reversal on lattices that are large compared with its correlation length:

| | discontinuous, small separation | continuous |
|---|---|---|
| density at q >= q* | stationary (`late/early` near 1, `slope` near 0) | decays, 1/rho linear in ln t (`late/early` about 0.73 for rho ~ 1/ln t over these times) |
| correlation length | finite, same at L = 4096, 8192, 16384 | grows with time, limited by L |
| second moment at block size b | converged for b << L (`ratio` near 1) | still growing with b |
| below q* | plateau, then decay with lifetimes independent of L | no plateau |

The columns in quotes are those of `reduce.py`.

## Runs (`make_manifest.py` -> `manifest.tsv`, 119 tasks)

p = alpha = 1/2, flip probability r w(j), random initial condition of density 1/2, torus L x L.
Output every physical time 3000 (and 20 log-spaced times per decade), a snapshot every physical
time 1e5, seeds fixed by the manifest.

| family | r | L | q | runs | physical time | steps |
|---|---|---|---|---|---|---|
| `pilot` | 1/4 | 4096, 8192, 16384 | 0.03976 | 1 | 6e4 | 2.4e5 |
| `r025_L4096` | 1/4 | 4096 | 0.03960, 0.03964, 0.03968, 0.03970, 0.03972, 0.03974, 0.03976, 0.03980, 0.03984, 0.03992 | 4 | 3e6 | 1.2e7 |
| `r025_L8192` | 1/4 | 8192 | the same ten | 4 | 3e6 | 1.2e7 |
| `r025_L16384` | 1/4 | 16384 | 0.03968, 0.03972, 0.03976 | 4 | 3e6 | 1.2e7 |
| `xi_r` (optional) | 1, 3/4, 1/2 | 8192 | reversal and 0.1% above: 0.04594, 0.04598; 0.04350, 0.04354; 0.04138, 0.04142 | 4 | 1.5e6 | 1.5e6, 2e6, 3e6 |

The physical time is four times that of the workstation runs. `xi_r` measures the correlation
length at the reversal for the update probabilities at which the separation is resolved, with the
same reduction, so that it can be compared with r = 1/4.

Not included: a series at r = 1/8 (the reversal there is known only from the short runs, to
0.4%; it needs a front series first) and seed spreading (replica mode runs only on the CPU, and its
cost at this r has not been measured).

## Cost (estimates, to be replaced by the pilot's numbers)

From the throughput recorded for the H200 runs of 2026-11-03 (5e11 to 7e11 site updates per second
on large lattices), at 5e11:

| family | per run | runs | GPU-hours |
|---|---|---|---|
| `r025_L4096` | 0.11 h | 40 | 4.5 |
| `r025_L8192` | 0.45 h | 40 | 18 |
| `r025_L16384` | 1.8 h | 12 | 21.5 |
| `xi_r` | 0.04 to 0.11 h | 24 | 2 |

About 46 GPU-hours, plus the build and validation at the start of every job (not timed here) and
the output and snapshot transfers. Smaller lattices may not reach that throughput; several L = 4096
runs can share one GPU (`SLOTS`).

Storage in `RUNROOT`: about 1.5 GB at the end (one checkpoint per run of L^2/8 bytes, time series,
reduced correlations). While a run is in progress its snapshots take up to 30 L^2/8 bytes (1 GB at
L = 16384); they are reduced and deleted when the run ends (`KEEP_SNAP=1` keeps them: about 26 GB in all).

## Steps

On the workstation (asks for the cluster login):

    ./push.sh --dry-run        # lists what would be copied to torch:/scratch/mo2273/dn_r025/code
    ./push.sh

On the cluster, in `/scratch/mo2273/dn_r025/code`:

    ./preflight.sh             # no simulation; checks files, image, numpy, run directory, partition
    ./submit.sh pilot          # one job, 3 short runs: validation, throughput, storage
    # read RUNROOT/logs/r025_pilot_*.log: VALIDATION_PASSED, the "end ... cell_updates_per_s" lines
    ./submit.sh r025_L4096 1 4       # one job, four runs at a time
    ./submit.sh r025_L8192 4         # four jobs share the family
    ./submit.sh r025_L16384 4
    ./submit.sh xi_r 1               # optional

Resubmitting a family is always safe: complete runs are skipped, unfinished ones resume from their
checkpoint, and `./preflight.sh` prints how many runs of each family are complete. The default
time limit is six hours per job (`./submit.sh FAMILY WORKERS SLOTS TIME` changes it).

Back on the workstation:

    ./sync.sh                  # time series, reduced correlations, logs -> out/, logs/
    python3 reduce.py --fig fig_hpc_r025.png     # table, summary.json, figure

## What a job does (`gpu_worker.sbatch`)

1. Builds the CPU reference (`src/dnsim.c`, dnsim v1.5, the source of the CUDA backend) and the CUDA
   backend (`gpu/build.sh`, from `campaign/v2/hpc/gpu`) in node-local storage.
2. Runs the bit-for-bit CPU/GPU validation of the backend (`gpu/validate.py`) and `rulecheck.sh`,
   which compares both backends for the flip table of this series with the production options.
   The job stops if either fails.
3. Runs the tasks of its family (`runner.py`): each task is claimed in `RUNROOT/claims`, run in
   `RUNROOT/out`, and its snapshots are reduced by `reduce_snap.py` to `<name>.corr.npz`
   (correlation function along both axes, block second moments, structure factor at small k,
   staggered magnetizations). Three minutes before the time limit the runner stops the simulators;
   the next job resumes them.

Settings (account, partition, GPU type, image, directories) are in `config.sh`. They are those of
the jobs of 2026-11-03 and were not checked against the cluster when this was written.

## Checks done on the workstation

- dnsim v1.3 (workstation campaigns) and v1.5 give identical time series for the r = 1/4 flip table.
- `python3 make_manifest.py --test` writes the same families at L = 256 and 512; `runner.py` ran
  them with the CPU binary: two workers on one family, an interruption by the time budget and a
  resume, whose time series is identical to that of an uninterrupted run.
- `reduce_snap.py` agrees with a direct two-dimensional computation of C(l), the block moment and
  the staggered magnetizations on a 512 x 256 snapshot.
- `rulecheck.sh` passes for two CPU builds of v1.5; `reduce.py` runs on the test output.

Not tested on the workstation: the CUDA build and anything that needs Slurm (`gpu_worker.sbatch`,
`submit.sh`, `preflight.sh` were only checked for shell syntax). The pilot was that test and passed
(see "Submission record").

## Analysis conventions

As in the workstation series: the density is the interface density (column 3), times are physical
times r t, late-window averages are over the second half of a run, and a group of runs is quoted
only when all runs of the manifest are complete (`reduce.py` marks the others "partial").

## Submission record (2026-11-16)

- Code on the cluster: `/scratch/mo2273/dn_r025/code` (not in home: the home file-count quota was
  full); outputs in `/scratch/mo2273/dn_r025/{out,claims,logs}`. Scratch is flushed periodically:
  `./sync.sh` keeps the time series, reduced correlations and logs in `out/` and `logs/` here.
- Pilot, job 23318168: CPU/GPU validation and rule check passed; the snapshot files were empty
  because the pilot length (2.4e5 steps) was below the snapshot interval (4e5). Fixed in
  `make_manifest.py` (at least four snapshots per run; the production task lines did not change),
  pilot outputs deleted and rerun as job 23318995: `VALIDATION_PASSED`, `RULECHECK_PASSED`,
  4.93e11, 5.67e11 and 5.92e11 site updates per second at L = 4096, 8192 and 16384, reduction of
  four L = 16384 snapshots in 81 s, peak memory 1.33 GB.
- After the pilot the snapshot reduction in `runner.py` was made to run alongside the next
  simulation (retested on the workstation), then production was submitted at 01:12:
  `r025_L8192` 23319944_[1-4] (6 h), `r025_L16384` 23319945_[1-4] (8 h), `r025_L4096` 23319946_1
  (6 h), `xi_r` 23319947_1 (4 h); one simulation per GPU.
- All jobs completed (sacct): 116 production runs and 3 pilot runs, 39.8 GPU-hours and 159 allocated
  core-hours in all, 5.0e11 to 7.0e11 site updates per second. No run failed or was resubmitted.

## Results (2026-11-16)

`reduce.py` (time series, real-space correlations), `analyze_oz.py` (susceptibility chi and
second-moment correlation length xi from the structure factor, fits; `--export figure_export` writes
the tables used by `fig_large.py` of the manuscript; `oz_summary.json`).  Front reversal for
comparison: q*(1/4) = 0.039713(5) (`../lazy15/summary.json`).

- q = 0.03972: stationary to rt = 3e6 at all sizes; rho = 0.1705(15), 0.1699(10), 0.1704(5) and
  xi = 260(20), 320(40), 350(60) at L = 4096, 8192, 16384.  q = 0.03970: density decreases throughout
  (L = 4096, 8192).  q <= 0.03968: decay at all sizes.
- L = 8192, six stationary probabilities 0.03972 to 0.03992: 1/chi linear, zero at 0.039696 (A = 1.28,
  chi2 2.1/4); 1/xi^2 linear, zero at 0.039708 (chi2 2.5/4); both move by up to 4e-6 with the k range
  of the structure-factor fit (k xi < 0.5, 1, 2).  Free exponents: gamma = 0.91 [0.87, 0.97],
  nu = 0.60 [0.53, 0.71].  L = 4096: zeros at 0.039688(4) and 0.039698(4).
- Separation from the reversal: 0.04 to 0.06% (chi), 0.01 to 0.04% (xi), uncertainty about 0.02%:
  not resolved.
- `xi_r`, active phase at the reversal, L = 8192: xi = 51, 107, 216 and chi = 1.2e3, 5.3e3, 2.4e4 at
  r = 1, 3/4, 1/2 (q = 0.04594, 0.04350, 0.04138); xi = 320 at r = 1/4, q = 0.03972.
- Staggered magnetizations: at most 3.3 / L in all 3114 stored configurations (no sublattice order).
- The logarithmic density law 1/rho = a + b ln[1/(q - q_c)] fits the six stationary points at
  L = 8192 only for q_c near 0.03970 and depends on the range; it was not used in the manuscript.

