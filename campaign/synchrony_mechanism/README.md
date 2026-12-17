# Synchrony and the physical mechanism

The campaign and its launched follow-ups are complete as of November 24, 2026,
11:04 Eastern. All 2,098 manifest entries finished; compact outputs, remote
checkpoints and the validated build passed their audits. The finite-job watchers
finished their final analyses and exited. Counts include preparation/import
tasks and the prediction gate, not just independent trajectories. The original
plan and chronological progress notes below are retained as history; their
intermediate pending states are superseded by this final assessment.

The strongest physical result is **competition between planar growth and
curvature at r=0.75**, together with direct evidence that timing changes both
activity production and fluctuations. A quantitative predictive mechanism and
the asymptotic transition order remain unresolved. These results do not justify
the claim that discontinuity occurs only at r=1.

| Experiment | Completed finding | What remains unresolved |
| --- | --- | --- |
| Paired microscopic timing changes | The exact simultaneous-pair term changes bond-activity drift; magnetization noise also changes. Fixed-q timing quenches reverse the initial activity response at long times. | An initial drift or noise change alone does not predict the macroscopic state. |
| Neighbour-refresh intervention | Full refresh produces opposite mean front directions at q=0.036475 and 0.03649, confirmed at L=8192 with eight parents. | The lower-q backgrounds age spatially, so this is a finite-time reversal bracket, not established stationary coexistence. |
| Droplets and matched flat fronts | At r=0.75, q=0.04349, all eight active controls persist; flat absorbing fronts advance on average while the three fully usable droplet-radius groups shrink on average. Effective curvature coefficients remain positive under the prespecified estimator checks. | No critical radius was resolved; the radius-fit intercept and planar velocity are too imprecise to validate a quantitative growth law. |
| Frozen predictive closure | All 624 held-out predictions were saved before their simulations started. Activity-drift errors remain substantially above the estimated clone-noise floor. | The fitted closure is not validated as a macroscopic mechanism. Small error improvements from a non-nested two-field model do not establish that activity is an essential additional field. |

At r=0.75, q=0.04349, L=8192 and duration four million physical time units,
the mean planar absorbing-front velocity is +3.93e-5, with parent-bootstrap
95% interval [1.07e-5, 7.03e-5]. All three activity-reference choices give a
positive interval. The mean late radial velocities for initial radii 1024,
1536 and 2048 are respectively -1.40e-4, -1.15e-4 and -4.87e-5; each group
contains all eight parents and each interval is negative. All 32 droplets end
with a smaller equimolar radius, but one R=2048 droplet grows in the late fit
window. Every R=512 droplet crosses the prescribed resolution cutoff; that
event is not exact extinction and only one has a usable late slope.

The primary area-growth fit gives K=0.118, interval [0.087, 0.171], in the
effective relation d(R²/2)/dt = a R - K. Two prespecified sensitivity fits also
give positive K. Every fitted a interval contains zero, so a bounded critical
radius K/a is not established. The difference from the separately measured
planar speed is compatible with zero but permits substantial discrepancies;
this is not an equivalence test or a precise cross-geometry prediction. The
largest rough cores protrude slightly beyond the fixed area-measurement disk
(maximum 1.72% of core blocks), a measured limitation retained in the report.
K is an effective curvature/mobility parameter, not thermodynamic surface
tension; radius noise can also contribute to the area drift. Seeds were carved
from the preparation ensemble and then quenched, rather than inserted into
demonstrably stationary target-q backgrounds.

The independent size/time confirmation at r=0.75, q=0.043498 is also complete:
eight new parents per size, L=8192 and 16384, followed to four million time
units. All 16 bulk controls remain active, with late-quarter mean activities
0.237334 and 0.236761. Mean descriptive domain scales remain around 57–59 sites
over the four observation quarters, and all maps retain mixed bulk structure.
At four million time units, mean absorbing-front speeds are -2.86e-5
([-6.12e-5, -0.049e-5]) and -3.06e-5 ([-5.20e-5, -1.11e-5]). Thus the
interpolated target q is slightly on the active-advancing side under this
protocol, not established exact coexistence. The between-size velocity
difference and paired 4M-minus-2M velocity changes are unresolved. Small
differences in activity and block magnetization remain; two sizes and two
horizons do not establish convergence or asymptotic transition order.

The full-refresh comparison is a distinct update protocol: fresh four-colour
updates are not continuous-time dynamics. Its L=8192 mean front velocities
at q=0.036475, 0.03649 and 0.03650 are +2.01e-4, -1.62e-4 and -2.54e-4,
with intervals respectively positive, negative and negative under all three
references. At the lowest q, the mean domain scale grows from about 143 to
212 sites. A passing activity-only screen therefore does not establish a
stationary active background. The original r=0.5 and r=0.9 absorbing-droplet
groups likewise fail the all-parent background requirement; their raw fitted
coefficients are excluded from physical conclusions.

Final evidence and figures:

- [Original campaign review](results/analysis/original_campaign_scientific_review.json)
  and [frozen closure assessment](results/analysis/closure_assessment.json).
- [Controlled nucleation review](calibrated_nucleation_r075/completed_scientific_review.json)
  and [curvature/front comparison](calibrated_nucleation_r075/results/analysis/figures/curvature_sensitivity.png).
- [Size/time review](size_confirmation_r075/completed_scientific_review.json)
  and [size/time figure](size_confirmation_r075/results/analysis/figures/size_confirmation.png).
- [Full-refresh review](refresh_size_full_L8192/completed_scientific_review.json).
- [Completion and provenance audit](goal_completion_audit.json).

The campaign tests how update timing changes local activity production, coarse
drift and noise, and interface motion. It does **not** start by assuming that the
transition is continuous for every r < 1. The existing r = 0.25 stationary data
and growing correlation length do not establish that proposition.

Model: two spin states, eight Moore neighbours, disagreement count j;
w(j) = 0.25 [j in {3,6,7,8}] + 0.5 j/8 + q [j=2]. The parallel flip
probability is r w(j), and physical time is tau = r times the sweep count.
The original CPU source is preserved in src/dnsim.c (SHA256
dd56be11b1e7865b52ec4607432eb5733f2306b4a714312690df801793f22784).

## Four experiments

1. **Paired microscopic responses.** Generate 32 independent parent configurations
   (16 prepared at r=1, 16 at r=0.5), carve bulk, flat-front and absorbing-droplet
   environments, and clone each configuration 16 times at q=0.0415 and 0.0460.
   Compare r=1, 0.9, 0.5, 0.25 and fully refreshed four-colour updates. Reserve
   r=0.75, half-refresh, and eight complete parents for prediction tests. Record
   physical lags up to 128, block magnetization and bond activity at several scales,
   conditional drift/covariance, bond creation/destruction and adjacent double
   flips. Parent seeds, not spatial blocks or clones, are uncertainty units.

   For s_i = +/-1, w_i = w(j_i), and b_ij=(1-s_i s_j)/2, parallel updates obey
   E[Delta m]/r = -2 sum_i s_i w_i/N,
   Var(Delta m)/r = 4 sum_i w_i(1-r w_i)/N^2, and
   E[Delta b_ij]/r = s_i s_j(w_i+w_j-2r w_i w_j).
   These exact one-step identities isolate the simultaneous-pair term. Its net
   sign is measured separately on initially like and unlike bonds. Suppression
   of one-step magnetization noise is not assumed to equal suppression of the
   long-time coarse noise. Probability quantization is included in diagnostics.

2. **Causal neighbour-refresh intervention.** Keep the single-site rule and one
   update opportunity per site. Randomly permute four Moore-independent colour
   groups each sweep. A site uses the sweep-start configuration with probability
   1-lambda and the configuration after earlier colours with probability lambda.
   lambda=0 exactly recovers the original parallel transition law; lambda=1
   refreshes all neighbourhoods. This is a discrete coloured schedule, **not**
   exact continuous time. The first pass scans lambda=0.5 and 1 over six q values,
   with independent bulk and front runs at L=4096. Locate front reversal, refine
   q, double L, and then test droplets. A shifted threshold alone is not an
   order-change result. Compare front orientations and small random-sequential
   references before attributing a result solely to stale neighbourhoods.

3. **Nucleation, curvature and background controls.** At r=0.9 and 0.5, use eight
   independent active parents, two quenches below the estimated reversal, four
   radii and one droplet per box. This gives 64 absorbing droplets per r, plus
   matched unseeded controls, mirror active droplets, and flat-front calibration.
   L=4096 at r=0.9 (R=256..640), L=8192 at r=0.5 (R=512..1280).
   Run for up to 3 million physical time units. Also measure r=0.75 fronts.
   Estimate v(R)=a-K/R, front noise, growth/shrinkage probabilities and morphology.
   Independent front velocities must agree with the large-R growth intercept;
   all vanished/escaped droplets remain in fate statistics. Conditional slope
   fits alone are not evidence of coexistence. Background controls distinguish
   a seeded event from global active-state decay. Further r=0.25 runs require
   L>=16384 and radii scaled to the measured correlation length.

4. **Predictive closure test.** Fit symmetry-constrained magnetization-only and
   magnetization-plus-activity drift models, and conditional noise models, at
   block sizes 64 and 128 and physical lags near 2, 8 and 32. Select ridge
   regularization on entire validation parents. Save the coefficients and
   predictions, with hashes, before releasing held-out r=0.75, lambda=0.5 and
   unseen-parent simulations. Compare errors, bias, lag dependence and scales.
   A successful short-time prediction is a necessary intermediate result, not
   a complete mechanism. Next, use a stable closure to predict independent
   front speeds/curvature or a nearby-rule intervention. If it fails, identify
   whether activity, larger blocks, or memory is missing instead of asserting
   a one-field potential. No refit overwrites a frozen test.

## Decision points and follow-up

The first manifest contains 1,761 tasks, including parents and one prediction
gate. It is an initial mechanistic campaign, not a preset proof of discontinuity.
The refresh phase boundary is unknown; its narrow scan and matched-radius
droplets must be chosen from the broad scan. r=0.25, continuous-time reference
scans, finite-size doubling, and a final mechanism-specific rule intervention
are follow-up stages, conditional on these measurements. Do not claim these
unsubmitted stages have run. A physical mechanism requires causal intervention
plus quantitative prediction across a timing/rule change and scale checks.

## Validation and operation

`gpu/build.sh` builds the original host interface with the new CUDA backend,
an independent scalar neighbour/threshold reference, and a persistent clone
driver. `tests/validate_schedule.py` checks scalar equivalence, frozen endpoint,
graph/tail boundaries, restart, spin complement, absorbing states and clone
reset. The original CPU/GPU validation is also run on each target architecture.
`tests/smoke_campaign.py` exercises parents, geometry, clones, reduction, model
fitting, prediction gating and held-out runs. A small random-sequential reference
is available through the reference binary; it is not a continuous-time solver.

Remote code: /scratch/mo2273/dn_sync_mechanism/code

Remote data: /scratch/mo2273/dn_sync_mechanism/run

Submit `build.sbatch`, then `bash submit.sh BUILD_JOB_ID 4`. Production is gated
by successful H200 validation and benchmarks. Workers acquire OS file locks,
resume interrupted evolution from checkpoints, propagate failed commands, and
write completion markers only after reduction. They do not resubmit themselves.
Manifests are immutable once copied to the run directory. Save later stages to
new directories. A failure leaves dependent runs blocked for inspection.

`watch.py` polls status through the existing SSH connection, transfers compact
results, and runs local incremental analysis. It never submits or cancels jobs.
It continues until all manifest tasks complete; an empty queue is not success.
Its status includes measured throughput and remaining evolution GPU-hours,
excluding queue time, data reduction and adaptive follow-up. Review failures and
scientific diagnostics in this chat; do not create a recurring app automation
for these finite jobs.

`analyze.py` preserves exact-identity checks, parent-level uncertainty, frozen
prediction errors, and front/drop diagnostics. Curves, failed/censored droplets,
lag/block dependence and bulk controls must be reviewed before final inference.
`plot_results.py` generates PNG/PDF figures for conditional moments, frozen drift
and noise predictions, front velocities and all droplet trajectories. Figures
generated from the separate smoke-test directory validate the pipeline only;
they are not production results.

## Follow-up from the first completed parents

Five newly generated r=0.5 parents at q=0.04178, L=8192 were checked with exact
neighbourhood histograms and 80 independent one-step local GPU probes (four
replicas for each parent and target r). At r=1, the mean conditional bond drift
per physical time is +0.007821 analytically and +0.007828 in the probes. At r=0.5
it is approximately zero; at r=0.25 it is about -0.00390. The conditional
magnetization variance per physical time is approximately 25% smaller at r=1
than at r=0.5 on these same configurations. These are one-step responses, not
steady-state results or a determination of transition order. Both the bond drift
and the noise change, so a noise-only explanation would need additional evidence.

`parent_diagnostics.py` computes these exact responses with periodic row halos;
`probe_parents.py` validates them by independent simulation. The histogram
reduction is tested against full-lattice moments at multiple chunk sizes.

A separate 20-run timing-quench extension now follows those same five parents
at r=1, 0.9, 0.5 and 0.25, holding q fixed, for 200,000 physical time units.
It uses logarithmic time-series sampling and saves block maps to distinguish
bond activity from spatial ordering. The manifest includes the five already
completed parents with verified identities, for 25 entries in total. It does
not alter the original 1,761-task manifest or the frozen-model design.

Remote extension: /scratch/mo2273/dn_sync_mechanism/timing_quench

`timing_analysis.py` records activity, its change from the prepared state, and
block magnetization squared at scales 128 through 1024. This tests whether the
initial response persists or reverses as correlations change. It is a fixed-rule
timing intervention; it does not compare equal distances from each transition.
Its estimated additional evolution cost is about 0.33 GPU-hours, with extra time
for output and reduction. The separate watcher uses `--remote-run` and saves its
outputs under `timing_quench/results` locally.
The extension runs as a bounded Slurm step inside one existing allocation during
the CPU-heavy clone-analysis phase; its unused separate queued job was cancelled.
The original four workers continue unchanged. This reuses allocated GPU capacity
and does not alter any simulation trajectory or the original manifest.

The timing-quench extension has now completed all 20 evolutions, with the five
imported parents and all outputs verified. Its initial activity response reverses
at longer times. At fixed q=0.04178, mean activity starts at 0.2262, rises
initially after switching to r=1, but falls to 0.01692 by tau=200,000; mean
512-block magnetization squared rises from 0.00606 to 0.502. At r=0.9 the
corresponding final values are 0.01867 and 0.528. The r=0.5 control retains
activity 0.22620 and small block ordering. At r=0.25 activity initially falls
but ends at 0.23151, above its starting value, with still smaller block ordering.
`timing_quench/results/analysis/summary.json` agrees with all 20 complete source
trajectories, and the full time-series figure was reviewed. This constrains a
mechanism to account for evolving spatial structure: the sign of the exact
initial activity drift does not predict the long-time outcome. The protocols
are compared at fixed q, not at equal distances from their transition points,
so this experiment alone does not determine transition order.

The prediction tests also have bounded workers inside the existing allocations,
so they are released immediately after the freeze rather than waiting behind
long droplet runs. The gate was audited against actual task start times and the
hashes of all 624 predictions. No held-out trajectory began before the gate.

`interface_response.py` separates seeded boundaries, active bulk and absorbing
interiors geometrically, using blocks of 32 and boundary widths 64/128. It keeps
preparation protocols separate and forms paired refresh contrasts by parent.
`closure_assessment.py` compares drift prediction errors with the sampling error
of a mean estimated from 16 clones. A residual MSE below that estimated floor is
retained rather than clipped. Variance estimates are compared with a Gaussian
log-sampling benchmark, explicitly approximate. These checks prevent finite-clone
measurement noise from being misreported as failure of a coarse-grained model;
they do not by themselves validate a stochastic PDE or its spatial noise model.
The one-field and two-field bases are not nested; their paired predictive
comparison does not alone establish that activity is an indispensable field.

Front widths use the matched unseeded bulk trajectory as a density reference.
The local far-field density is retained as a diagnostic, but is not used after
the advancing absorbing region could contaminate it. Fits stop before the band
exceeds 5L/8. A synthetic moving-band test checks that such contamination cannot
be mistaken for a stationary front or a coexistence point.

Front velocities are also screened against the completed paired bulk controls.
A change of at most 10% between the last two time quarters and a reference
density above 0.005 is a descriptive quality screen, not a stationarity test.
All planned parents at a parameter setting must pass; selecting only the stable
realizations would bias the comparison. Raw velocity estimates remain available
as diagnostics, but failing groups are excluded from the calibration figure.
The broad-scan control curves are plotted separately to expose ongoing decay.
Fast fronts that leave the observation window before a late-time slope can be
fitted retain their width trajectories and exit-time brackets; a missing slope
is not treated as zero velocity.

Bulk runs also retain block magnetization squared, global magnetization and
the spatial variance of block magnetization at several scales. Their figures
separate local domain ordering from a net magnetization bias. These diagnostics
are needed because a slowly changing activity trace can conceal growing domains;
the activity-reference screen alone does not establish an active bulk phase.

Active-seed extinction is recorded exactly when total bond activity reaches zero,
with a time interval set by the sampling cadence. These runs remain in the fate
counts even when no radius slope can be fitted. An additional whole-lattice
equimolar radius avoids losing translating or expanding active seeds outside the
fixed disc used for curvature fits. Its reference is the paired active control;
neither an increasing radius nor a surviving bulk control alone establishes
coexistence or transition order.
Curvature fits retain raw conditional estimates, but are labelled eligible only
when all planned parent controls at that parameter setting are complete and pass
the same background screen. Selecting just stable controls is not allowed, and
even passing this screen does not replace inspection of spatial ordering or
censored droplet fates. Fits are separated by both r and neighbour refresh.

`audit_outputs.py --root RESULTS --require-complete` checks every manifest identity,
completion hash, recorded size/time/seed/flip table/refresh protocol, time coverage,
micro metadata and frozen prediction hashes. Partial audits are also supported.
Remote checkpoint/build validation and scientific interpretation remain separate
parts of the completion review.

## First adaptive refresh refinement

The completed half-refresh controls show continuing low activity at q=0.040
and a stable finite-time plateau near 0.273 at q=0.044. The separate
`refresh_refine_half` stage tests q=0.041, 0.042 and 0.043 with four parents,
paired bulk/front geometries, L=4096 and two million physical time units.
It contains 24 new trajectories and four reused parents whose task hashes were
verified before linking their checkpoints. The stage adds about 2.9 evolution
GPU-hours. Two workers were submitted as array 24345531; its local watcher and
launch record are separate from the original immutable campaign.

`make_refresh_refinement.py` records the observed bracket and refuses to overwrite
an existing stage manifest. At a new lattice size it prepares independent parents
instead of tiling old configurations. Refinement is adaptive: the broad scan does
not constitute an independent test of any transition-order claim subsequently
suggested by it. Size checks and refreshed-dynamics droplets remain later stages.

The subsequent `refresh_adaptive` stage uses the completed q=0.041/0.042
half-refresh comparison and the q=0.036/0.040 full-refresh comparison. It tests
q=0.04125, 0.04150 and 0.04175 at half refresh, and q=0.037, 0.038 and 0.039 at
full refresh, again with paired bulk/front runs, four parents, L=4096 and two
million physical time units. Its 56 manifest entries include eight verified
reused parents and 48 new trajectories, about 4.55 evolution GPU-hours.
`make_adaptive_refresh.py` records the evidence used to select these grids.
Array 24351164 and a separate local watcher handle this stage, with full refresh
scheduled first. Array 24349168 supplies two additional workers for the existing
experiment-3 manifest; the same task locks prevent duplicate simulations.

## Distributed dispatch and completion

The shared scratch filesystem caches missing files across clients. On November
24 one completed half-refresh task was repeated serially after its lock was
released: another client still saw a missing completion marker. Its repeated
block maps match exactly, and all shared series timestamps match. The prematurely
copied partial series is preserved in `refresh_refine_half/replay_audit`; final
analysis uses a fresh transfer after both workers stopped.

Workers now claim tasks using server-atomic directory creation under `claims/`,
in addition to the existing execution locks. Successful and failed claims persist.
A graceful interruption releases its claim for checkpoint resumption; a hard
kill leaves a claim requiring explicit recovery after verifying that its owner
has terminated. Never remove a claim solely because a completion marker appears
absent. Migration barriers seal all tasks while older workers are stopped; only
incomplete tasks are released afterwards. Completed but uncommitted macro output
is validated and adopted without rerunning the simulation.

Local tests cover concurrent claims, graceful interruption and exact resumed
checkpoint equality, and recovery of completed output. A real login/compute NFS
test reproduced a stale missing completion observation while the persistent
claim correctly rejected a second worker. Final watcher completion additionally
requires all task execution locks to be idle, then transfers and analyzes again.
The final provenance and scientific audits remain separate requirements.

## Closer half-rate front calibration

The completed r=0.5 fronts at q=0.04138 have mean absorbing-front velocity
3.51e-5, with a four-parent bootstrap interval [-1.43e-5, 8.46e-5]. At q=0.04144
the mean is -6.16e-4, with interval [-6.72e-4, -5.41e-4]. Both matched bulk
groups pass the descriptive background screen; the older q=0.04132 group
coarsens. Three density-reference choices give consistent velocity signs.

The separate `half_rate_front_refinement` stage tests q=0.04137, with four
verified reused parents and eight new bulk/front trajectories at L=8192,
tau=2,000,000. Its pre-run linear extrapolation predicts absorbing advance
v=1.44e-4 (parent bootstrap interval [8.10e-5, 2.06e-4]), conditional on the
background remaining active and local linear mobility. This interval excludes
systematic errors and nonlinear mobility. The prediction, source hashes and
selection rationale are frozen in its design.json. Array 24357580 has two
workers and a separate watcher; estimated evolution cost is 1.30 GPU-hours.

The r=0.75 calibration is also complete: q=0.04349 gives absorbing advance
v=7.96e-5 (interval [4.37e-5, 1.27e-4]), whereas q=0.04355 gives active advance
v=-5.48e-4 (interval [-5.82e-4, -4.92e-4]); all matched bulk controls pass the
screen. These finite-time results motivate coexistence tests below r=1.
They do not determine the thermodynamic transition order.

The next confirmation stage compares size
and duration at a calibrated reversal point: independent parents
at L=8192 and 16384, physical durations 2 and 4 million, both front orientations,
and eight parents per selected setting. Inspect bulk activity, block ordering,
correlation length and late-time velocity together. Do not infer stationary
coexistence from a flat activity trace alone. Use this calibration to place
droplets on either side of coexistence; reject a nucleation interpretation when
matched unseeded backgrounds decay. Refresh interventions require their own
boundary calibration and size checks.

The `size_confirmation_r075` stage was first submitted as array 24363696 on
November 24. Its still-pending eight-hour workers were replaced at 06:13 Eastern
by array 24371727: four two-hour workers using the tested checkpoint/resume
mechanism to use shorter queue openings. Further bounded worker waves may be
needed. The immutable simulation plan uses r=0.75, q=0.043498,
L=8192 and 16384, eight independent parents per size, and paired bulk/front
runs to tau=4 million. The same trajectories are also analyzed at tau=2 million.
The 48-task immutable manifest includes 16 new parents prepared for tau=1 million
at q=0.04389; there is no tiling or reuse across lattice sizes. The target q is
interpolated from the completed opposite-sign fronts at q=0.04349 and 0.04355.
The baseline data and pre-run uncertainty are frozen alongside the manifest.

The estimated cost is 19.4 evolution GPU-hours, or roughly 5--7 hours with four
workers continuously available, excluding waits between allocations. An end-to-end two-size smoke test and
an actual L=16384 H200 parent/bulk/front smoke passed before submission. A
separate watcher runs `size_analysis.py`: size differences resample independent
parent sets; time differences pair each parent with itself. All front summaries
now include lattice size in their grouping keys. A shift in the inferred front
velocity with size or time requires recalibration; this single-q stage alone
cannot establish the transition order.

`bulk_correlations.py` computes centered radial spin covariances from the saved
32-site block maps at one quarter, one half, three quarters and the end of each
bulk run. Only complete parent groups are summarized. It reports the first
radial 1/e crossing as a descriptive domain scale, retaining undefined/censored
cases and marking sub-block crossings as unresolved. The subtraction of each
snapshot's global magnetization and the finite box affect these profiles; this
is not a thermodynamic correlation-length estimator. The standard plot pipeline
updates these diagnostics automatically. Fourier covariances are tested against
direct periodic spatial averages.

In the completed r=0.5 runs, q=0.04138 has crossings near 79, 79, 80 and 76 sites
at the four observation times, while q=0.04132 grows from about 209 to 1079.
At r=0.75, q=0.04349 stays near 59--60 sites, while q=0.04343 grows from 105 to
784. These post-run diagnostics support the active/coarsening distinction over
the measured times, without proving stationarity or transition order.

## Completed microscopic and closure diagnostics

`closure_regions.py` evaluates the unchanged frozen predictions in the fixed
bulk/boundary/absorbing-interior masks. Their block-weighted errors reproduce
the full-field errors exactly. At block size 128 and physical lag 8, activity
prediction MSE in bulk-only configurations is about 10--18 times its clone
sampling floor across the tested protocols. The failure persists away from
seeded interfaces. Bound-violation magnitudes are retained alongside frequencies:
many violations inside the seeded absorbing region are tiny, so their frequency
alone overstates their practical size. These diagnostics do not refit the model.

`paired_timing_response.py` compares r=1 to each partial update rate on identical
prepared configurations. It explicitly marks unequal physical lags caused by
one-sweep timing or integer quantization. For the 16 r=0.5-prepared front parents
at fixed q=0.0415, r=1 produces more activity and lower conditional block-spin
variance at matched lags 8, 32 and 128. At lag 128 its additional magnetization
drift toward the seeded absorbing spin is 2.56e-5, with a parent interval
[1.33e-5, 3.89e-5]. This is regional polarization, not a measured interface speed.
The highlighted comparison is exploratory and does not hold distance from each
protocol's transition fixed. It supports examining both drift and noise in a
mechanism, rather than identifying either as the sole cause.

## Further full-refresh calibration

The completed q=0.037 full-refresh controls persist near bond activity 0.185,
with stable coarse correlation profiles, while all four fronts remove the
absorbing band by roughly 150,000--175,000 physical time units. The q=0.036
controls coarsen. Stage `refresh_refine_full` therefore tests q=0.03625,
0.03650 and 0.03675 with four parents, bulk/front pairs, L=4096 and tau=2,000,000.
It has 24 new trajectories and four verified reused parents. Array 24358790
has two workers; estimated evolution cost is 1.66 GPU-hours. A separate watcher
handles this stage. It remains boundary calibration, preceding a size check.

While replacement workers wait in the queue, step 24351164.0 shares the existing
adaptive allocation to advance the r=0.5, q=0.04137 calibration. Its two-hour
limit and 6900-second runner budget are finite; the queued workers can take over
unfinished tasks through the persistent claims and checkpoint mechanism.

## Front fluctuations and droplet morphology

`front_fluctuations.py` measures drift-detrended increments of half the equimolar
absorbing-band width, comparing time-dependent, constant and local density
references on the same usable windows. It retains the parent as the uncertainty
unit and excludes nearly coincident extra final snapshots caused by integer
sweep counts. Tests verify invariance to constant-speed motion and the treatment
of those extra snapshots. The observable combines two interfaces and density
fluctuations; finite-trajectory detrending also biases long-lag MSD. No interface
diffusion coefficient or white-noise amplitude is inferred from it. The front
velocity signs are more robust to the reference choice than the short-lag MSD.

`droplet_montages.py` displays spin and activity maps at the start, midpoint and
end for every parent in each completed radius group, including extinct seeds.
Spin signs are aligned to the seeded absorbing state, and activity uses a fixed
physical color scale rather than normalizing away bulk decay. Cached figures
are regenerated when source maps or control diagnostics change. These maps
show substantial boundary roughening of the growing r=0.5 active seeds.

An exploratory active-core check follows the activity-weighted periodic
centroid and measures within 0.4 times the whole-lattice equimolar radius.
Extinct, spatially delocalized and unresolved cores remain undefined. A periodic
translation test includes a disk crossing the box seam. At r=0.5, q=0.04142,
all eight final cores have activity 0.963--1.036 times their paired bulk controls,
supporting persistent volume activity in these growing seeds. This is not a
coexistence or transition-order determination. The standard plot pipeline now
updates both the fluctuation and morphology diagnostics.

All six main replacement workers were verified running on dispatcher V1 by
04:48 Eastern, November 24, and the second adaptive worker also started.
Steps 24360618.0 and 24360619.0 share two existing main allocations to advance
the full-refresh refinement while its standalone workers wait. They have
two-hour limits and the same persistent task claims as all other workers.

The completed full-refresh q=0.03625 group illustrates why the activity screen
is insufficient: three of four controls pass it, but final 1024-block
magnetization squared is 0.53--0.71, and the centered domain-scale crossing
grows from about 714 sites at tau=500,000 to 874 at tau=1 million, then is not
resolved within the recorded radial window for all parents. The group is
excluded from steady-background front calibration. The q=0.03650 and 0.03675
groups are still being measured.

All 32 original absorbing-droplet controls have also completed. No parameter
group passes the all-parent background screen: the r=0.5 settings q=0.04130
and 0.04134 and r=0.9 settings q=0.04480 and 0.04484 show substantial ordering
and continuing background decay. Consequently, their droplet trajectories
cannot by themselves establish nucleation from a stationary active phase.
Any additional nucleation test must use the closer front calibrations and
paired backgrounds that remain active; the planned raw trajectories and
ineligible fits are retained rather than presented as coexistence evidence.

`spatial_covariance_assessment.py` compares the conditional global magnetization
variance with the sum of individual block variances divided by the squared block
count. It uses the completed clone measurements without refitting, checks the
block/global mean identity over all 1,344 micro tasks (11,136 saved lags), and
resamples independent parents for uncertainty. In the exploratory r=0.5-prepared
bulk group at q=0.0415 and physical lag 128, the variance ratios are about 1.46
for parallel r=1, 1.84 for parallel r=0.5, and 1.82 for full neighbour refresh.
The diagonal-only approximation therefore misses finite-lag spatial covariance.
Such covariance can arise through drift coupling with independent microscopic
noise; this diagnostic does not establish colored or nonlocal driving noise.
One-sweep sample intervals can also exclude their theoretical null in individual
comparisons, so these exploratory intervals have no multiple-testing claim.

## Fine full-refresh front search

The completed full-refresh q=0.03650 bulk/front group has four passing controls
and four measurable front velocities. Its mean absorbing-front velocity is
-3.80e-4, with parent interval [-5.83e-4, -1.76e-4]. Constant paired-control and
local far-field references also give negative intervals. Bulk activity remains
about 0.15; the mean domain-scale crossing stays roughly 102--113 sites over
the four saved observation quarters. This gives an active-advancing front with
a persistent background, but the lower q=0.03625 coarsening controls do not
provide the opposite side of a coexistence bracket.

Stage `refresh_front_fine_full` tests q=0.03645, 0.036475 and
0.03649 at L=4096, tau=2 million, with four parents and bulk/front pairs. The
pre-run reference comparison is frozen alongside its immutable manifest. Its
24 new trajectories cost about 1.66 evolution GPU-hours, roughly 0.9--1.3 hours
after both workers start. Four imported parent tasks were checked against their
source hashes and checkpoint headers. Its separate watcher follows directory
links when transferring compact parent measurements; all four imports passed
the local output audit. This stage tests whether a front reversal occurs before
the background loses persistent activity. Any resulting bracket still needs
an independent size/time confirmation.

The full-refresh refinement finished all 28 tasks at 06:06 Eastern, with every
compact output and remote checkpoint verified and the validated binaries
unchanged. Its helper allocations then started the fine scan as bounded steps
24360618.1 and 24360619.1. Unused pending arrays 24358790 and 24368744 were
cancelled; the simulations continue in those existing allocations.

Final review identified a full-refresh front that exited the safe fitting range
and subsequently re-entered it. Fits now stop at the first exit, including exits
before the late fitting interval begins. All five eligible main-campaign front
calibrations are numerically unchanged. The full-refresh q=0.03650 mean changes
from -2.68e-4 to -3.80e-4 and remains negative for all three references. Earlier
outputs are preserved under `front_window_before_prefix`; the fine scan's
original baseline remains frozen, with the correction recorded separately in
`analysis_correction.json`. Synthetic exit/re-entry tests and the two-size
analysis smoke pass with the same policy.

Curvature summaries now also require every planned droplet at the parameter
setting to finish before a fit is eligible, in addition to all paired controls
passing. Partial conditional fits remain available and explicitly report missing
tasks. Growth fits, their controls and active-seed fate counts are separated by
lattice size. Tests cover a missing radius and an attempted substitution of
controls or droplets from another size. These safeguards prevent completion order
or pooled lattice sizes from influencing a reported curvature law.

## Completed half-rate calibration

The r=0.5, q=0.04137 refinement completed all 12 manifest entries at 06:15
Eastern on November 24. Compact outputs and all remote checkpoints passed
their audits; the binaries match the validated build. All four primary front
velocities are positive, with mean 1.08e-4 and parent interval
[4.16e-5, 1.84e-4]. The constant-control reference agrees, but the local
far-field reference interval includes zero. The bulk domain-scale crossing
also grows from about 84 to 98 sites across the observation quarters.
Consequently, this is finite-time front calibration with residual aging and
reference sensitivity, not an established stationary coexistence point.
The frozen local interpolation forecast is assessed without refitting in
`half_rate_front_refinement/results/analysis/front_forecast_assessment.json`.

## Controlled nucleation follow-up at r=0.75

Stage `calibrated_nucleation_r075` uses the q=0.04349 calibration, where the
earlier domain scale was nearly constant and all three front references gave
absorbing advance. Its immutable 56-task manifest contains eight independent
L=8192 parents, eight unseeded controls, 32 absorbing droplets with radii
512, 1024, 1536 and 2048, and eight independent flat-front evolutions. Parents
are prepared at q=0.04389 for tau=1 million; subsequent runs last tau=4 million.

Only the 16 parent/control tasks are initially released, as role
`nucleation_background`, to two two-hour workers in array 24373022. All eight
controls must finish and be reviewed for activity decay, domain growth and
block ordering before a separate explicit launch releases the remaining
`calibrated_nucleation` role. A failing background is a scientific outcome;
the production role is not automatically released. The watcher records role
completion and continues through the review boundary without submitting jobs.

The initial controls cost an estimated 2.15 evolution GPU-hours (roughly
1.1--1.5 hours after both workers start, excluding queue delays); the full
stage costs 10.77 evolution GPU-hours. A 14-task, two-role smoke test verified
that background workers produce no droplets/fronts, explicit production
release completes the rest, and the R=L/4 carving preserves the parent outside
the seed exactly. All smoke outputs passed the identity/coverage audit.
Curvature fits must retain censored fates and compare their intercept with the
independent flat fronts. The largest radius requires a periodic-image/window
check. This stage measures curvature in a controlled background; size/time
confirmation remains necessary for a transition-order claim.

## Completed adaptive refresh scan

All 56 `refresh_adaptive` entries completed at 06:40 Eastern on November 24.
The final compact-data audit passed 56/56; the remote audit verified all 56
final checkpoints, 48 prepared initial checkpoints and both validated binary
hashes. Both workers exited successfully and the watcher finished its final
analysis. `audit_checkpoints.py` now makes the remote header/build check
reproducible; it complements `audit_outputs.py` and has rejection tests for
truncated/wrong-time states, wrong magic, changed executables and extra markers.

At half refresh, q=0.04125 has mean absorbing-front velocity -8.27e-4 with
parent interval [-9.46e-4, -7.25e-4]. All four controls pass, final activity is
0.217--0.220, and the domain-scale crossing stays about 58--62 sites. At
q=0.04150 and 0.04175 the active phase removes the absorbing band before the
late slope window. All three full-refresh settings q=0.037, 0.038 and 0.039
also remove the band early while maintaining finite activity. Those early exits
are measured outcomes, not zero front speeds. The completed lower half-refresh
setting q=0.041 coarsens strongly, so it does not supply the opposite side of a
persistent-background coexistence bracket. The finer full-refresh search remains
separate; none of these boundary-calibration stages determines transition order.

Droplet fits now also stop at the first radius-window exit, including an exit
before the late fitting interval begins. Three previously fitted r=0.5,
q=0.04130, R=512 trajectories had left the resolved range and later re-entered;
their conditional slopes are removed. All three already failed their paired
background screens. The five eligible front calibrations and the absence of
eligible original curvature fits are unchanged. Previous outputs are retained
under `results/analysis/droplet_window_before_prefix`; the same-task comparison
is recorded in `droplet_window_comparison.json`.

`absorbing_seed_window_fates` retains every completed absorbing seed, the planned
group denominator, first resolution/reference/window exits and defined endpoint
radius comparisons. A radius-resolution exit is not labeled exact extinction,
and endpoint growth after an exit does not validate a curvature fit. Synthetic
early-exit/re-entry tests, fate-denominator checks and the 14-task nucleation
smoke analysis/plot/audit pass with this policy.

## Completed fine scan and larger full-refresh check

The fine full-refresh scan finished all 28 entries at 07:25 Eastern on
November 24. Compact measurements, final/initial checkpoints and validated
binary hashes passed their audits; both helper steps exited successfully.
At q=0.036475 all four controls pass and the domain-scale crossing is about
127--141 sites. The fronts are mixed: two measurable positive velocities, one
negative, and one exits the safe window after only seven late-time points.
The latter eventually fills the box with the seeded absorbing spin. It remains
in the outcome record; the group does not receive a selected-parent mean.

At q=0.03649 all four fronts and controls pass. Mean primary velocity is
-7.03e-5 with parent interval [-1.42e-4, 1.36e-6]; the constant paired-control
interval also includes zero. The local-reference mean is more negative.
Final bulk activity is 0.149--0.155 and the domain-scale crossing decreases
from about 117 to 107 sites over the observation quarters. This is a useful
near-zero calibration, not a transition-order result. `front_montage.py`
shows every parent beside its final unseeded control at fixed spin-color scale;
the maps reveal strongly roughened boundaries and sizeable bulk domains.

Stage `refresh_size_full_L8192` doubles L while keeping tau=2 million, using
eight new independent parents and q=0.036475, 0.03649 and 0.03650. The latter
setting has negative small-box velocities under all three density references.
The 56-task immutable plan contains eight preparations at q=0.065 for
tau=300,000 and 48 bulk/front evolutions. It freezes both completed calibration
sources, retains both orientations/spin signs, and keeps the original fitting
and all-parent rules. It will report an unresolved bracket if necessary rather
than automatically starting another parameter search.

Array 24376952 supplies four two-hour checkpointed workers; additional bounded
waves may be needed. Its cost is about 8.87 evolution GPU-hours, or 2.3--3 hours
with four continuously available workers, plus queue gaps. A six-task L=8192
full-refresh smoke completed before submission, including reduction, analysis,
figures and the compact-output audit. Existing H200 full-refresh validation and
the L=8192 benchmark apply, and the validated binaries and new manifest hashes
were checked on the HPC. A separate watcher follows the full 56-task stage.

## Original campaign complete; conditional follow-ups active

The original immutable 1,761-task campaign finished on November 24, 2026.
All six replacement workers exited successfully by 07:52 Eastern. The compact
audit verified 1,761/1,761 outputs; the remote audit verified 416 final and
1,696 initial checkpoints and unchanged validated binaries. The watcher
completed its final analysis at about 07:55. A transient status timeout was
recovered on its next retry, without restarting a watcher or simulation.

All 128 original absorbing droplets are now represented in the fate summaries.
No original parameter group qualifies for a curvature-law inference because
its all-parent background screen fails. The r=0.9, q=0.04484, R=640 montage
also shows large domains developing throughout the surrounding material, with
activity concentrated at their boundaries; a single isolated droplet radius
does not describe that late state. Conditional fitted coefficients remain
diagnostics, including the negative raw K at that setting, rather than a
measurement of negative surface tension.

For the mirror active seeds, r=0.5, q=0.04142 has four parents at each of
R=768 and R=1280, all with larger final equimolar radii and no extinctions.
At r=0.9, q=0.04492, all four parents at each of R=384 and R=640 become
exactly absorbing. These are different parameter settings, not a matched
comparison of transition order. The 624 frozen prediction tests are also
complete. The remaining activity-drift prediction errors exceed estimated
finite-clone sampling error; the present closure does not establish a
quantitative mechanism or a validated stochastic field equation.

At 08:01 Eastern, ten H200 workers were running across three follow-ups:
four for r=0.75 size/duration confirmation, two for the controlled nucleation
backgrounds, and four for the larger full-refresh comparison. Their watchers
are active. The background workers started at 07:51:59 and are expected to
finish the control stage around 08:45--09:10; the 40 droplet/front tasks remain
withheld until every control is scientifically reviewed. The full-refresh
size workers started at 07:52--07:53, with a provisional completion window
around 10:15--11:00 if continuation allocations start promptly. These are
runtime estimates, not scheduler guarantees. Further bounded worker waves
resume existing checkpoints and do not add parameter settings.

The first full-refresh L=8192 control group, q=0.036475, completed all eight
parents by 08:17 Eastern. All pass the activity screen, with final activity
0.120--0.150 and last-quarter changes between -5.8% and +1.8%. Nevertheless,
the mean domain-scale crossing grows from 143 to 170 to 205 to 212 sites
across the four quarters; two parents reach 300 and 387 sites. The paired
first-to-last increment is 69 sites, with an exploratory parent-bootstrap
interval [16, 137]. The final mean exceeds the independent four-parent
L=4096 comparison by 71 sites, interval [9, 142]. These small-sample intervals
are descriptive; neither comparison establishes an asymptotic scaling law.
The growing spatial order prevents treating this group as established
stationary active bulk despite its passing activity screen. Fronts and the
two higher-q groups continue under the existing plan. The reviewed compact
snapshot is retained in `refresh_size_full_L8192/control_review_snapshot`,
with all 16 completed outputs verified and the remaining 40 explicitly pending.

Size worker 24371727_1 exited cleanly at 08:13:22. Its unfinished L=16384
bulk trajectory retained a validated-size checkpoint at sweep 1,599,999,
released its claim and had no failed marker. Continuation array 24381685
was submitted only after that terminal state was verified; the three other
original size workers remain active.

All eight L=8192, full-refresh q=0.036475 fronts finished by 08:36 Eastern.
Their primary mean absorbing-front velocity is +2.01e-4, with parent interval
[5.72e-5, 3.24e-4]; seven of eight individual primary slopes are positive.
The constant-reference and local-reference group intervals are also positive.
Every planned front has a usable interval under the original first-exit rule.
This establishes a finite-time direction under the measured protocols, while
the spatially aging bulk controls still prevent a stationary-coexistence claim.
The independently saved `front_review_snapshot` verifies all 24 completed
outputs. Its front montage includes every parent and its paired bulk control.
`bulk_montage.py` additionally shows every completed unseeded control at the
four time quarters, with actual physical times and a common spin-color scale.

The completed full-refresh L=8192, q=0.03649 comparison has eight passing
controls, final activity 0.143--0.152, and mean domain-scale crossings
111, 115, 119 and 121 sites. Its paired first-to-last increment is 10.7 sites,
with an exploratory parent interval [-1.9, 22.3]; this permits modest aging
and does not establish stationarity. All eight fronts have usable intervals.
Their primary mean absorbing-front velocity is -1.62e-4, interval
[-2.98e-4, -4.05e-5], and the other two reference intervals are also negative.
Six individual primary slopes are negative and two positive. The paired change
from q=0.036475 is -3.62e-4, interval [-5.62e-4, -1.76e-4]. The two q settings
therefore bracket a finite-time front reversal with consistent reference signs.
Because the lower-q controls age spatially, this does not establish a stationary
coexistence bracket or transition order. The q=0.03650 trajectories remain part
of the existing plan; no additional q grid has been submitted.

## Nucleation backgrounds passed; production released

All eight new r=0.75, q=0.04349 controls completed by 08:46 Eastern on
November 24. Final activity is 0.2337--0.2363 and all last-quarter changes
are below 0.5% in magnitude. Mean domain-scale crossings at the four quarters
are 61.4, 61.3, 59.4 and 59.9 sites. The paired first-to-last change is
-1.50 sites, with exploratory parent interval [-3.12, 0.30]. Final
1024-block magnetization squared is 0.0037--0.0051. All eight map sequences
remain finely mixed, without the growing large patches seen in the lower-q
full-refresh controls. These observations support a persistent background over
the planned four-million-time-unit window; they do not prove asymptotic
stationarity or transition order.

The completed background stage passed the compact audit for all 16 outputs
and the remote audit for 16 final and eight initial checkpoints, unchanged
validated binaries, and quiescent completed outputs. The original 56-task
manifest is still incomplete. Its review evidence is frozen under
`calibrated_nucleation_r075/background_review`, with the explicit decision in
`background_release_review.json` saved before production submission.

Array 24385911 releases only the `calibrated_nucleation` role: the original
32 droplets and eight flat fronts, on four two-hour checkpointed workers.
The estimated runtime is 2--3 hours after all four workers start, plus queue
delays; bounded continuations remain possible. Radii, parameters, parent
denominators, fitting windows and the independent front comparison are unchanged.

These droplets and fronts are cut from the original q=0.04389 preparations
and then quenched to q=0.04349; they are not cut from the final target-q
control checkpoints. The prescribed late curvature window starts at 15% of
the total duration (about 600,000 physical time units), after the observed
bulk relaxation, and the flat-front window starts at one quarter. Initial-radius
fates therefore describe this seeded-quench protocol. They should not be
identified directly with a stationary critical seed radius; any late-time
curvature inference must use the measured instantaneous radius and retain
the early unresolved seeds. This interpretation leaves the frozen protocol
and fitting rules unchanged.

## Prespecified curvature sensitivity and last refresh controls

All eight R=512, r=0.75 droplets cross below the prescribed R=220 fitting
cutoff; only one provides eight late-time points. The cutoff is not exact
extinction. A sensitivity plan was frozen before any complete eligible
curvature fit was available (`curvature_sensitivity_plan.json` in the stage).
The original arithmetic-mean-radius fit remains primary. An additional fit
uses the OLS slope of the time integral of R as its effective radius, which
matches the integrated deterministic law d(R^2/2)/dt = a R - K. A third fit
uses that estimator only for whole initial-radius groups with usable slopes
from every planned parent. All variants retain the original windows and
require at least three initial radii and eight trajectories. Parent resamples
are paired across estimators and, when available, independent flat fronts.
Known radial ODEs validate the finite-window calculation and convergence;
unfinished groups cannot become eligible. These checks address estimator
sensitivity, not residual stochastic-radius bias or surface tension.

All eight full-refresh L=8192 controls at q=0.03650 also completed. Their final
activity is 0.1454--0.1547 and last-quarter changes are between -0.59% and
+2.18%. Mean domain-scale crossings are 108, 116, 109 and 106 sites across
the four quarters; the paired first-to-last change is -1.7 sites with parent
interval [-12.3, 10.0]. The independent L=8192-minus-L=4096 final difference
is -6.7 sites, interval [-17.5, 4.5]. All parent map sequences were reviewed.
They show persistent mixed structure without a common domain-growth trend
within this window. These finite measurements do not prove asymptotic
stationarity. The last eight fronts remain pending under the existing plan.

For interpretation only, an Ito radial model
`dR = (a - K/R) dt + sqrt(2 D(R)) dW` would give area-variable drift
`d(R^2/2)/dt = a R - K + D(R)`. Thus even the integrated-radius estimator
need not identify the deterministic curvature coefficient independently of
radius fluctuations. The measured radius is also a noisy density-deficit
proxy. No radial diffusion law is established here, so a fitted intercept
must remain an effective finite-window growth diagnostic rather than a
thermodynamic surface-tension measurement.

The larger full-refresh stage finished all 56 tasks by 10:02 Eastern on
November 24. Compact outputs, all 56 final and 48 initial checkpoints, and
the unchanged validated build passed their final audits. The watcher completed
analysis and exited. At q=0.03650 all eight primary front slopes are negative:
mean -2.54e-4, parent interval [-3.61e-4, -1.50e-4]. Both alternative density
references also have negative group intervals. Every front has 61 valid fitting
points and no first-width exit. The independent L=8192-minus-L=4096 velocity
difference is +1.26e-4, interval [-1.04e-4, 3.68e-4]; this does not establish
size convergence. The three settings retain a finite-time reversal bracket
[0.036475, 0.03649], with the lower-q spatial aging preventing a stationary
coexistence or transition-order conclusion. No new grid has been submitted.
Full evidence is in `refresh_size_full_L8192/completed_scientific_review.json`.

The controlled R=1024 nucleation group is also complete. All eight final
radius proxies are smaller than their initial values; three cross below the
prescribed R=220 cutoff, and all eight have a usable late slope before any
exit. Every parent map was reviewed. Rough persistent cores remain in five
parents, while the other three lose their resolved cores. Together with the
R=512 results, this establishes shrinkage in these two seeded-quench groups;
the larger radii and flat fronts remain pending.

## Exact finite-system constraint on an r=1 endpoint mechanism

For the original campaign's q range [0.032, 0.065], w(0)=0 and every
w(j), j=1,...,8, lies strictly between zero and one (range 0.0625--0.75).
For a fixed configuration, a flip mask has probability
`product_i (r*w_i)^f_i * (1-r*w_i)^(1-f_i)`. Its support is therefore the
same for every 0<r<=1: sites with w_i=0 cannot flip, and all choices at
other sites have positive probability. The no-flip self-loop also remains
possible at r=1. Hence full synchrony does not introduce a new finite-system
transition-graph constraint or deterministic periodic class in this parameter
range. This exact observation does not exclude a collective singular endpoint
in the thermodynamic/long-time limit; it restricts explanations of such an
endpoint. It is not evidence for either transition order and is not presented
as a literature novelty claim.
