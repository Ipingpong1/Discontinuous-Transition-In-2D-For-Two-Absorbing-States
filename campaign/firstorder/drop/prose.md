**Seeded droplets (test 5).** Discs of an absorbing state were cut into stationary states of the
active phase and the runs continued with new seeds; the radius of each droplet was followed for
0.6e6 to 5e6 steps (`analyze_drop.py`; tables below; figures `drop/fig_drop_fates.png`,
`drop/fig_drop_radius.png`, `drop/fig_drop_law.png`, pictures `drop/fig_montage_*.png`).

1. Below the reversal a droplet heals when it is small and grows when it is large.  Droplets that
   are larger at the end of the run than at the start, by seeded radius (most of the others have
   vanished, see the table):
   - q = 0.04588: FATES88
   - q = 0.04590: FATES90
   - q = 0.04592: FATES92
   - q = 0.04593: FATES93
2. The radius at which the fate changes grows towards the reversal: about 300 sites at
   q = 0.04588, about 450 at 0.04590 and about 2000 at 0.04593.  At q = 0.04592 the change is
   spread over 700 to 1500 sites and the counts scatter from lattice to lattice (list above): the
   first four droplets of radius 1200, all in one lattice, shrank (1 of 4 grew) where the law of
   point 5 predicts slow growth; a second lattice, run for that reason, gave 4 of 4.  At the
   critical radius of that law the droplets are marginal: the mean of (dA/dt) / 2 pi is MARG90
   for the droplets seeded with radius 450 at q = 0.04590 and MARG92 for radius 900 at
   q = 0.04592, against -0.06 to -0.09 for the smallest and +0.2 to +0.3 for the largest droplets
   of the table.  Of the droplets of radius 700, R70090 grow at q = 0.04590, R70092 at
   q = 0.04592 and R70093 at q = 0.04593.
3. At the reversal and above it no droplet grows, whatever its size: ATSTARTEXT
4. The droplets are not smooth discs.  They wander, change shape, merge with the small absorbed
   patches that the active phase forms by itself (radius up to 270 at q = 0.04590, 120 at
   q = 0.04594; `patches.py`), and their radius moves by tens of sites within 1e5 steps, so near
   the critical radius the fate of one droplet is a matter of chance.  The scatter of
   (dA/dt) / 2 pi among equivalent droplets is about 0.066 whatever the radius; statements about
   a radius therefore rest on counts and means, not on single droplets.
5. One law describes all of it.  With the front of a droplet of radius R advancing at
   a(q) - D / R and a(q) = s (q* - q), the mean rates of NDROP droplets (radius 200 to 5000) and
   the speeds of NBAND flat fronts are fitted by s = SVAL, q* = QSVAL, D = DVAL (`fit_drop.py`).
   The flat-front speed of this fit agrees with the planar fronts of campaign/v2, which were
   measured in another way (strips from random initial states on 8192^2: slope 7.6, zero at
   0.045938).  The critical radius D / [s (q* - q)] is RC88 sites at q = 0.04588, RC90 at 0.04590,
   RC92 at 0.04592, RC93 at 0.04593 and diverges at q*.  The coefficient D is smaller than the
   0.207 that campaign/v2 found for active droplets far above the reversal (q >= 0.0468).
6. Mirror test above the reversal (active droplets in the absorbing phase): ACTIVETEXT

**Quenches (test 4).** Stationary states of q = 0.04596 on 16384^2 sites were run at lower q
(`analyze_quench.py`, `fit_rate.py`, figure `drop/fig_quench.png`).

1. For q <= 0.04588 the active phase ends by nucleation and growth.  Compact droplets of both
   absorbing states appear at random places and grow until they meet.  The bond density of the
   active phase outside the droplets stays at one value (0.2659 at q = 0.04582 to 0.2802 at
   0.04588) while the absorbed part of the lattice goes from 3% to 70%: two phases, each with its
   own density, side by side.  The Avrami exponent of the area in droplets is AVRANGE (3 for
   a constant nucleation rate and a constant front speed in two dimensions; the curvature term
   slows small droplets).
2. The rate at which droplets of radius above 300 appear falls from RATEMAX per site and step at
   q = 0.04582 to RATEMIN at q = 0.04588, the two states of a q agreeing within their counting errors (table), and follows
   ln(rate) = c - B / (q* - q) with
   B = BVAL, chi^2 = CHIVAL (weights from the droplet counts; the same within errors for
   radius thresholds 200 and 500).  This is the classical form for two dimensions, where the cost
   of a critical droplet is proportional to its radius: ln(rate) = c - KVAL R_c.
3. Extrapolated, the law gives E90 droplets in a run of 1e7 steps on 16384^2 sites at
   q = 0.04590 and E92 at q = 0.04592.  Q90TEXT

**What this adds.** Between about 0.04588 and the reversal the flat front moves in favour of the
absorbing phase, yet the homogeneous active phase stays (at q = 0.04590, in 5.4e15 site-steps,
one spontaneous patch passed the critical radius and healed and one droplet is above it at the
end), heals an absorbing droplet smaller than a critical radius and is consumed by a larger one.  That is metastability behind a nucleation barrier, measured from three sides that
agree: the fates of seeded droplets, the growth law with its diverging critical radius, and the
spontaneous nucleation rate with its exponential dependence on 1 / (q* - q).  A continuous
transition has no such threshold: above its critical point the active phase invades absorbing
regions of every size.  The reversal itself comes out of the pooled fit as q* = QSVAL, the same
point as the zero of the planar front speed.

**Limits.**
- The droplet counts are small (2 to 20 per point) and the intervals are from a bootstrap over the
  runs; droplets of one lattice share the background state.  The error of q* is statistical; it
  assumes a(q) linear in q and D independent of q over 0.04588-0.04596.
- Droplets in one lattice are 500 to 2700 sites apart at the start (6 to 30 correlation lengths)
  and closer once they have grown; at q = 0.04588 and 0.04593 the background state is a stationary
  state of the neighbouring q.
- The second fit (integrated law fitted to the final radii) gives D = DFATE instead of DVAL; its
  bootstrap is unstable because fates near the critical radius are random.
- The rate law rests on RATERUNS runs at six values of q (two states each), and the count of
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
