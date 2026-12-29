> **Why this stopped** — A small rise survived, but the reserved and combined strength tests both failed. A changing stellar surface or a neighbor can still imitate it.<br>
> Independent photometry resolving nearby stars and both edges across several rotations could establish whether gravity bends the light.

# HD 49798 · Suggestive brightening, inconclusive gravitational lensing

Every 37 hours, a hot star hides an X-ray pulsar. Half an orbit later the pulsar passes in front. Its gravity should bend enough extra starlight toward us to turn a small eclipse into a flash. **Does it?** TESS sees a small rise at the predicted time in both sets of observations. We cannot yet tell whether gravity or the hot star’s changing surface produced it.

**Suggestive brightening.** Across 59 usable crossings, the average fitted rise was **190 ± 60 parts per million** (0.019%). Both strength tests failed. The reserved 30 crossings reached 1.55 times their empirical uncertainty against a requirement of 2, and the combined measurement reached 3.15 against 4. The two later visits missed the star’s center. Priority is unresolved.

A repeatable flash would test light bending by a compact remnant in a tight orbit. Its height also depends on how much light the remnant blocks. A white dwarf and a neutron star differ here by about 20 parts per million, a third of our measurement uncertainty. **The remnant’s identity remains inconclusive from this test.**

![TESS brightens at the crossing time in both pairs of sectors. The filtered profiles are noisy, especially in the second pair. Two later detector footprints miss the star.](lens.png)

*The same fit removes smooth stellar variations from the data and from each prediction in C and D. This suppresses the center and produces negative shoulders even for a purely positive flash. The points are correlated. The vertical lines mark the predicted contacts. Panel B gives the fitted amplitude before this suppression. Panel F uses one intensity scale for all three 15 × 15 pixel fields.*

## The test and its limits

The X-ray clock supplied the sign of the conjunction, the period and the eclipse length independently of these optical data. The prediction uses a circular orbit. The X-ray eclipse is at phase 0.75, so the lens should cross in front at phase 0.25. In our recorded commit sequence, the test precedes the first measurement, which in turn precedes the reserved result. The second pair changes the photons, dates and rotational phases but shares the instrument, pipeline and stellar variability.

| TESS 120 s data | Usable / predicted in sector spans | Fitted rise (ppm) | Off-phase scatter | Half-sector error | Rise / larger error |
|---|---:|---:|---:|---:|---:|
| S6 + 7, Dec 2018–Feb 2019 | 29 / 30 | +210 | 63 | 63 | 3.31 |
| S33 + 34, Dec 2020–Feb 2021, reserved | 30 / 33 | +171 | 50 | 110 | 1.55 |
| All four | 59 / 63 | +190 | 46 | 60 | 3.15 |

**What makes this worth another look.** The strongest combined pulse on a diagnostic grid lands exactly at the forecast center and 72 min duration. A local test looking separately at the two edges gives +200 ppm entering and −172 ppm leaving. The pooled rise exceeds all 150 displaced controls. Passing the smooth tidal variation through the same fit leaks only 0.055 ppm. No single event carries the result. Removing one at a time gives +177 to +204 ppm. The opposite conjunction gives −52 ppm.

**The strongest objection is the star itself.** The 1.4038 d surface pattern changes during a sector. One of its harmonics slips past an orbital harmonic only once in 62 days. The reserved pair alone prefers a 48 min pulse, a third shorter and 12 min early. The improvement is small. Its weakest sector, S34, shifts from +90 to −42 ppm if the rotational terms are omitted. Across full-sector models with slowly varying rotation and 4–30 orbital harmonics, the pooled white-dwarf template remains positive at 1.35–1.80 times the prediction. These retrospective tests use the same light.

**Look at the same face of the star.** The star rotates once in 33.69 hours, about 3½ hours faster than the orbit. We compared each crossing with the views one rotation earlier and later. A stable patch should repeat in both views while the compact star has moved off the disk. The rise survives in all four sectors, but the first season gives +337 ppm and the second +158. The average, +243 ppm, is about twice the predicted +111 to +133 ppm through this test. Moving the comparison to two rotations gives +202 ppm. This retrospective check disfavors an unchanging surface pattern. The height and seasonal difference still make a pure lensing explanation uncertain.

**Sensitivity was low.** We injected a model white-dwarf flash at 150 other phases on the measured stellar background. It added a median 108 ppm. Only **7/150** rose above four empirical error scales, even before requiring the other gates. None of the unmodified controls did. These overlapping trials measure sensitivity to this particular background. They cannot calibrate a false-alarm probability for a feature locked to the orbit.

## What earlier observers measured

| Prior work | Published result | Comparison here |
|---|---|---|
| [Mereghetti et al. 2013, §3.3](https://arxiv.org/abs/1304.1653) and [Rigoselli et al. 2023, Table 2](https://arxiv.org/abs/2305.15845) | X-ray totality 4,311 ± 52 s, transitions 525 ± 49 s each. Orbit 1.547666 ± 0.000006 d. | The 71.85 min test uses totality. Using the midpoint of each transition gives an 80.6 min box and +180 ppm. At the full 89.4 min width the estimate falls to +121 ppm. |
| [Jeffery & Ramsay 2026](https://doi.org/10.1093/mnras/stag1667) | Same four TESS sectors. Rotation harmonics, tidal variation, and no visible eclipse in S33/34 at 94 ppm binned scatter. They discuss a ~20 ppm eclipse lasting 0.077 cycles and a shallower minimum reported by Schaffenroth et al. in preparation. | Light bending changes the expected sign. Totality spans 0.0322 cycles. Even a central crossing of a 1.08 solar radius star at this separation takes only ~99 min, versus 172 min for 0.077 cycles. We use the measured X-ray width. |
| [Mereghetti 2024 review](https://arxiv.org/abs/2412.18546) | X-ray energetics and spin-up favor a massive white dwarf. | Both trial radii remain plausible from the optical amplitude alone. No claim of a first optical signal. |

## Physical model and methods

| Quantity | Adopted value or prediction |
|---|---|
| HD 49798 / RX J0648.0−4418, TIC 170203297 | Gaia DR4 5562023884304074240, G 8.26, parallax 1.914 ± 0.011 mas, about 522 pc or 1,700 light-years |
| Hot subdwarf | 1.41 ± 0.02 solar masses, 1.08 ± 0.06 solar radii, 45,000 ± 1,000 K ([Krtička et al.](https://arxiv.org/abs/1909.12631), [Rauch & Strauß](https://arxiv.org/abs/2507.12912), X-ray orbit above) |
| Pulsar and orbit | 13.18 s spin, 1.220 ± 0.008 solar masses, inclination 84.5 ± 0.7°, projected relative semimajor axis 17.936 light-seconds. The radius, inclination and dynamical masses are linked. |
| Projected track and lens | Impact parameter 0.690 stellar radii, Einstein radius 6,225 km |
| White dwarf, radius 3,580 km | +116 ppm peak, +108 ppm through the estimator (+96 to +121 across the quoted stellar radius range) |
| Neutron star, radius 12 km | +139 ppm peak, +128 ppm through the estimator (+114 to +145 across that range) |

**Light bending.** For a large, uniform source the interior rise is approximately (2 R_E² − R_lens²) / R_star², with R_E² = 4 GM a sin(i) / c² at conjunction ([Agol 2003](https://arxiv.org/abs/astro-ph/0303457)). We integrate both images over the stellar disk, hide blocked rays, assume linear limb darkening 0.2 and average over each nominal exposure. A spherical optical surface and a sharp X-ray shadow are approximations. **Where is the optical edge?** Mereghetti et al. discuss an extended X-ray source or gradual absorption by a wind. In the first case a symmetric source puts the limb near the midpoint of each transition, giving 4,836 s between limbs rather than the 4,311 s of complete coverage. The same short fit would then recover only +71 ppm for a white dwarf. Its predicted local jumps there are +52 and −52 ppm, far below the observed +200 and −172. Even at 4,311 s the model gives only +102 and −102. The apparent extra light may include stellar structure or noise.

**Measurement.** Screen 65,272 finite, positive, quality-zero SPOC PDCSAP readings. Only 6,299 enter the local crossing fits. Require 60% coverage inside the box and 50% on each equal-length flank. Fit the cadence-integrated pulse simultaneously with an independent cubic around each event and 11 shared rotation harmonics per sector. Those fits use 78–82 nuisance coefficients per sector, so slowly changing stellar patterns remain a concern. Weight sectors by usable crossings. Use the larger of scatter across 150 control phases and the jackknife error from refitting after dropping each half-sector. Only four blocks underlie the reserved error. The error bars measure empirical scatter, with model sensitivities reported separately.

**Contamination.** A pulse map made from the individual pixels disfavors the variable 37″ away. Allowing separate sector amplitudes, a star 23″ away beats the target by 50.5 to 43.1 in pixel-fit gain. With one amplitude the order reverses (23.5 to 30.7). Several closer neighbors fall inside one TESS pixel. No unique localization follows. S61 caught about 5% of the usual aperture flux at the edge. S87 has blank pixels across the aperture. Neither supplies an independent test at the required precision.

[Decision log, prior checks and stress tests](JOURNAL.md) · [Offline replay and archive retrieval](REPRODUCE.md)

## External Handoff

1. Michela Rigoselli and Sandro Mereghetti (INAF) could update the X-ray clock and constrain the optical contact times.
2. C. Simon Jeffery and Gavin Ramsay (Armagh) could test whether the rotating surface reproduces both sharp edges.
3. Veronika Schaffenroth’s team could compare the precise phases and widths with their reported shallow minimum.
4. Hajime Kawahara’s self-lensing group could assess whether CHEOPS can cover repeated crossings with both flanks, aiming for ≤30 ppm on the stack. Check spacecraft gaps and crowding first.
5. Resolve the 23″ neighbor and sample control phases. Stable, nearly color-independent edges would support bending. A shift with stellar rotation or a flash on a neighbor would undermine it.
