# Kepler-9 · Two planets probably cross the same side of their star

Imagine two near-parallel paths across a glowing disk. Did the planets pass on opposite sides of its center, or did both pass on the same side? **Probable same side** for the two giant planets of Kepler-9. Two orbital fits predict almost identical transit times. They disagree about how long each planet spends in front of the star. Kepler's measured durations favor the same side, and so do two later nights at the Nordic Optical Telescope across every tested combination of transit shape and stellar shading.

**What this adds.** Published orbital solutions already imply this arrangement. A [duration study](https://arxiv.org/abs/2105.04318) instead describes opposite halves. Here we put a competitive opposite-side orbit alongside the published picture, test both on later observations and give a way to tell them apart. For **5 July 2027** they put planet c's transit centers only eight minutes apart but predict crossings of **about 3½ versus 4¼ hours**. The motion is relative to the center on the sky. Nothing here identifies the star's north pole.

**Limits up front.** The original TESS test was inconclusive. This follow-up uses archival measurements, with the literature's preferred solution already known. A third ground night switches sides under plausible assumptions. The two consistent nights share an instrument, and our orbits omit the much smaller innermost planet. Priority for this specific comparison remains unresolved.

![Same-side and opposite-side paths, the two planets’ Kepler durations, sensitivity on all three main ground nights and predictions for eight 2027 transits of c.](crossings.png)

*The disks show the first measured crossings, drawn together for comparison. The solid teal and dashed orange curves use Kepler alone. The range of dots in C shows model sensitivity. Several gray dots use the same data and assumptions. In D the shading propagates local orbital uncertainty and the dotted boundaries show the spread of refitted models. Both can underestimate the true uncertainty.*

## What was known

| Earlier work | Earlier measurement or interpretation | Comparison here |
|---|---|---|
| [Holman et al. 2010](https://doi.org/10.1126/science.1195778) | Discovery of the interacting giants, roughly 19 and 39 days | 64 b and 31 c crossings with usable edges. The times alone leave two competitive arrangements. |
| [Freudenthal et al. 2018](https://arxiv.org/abs/1807.00007), Table 3, set III | Joint Kepler and ground fit. Inclinations 88.936° and 89.180°, relative node −1.268°. Predicted c to stop crossing around 2052. | Reflecting our preferred initial elements into that convention gives 88.935°, 89.179° and −1.275°. Epochs differ. We test their geometry without adding ground flux to the orbital fit. |
| [Borsato et al. 2019](https://arxiv.org/abs/1901.05471), Table 3 | 88.982° and 89.188°, 43.4 and 29.9 Earth masses | Also same side. Both our branches have similar masses. |
| [Shahaf et al. 2021](https://arxiv.org/abs/2105.04318), §3.1 and Table 2, [Millholland et al. 2021](https://arxiv.org/abs/2106.15589) | Changes in minutes/year for b and c of +1.57 ± 0.28 and −4.69 ± 0.59, or +1.64 ± 0.30 and −4.58 ± 0.56, using earlier Kepler measurements | Same signs. Across our shape choices the quarter slopes are +0.70 to +1.09 and −4.17 to −3.02. The signs alone do not establish which side. |
| [Jin et al. 2026](https://doi.org/10.3847/1538-4357/ae74c9), Tables 3–4 | Forty timing solutions along a mass degeneracy | Releasing the elements from all 40 starting points gives two local geometries in our time **and** duration fit. Different measurements and constraints prevent a direct comparison of goodness of fit. |

## Why the length of a crossing helps

Gravitational tugs tip the two orbit planes. When one planet moves farther from the center, the other can move closer. On the same half of the disk, this shortens one path and lengthens the other. If the tracks straddle the center, the same tipping can shorten both. Speed matters too. Holding both path lengths fixed and using just the preferred orbit's changing speeds would give **−1.04 and +0.93 minutes/year**, the reverse of the measured trends.

| Physical quantity | Inner giant b | Outer giant c |
|---|---:|---:|
| Mean period from Kepler centers | 19.2459 d | 38.9511 d |
| Radius at the assumed stellar scale | 8.2 Earth radii | 8.0 Earth radii |
| Mass across full-span same-side refits | 43.1–44.3 Earth masses | 29.7–30.5 Earth masses |
| Preferred initial eccentricity | 0.0634 | 0.0682 |
| Mean first-to-last contact duration in Kepler | 4.243 h | 4.590 h |
| Measured change, equal-weight quarters | +0.89 ± 0.32 min/yr | −3.18 ± 0.32 min/yr |
| Predicted change over sampled visits, same side / opposite | +0.42 / −1.34 min/yr | −3.56 / −2.22 min/yr |

The host is a Sun-like star about 2,060 light-years away (simple inversion of the 1.582 mas Gaia parallax). We adopt 1.034 solar masses and 0.97 solar radii. The two orbital planes differ by 1.30° in the preferred fit and 2.03° in the alternative. Mass ranges show model sensitivity at fixed stellar mass. Omitting individual quarters gives mass scatter scales of 0.73 and 0.50 Earth masses before stellar uncertainty. The duration slope errors above also come from deleting quarters. Read them together with the shape ranges in the prior-work table. The model slopes use actual sampled visits rather than an extrapolated straight line.

## How we tested the two paths

**Kepler.** Find the deep dips without their individual times, link the two trains, and require both edges and baseline. Fit each retained dip with a free midpoint, duration, depth and local trend. Integrate over the 29.42-minute exposures, including the dimmer edge of the stellar disk. Use the published radius ratios and a mean-shape reference, then repeat with the shape estimated from Kepler alone and with short cadence wherever available. Fit a Newtonian star and two planets to 95 centers and 95 widths. Each model has 13 free parameters. Fit cost (χ²) sums squared residuals in units of the working errors, including 1 minute added in quadrature for timing and 4 for duration.

| Cost, lower is better | Opposite sides | Same side | Improvement |
|---|---:|---:|---:|
| Times at the two joint fits | 81.06 | 79.83 | 1.23 |
| Durations | 57.44 | 34.78 | 22.67 |
| Total, nominally 177 degrees of freedom | 138.51 | 114.61 | 23.90 |
| Predict each omitted quarter's durations, then sum | 62.98 | 36.63 | 26.36 |

Sixteen of 17 omitted quarters favor the same side on duration. Doubling both floors reduces the in-sample gain to 7.23. Keeping formal errors alone raises it to 117.10. We use neither as a detection probability. A separate injection test on the star's own out-of-transit data recovers the correct ordering in 64/64 schedules under **each** fitted orbit. These controls cannot reproduce occulted spots or discover an orbit omitted from the comparison.

**Other telescopes.** We scored all 13 [KOINet light curves](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/A+A/618/A41) on nine later nights. The three with both edges collectively sampled were selected for the main comparison before measuring their scores. The orbital elements stay fixed. Fit the published baseline terms and a nonnegative transit depth separately for each curve. The second score also lets each model shift the center by up to 30 minutes per night. Positive differences favor the same side.

| Night | Predicted length in minutes, opposite / same | Fixed-time gain | Free-time gain | Free-time range, 36 choices |
|---|---:|---:|---:|---:|
| 25 Jul 2015, b, four telescopes | 250 / 256 | 10.66 | 7.93 | −22.91 to +24.38 |
| 17 May 2017, c, Nordic | 265 / 255 | 15.39 | 12.26 | +4.30 to +17.58 |
| 16 Jun 2017, b, Nordic | 250 / 257 | 11.23 | 11.52 | +7.02 to +14.80 |

**The hardest objection is shared systematics.** The 2017 curves each have baseline on just one side. June's fitted depth is only 60% of nominal with 27 nuisance columns, rising to 81% with a straight line. Simpler baselines preserve the preference. The July result relies on a common clock across sites and nearly disappears or reverses with different limb darkening. Across 36 combined choices the total free-time gain ranges from **0.57 to 42.35**. In the most adverse case omitting one night reverses it. The six partial nights split. A separate 2016 plot fits a much deeper dip than expected. The [journal](JOURNAL.md) gives these failures, block tests and the low sensitivity of TESS. **Probable** applies to the relative paths in this family of orbits.

## How to overturn it

Time both ends of a complete transit of c. A duration near 4¼ hours in mid-2027 would challenge the preferred fit. A repeat near 3½ would strengthen it. In between, measure another epoch before choosing. Both columns of times use BJD TDB minus 2,450,000. Calendar dates are barycentric labels. Convert to the observatory clock before scheduling.

| 2027 | Same / opposite center | Same duration, hours | Opposite duration, hours |
|---|---|---:|---:|
| 28 May | 11553.642 / 11553.648 | 3.49 | 4.29 |
| 5 July | 11592.441 / 11592.446 | 3.46 | 4.29 |
| 13 August | 11631.256 / 11631.261 | 3.43 | 4.29 |
| 21 September | 11670.094 / 11670.098 | 3.40 | 4.28 |

For July, local orbit draws give middle 68% duration ranges **3.24–3.68 vs 4.11–4.42 h**. Full-span refits give **3.04–3.55 vs 4.06–4.38 h**. The center uncertainty scale is about 20 minutes on either branch, larger than their separation. The 2018 Table A.1 July prediction was 11592.4390 ± 0.0044 days. Check current timings and allow at least an hour of baseline beyond each possible contact plus timing margin. Fits trained on shorter spans missed some historical ground events by hours. These are conditional forecasts. The date when c might stop transiting remains **inconclusive**.

[Offline replay and data dictionary](REPRODUCE.md) · [Decision record, prior checks and adverse tests](JOURNAL.md)

## External Handoff

1. The Kepler Object of Interest Network (KOINet) could compare the two geometries using their full light-curve model.
2. Share the two initial states, the 2017 light curves and the predicted centers and widths with the observers.
3. Seek two complete c crossings with independent sites, minute cadence and uncertainty below ten minutes in duration.
4. Fit passband-specific limb darkening and spots, checking the baseline before and after each crossing.
5. If neither forecast works, include planet d and new transit times in a joint dynamical fit before revising the predicted disappearance.
