# E0102 · Probable outward expansion at 3.3% per century in 124 bright patches of oxygen-rich debris

In the Small Magellanic Cloud, about 202,000 light-years away, Hubble caught the glowing wreckage of an exploded star spreading apart. We used the 2003 and 2013 pictures to predict where the bright patches would appear in August 2025. We could follow **124 of 127** through that last visit. **We did not recover the earlier fast-knot benchmark.** An automated search for bright patches and a visual search for moving knots can select very different gas.

**Established** — all 124 accepted patches move outward over 2003–25. **Probable** — this sample expands by about **3.3 ± 0.3% of its radius per century** at today's rate. Across 22 years the typical patch moved just under two camera pixels. A separate pair of cameras looking specifically at oxygen found a similar rate. We also stretched the 2003 image until its fine structure lined up with 2025. Even after masking the 129 selected peaks, the best stretch was **about 0.74% in 22 years**.

**Inconclusive** — our original question was whether one side still falls behind. We couldn't reproduce that pattern even in the older images. Nor can we date the explosion. At today's pace these features would take roughly **3,000 years** to get this far. If the gas has slowed, the explosion could have been much more recent. A shock can also light up a succession of different parcels of gas.

The practical consequence is for reconstructions of the explosion. Uniformly applying a rate inferred from fast knots puts these 124 patches too far out a decade later. The strongest objection is that we tracked different features. A specialist would want to follow the exact knots used for the published age and separate overlapping filaments by their velocities. **Priority unresolved.** [Morse & Smith, HST GO 17917](https://www.stsci.edu/hst-program-info/download/hst/pdf/17917/) proposed the three-epoch measurement. Here we test two specific forecasts using their public images.

![E0102 seen by Hubble, a moving patch, the 2013–25 motion against three predicted slopes and a comparison using independent cameras.](shell.png)

*NASA/ESA Hubble Space Telescope. A marks the failures and two useful extremes. B shows peak 1. Its radial displacement was 140 milliarcseconds (mas), compared with 126 for the slower scale and 219 for 1,738 years. The normalized cuts illustrate a two-dimensional fit. Peak 75, the fastest accepted over the long interval, moved 159 mas outward against 115 and 200. C shows individual measurements, including failed matches in grey. D includes spatial and instrumental errors. Three rows share images and the faster half is a subset.*

## What was known

| Source | Earlier finding | This test |
|---|---|---|
| [Finkelstein et al. 2006](https://doi.org/10.1086/500570), 12 cross-correlated regions in 1995 and 2003 | 1,966 ± 193 km/s, about 7 mas/yr from 60 ± 6 mas in 8.5 years. 2,054 ± 584 yr after revising the centre. The initial geometry gave 2,123 ± 644 yr. | Imposing their revised centre gives 0.326 per thousand years, close to the free fit of 0.330. |
| [Banovetz et al. 2021](https://doi.org/10.3847/1538-4357/abe2a7), ACS 2003–13 | 96 visually tracked knots, selected by blinking images beyond 8″, averaged ~8 mas/yr and gave 1,948 ± 395 yr. Of 45 selected for the centre, the fastest 22 above 8 mas/yr gave an upper age estimate of 1,738 ± 175 yr, assuming least braking. Motions were smaller at position angles about 90°–230°. | Early **mean** 4.21 mas/yr for 127 automatic peaks. No such lag here. Even the 22 fastest of ours in 2003–13 give 0.349 per thousand years in 2013–25. Applying their published radius and direction cuts to our automatic sample leaves 101 early matches, none above 8 mas/yr. The discrepancy with **both** earlier studies remains unresolved. |
| [Xi et al. 2019](https://doi.org/10.3847/1538-4357/ab09ea), Chandra 1999–2016 | The outer blast wave expands at 0.025 ± 0.006%/yr. Models give ~1,700 yr for uniform surroundings or ~2,600 yr in a stellar wind. | The oxygen patterns inside it give 0.0330 ± 0.0027%/yr. Different tracers can slow by different amounts. Both ages remain possible. |
| [Suherli et al. 2026](https://doi.org/10.3847/1538-4357/ae7d1e), MUSE | Multiple gas phases in a cavity around a candidate compact object. | The vector field fits poorly if forced to diverge from that object's **present** location. A moving remnant need not be at its birth site. |

## Methods and the two forecasts

[Design](JOURNAL.md#design-before-science-images) and [forecast lock](JOURNAL.md#forecast-lock--before-the-august-2025-images) precede the relevant analyses in our recorded commit sequence. We knew the published results. The translation solver got no speed or preferred direction. All three ACS visits use F475W, a wide filter containing both strong [O III] lines. Register on isolated field sources, reserve one in three matches to check the fit, select 129 compact 2003 peaks 6–22″ from the published centre and use F550M to avoid stars. In each image remove a smooth background and correlate 15 × 15 pixel patches, allowing brightness changes. Search ±5 pixels on both axes, ±7 for the full interval. Require coverage, contrast and correlation, never outward motion. Two early and three late matches failed. [Every position and shift](positions.csv) remains available.

Fit both velocity components as expansion rate times position plus, when allowed, a constant vector representing a shifted centre. Give each occupied 20° sector equal weight. The score is mean squared vector error in (mas/yr)² with a linear penalty above 1.25 mas/yr to limit outliers. Lower is better. The comparisons below use **fixed early predictions** on the same 124 later positions. The 2013 photons enter both intervals, so these are dependent tests with a new endpoint.

| Prediction for 2013–25 | Rate per thousand years | Error score |
|---|---:|---:|
| One rate about the published centre | 0.331 | 1.208 |
| Separate rates inside / outside 90°–230° | 0.347 / 0.320 | 1.186 |
| One rate about the early fitted centre | 0.338 | 1.698 |
| Uniform expansion over 1,738 yr | 0.575 | 6.524 |
| Uniform expansion over 1,948 yr | 0.513 | 4.710 |
| Uniform expansion over 2,600 yr | 0.385 | 1.632 |

**Primary · Inconclusive directional lag.** A lag would give a positive outside-minus-inside difference. The mean of sector medians of radial speed divided by radius gave −0.013 ± 0.043 early and −0.032 ± 0.035 later, per thousand years. There were 69 inside and 55 outside in the last comparison. The two-rate gain was just 0.021 ± 0.045. Neither the sign nor the size passed. The early centre shift made the forecast worse too.

**Secondary · Probable slower expansion.** We added this test after the early discrepancy and locked it before opening 2025. The early free-centre prediction improves on the two short clocks by 4.83 ± 0.46 and 3.01 ± 0.40. Both gains exceed three spatial errors even for the early faster half alone and for radii above 10″. The comparison imposes uniform expansion at each stated age. The gains omit the published ±175 and ±395 yr uncertainties. At the older edge of each quoted range the losses fall to 4.979 and 2.433. Extending the latter to 2,738 yr gives 1.397, close to our 1.208 and better than the early free-centre model. These are sensitivity tests on fixed clocks. None of the earlier authors required every bright patch to obey that assumption. In particular, the 2,600-year line illustrates constant speed, not Xi's hydrodynamic prediction.

### Does choosing particular knots set the answer?

We tried matching the whole pattern of bright filaments without following individual knots. In 16 areas with enough light, **all 16** matched 2025 better at 3.3% per century than at either faster rate. Excluding everything within 1″ of every initial peak leaves nine usable areas. Eight still prefer the slower scale to each faster one. The best fit in both samples is 3.4% per century. But let in pixels with more continuum light, which can include nearly stationary stars, and the off-peak fit falls to 1.1%. This [retrospective comparison](JOURNAL.md#stretching-the-images-without-matching-knots) tests the choice of features. It shares Hubble's images and says little about fainter, blended gas.

## Physical scale and error budget

| Quantity | Measurement or assumption |
|---|---|
| Distance and typical projected radius | Adopt 62 kpc. At the median 12.32″ the radius is 3.70 pc, about 12 light-years. |
| 2003–25 net motion | All 124 outward. Median speed 4.13 mas/yr, central 68% of features 3.09–5.27. At 62 kpc this is about 1,210 km/s (910–1,550), projected on the sky. |
| Free-centre rate per thousand years | 2003–13, 0.338 ± 0.027. Reserved 2013–25, 0.326 ± 0.028. Direct 2003–25, **0.330 ± 0.027**. |
| Different cameras and photons | 1995 WFPC2 to 2014 WFC3 through F502N, 75/129 matches, 0.322 ± 0.051. This narrower filter misses some fast gas. |
| Dependence on the centre | Relative motion of 887 wide pairs, 0.328 ± 0.013 spatial alone. Full fit places the centre 0.86″ west, 0.69″ north of Banovetz, within their 1.77″ uncertainty. The fitted centre varies by several arcseconds across data sets. |
| Physical interpretation | If radius grows as time to the power *m*, then *m* equals age times fractional rate. Ages of 1,700 and 2,600 yr need *m* ≈ 0.56 and 0.86 respectively. Both imply braking if the same gas is being followed. |

Take the larger jackknife error from deleting whole 20° or 45° sectors, including for pairs. For the long rate this gives 0.009 per thousand years. Add 0.025 in quadrature for alignment, scale and dilution (0.050 for the cross-camera comparison). These allowances are approximate. Imposed rates of 0.330 came back as 0.307–0.318. Withheld field stars show a median 3.5 mas mismatch in 2025, against ~90 mas for the shell since 2003. Treat **0.30–0.38** as a practical sensitivity range across extraction choices and possible dilution, equivalent to about 2,600–3,300 years. It is not a confidence interval on the age.

## What could overturn this?

1. **Different knots or changing light.** The exact coordinates of the earlier sample are missing from this comparison. Around 29 relatively clean arrow bases in the published map we still find a 4.72 mas/yr early median. One peak in the published example can reach 8.28 mas/yr depending on the fit. Spectroscopy that separates fast and slow structures at the same sky position could explain both studies.
2. **Stellar contamination or missed fast peaks.** Restricting to 36 cleaner areas gives 0.345. A separate smoothed continuum cut leaves 119 at 0.333. Accepting even the five bad matches gives 0.331. Increasing all later speeds by 10% still favours the slower forecast over either short clock. These checks cannot recover features that already faded before the first image or were never selected.
3. **Image alignment.** The wide-pair check cancels translation. Refitting the residual plate solution using only stars beyond 22″ leaves the long rate at 0.330. The two other cameras support the scale but disagree on the origin. We infer neither an exact birthplace nor a neutron-star kick.

[Methods, failed tests and prior-work audit](JOURNAL.md) · [Offline verification and archive rebuild](REPRODUCE.md)

## External Handoff

1. Jon Morse and Nathan Smith, HST GO 17917 — compare independent registrations of the August 2025 exposure set.
2. John Banovetz and Dan Milisavljevic's E0102 team — match the original 96 regions and the 22 fastest knots by identity.
3. Janette Suherli and Samar Safi-Harb's MUSE team — separate superposed oxygen components by Doppler velocity.
4. Paul Plucinsky's Chandra team — test both ambient-density histories against the optical pattern speeds.
5. HST observers — a later F475W visit could distinguish steadily moving peaks from a shock lighting up new gas.
