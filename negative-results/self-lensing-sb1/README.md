> **Why this stopped** · Among 12,486 stand-alone Gaia DR4 single-lined binaries with mass functions of 0.02–0.15 M☉, all 200 repeating TESS brightenings failed physical lensing checks. Of these, 199 exceeded even generous lensing amplitudes. TIC 70301206 favored a displaced dip.<br>
> Higher-precision multi-year photometry (PLATO or deeper TESS stacks) or improved conjunction times from new velocities could improve sensitivity below roughly 0.7–1.0 parts per thousand.

# White dwarfs as magnifying glasses · no convincing new lens in 12,486 binaries

A white dwarf passing in front of a star can bend extra light toward us. We used the stars’ motion to predict when to look. **The search recovered both known lenses used as controls. Of 21,237 other binaries, 12,486 had at least two chances for TESS to catch a crossing. Of the 12,114 with usable discovery data, 200 showed apparent brightenings that repeated in withheld observations. None made a convincing case for lensing.**

In 186 cases a nearby dip fit the data better than a brightening or any other shape we tested. An eclipse can fool the search because it dims the starlight used for comparison. When the star returns to normal it looks unusually bright.

**The main limitation is sensitivity.** In the primary search, 48 of 6,835 binaries with two or more opportunities passed the repeat test. Counting all 48 as possible lenses gives a conservative, model-dependent **95% upper bound of 6.23%** on the fraction of primary systems showing pulses of one part per thousand (0.1%). A stricter check devised afterward leaves four possible signals and gives 1.14%. Neither number measures how many stars have a white dwarf. Most such companions would miss the face of the star or produce a much smaller signal. The shorter-period and fainter samples contribute to neither bound. **Only 29 of 2,304 simulated white dwarf crossings even reached 1 ppt** before limb darkening.

![Two known lenses, an eclipse masquerading as a pulse, primary recovery rates and the two most challenging rejected signals](pulses.png)

Blue circles and green diamonds show separate discovery and withheld observations. Shading marks the pulse window fixed from discovery. A and B show the controls. In C, compare open and filled points from the **same** exposures. Removing slow changes nearly erases the dip and leaves a peak where it ends. D shows recovery with the retrospective check. E and F share a brightness scale. The apparent pulse in E is about 26 times the predicted height. In F, the clearest feature is a deep dip just after the forecast window.

## What changed

| Earlier work | Previous result | Here |
|---|---|---|
| [Kawahara et al.](https://arxiv.org/abs/2612.16695) | Two lenses in a 14,344-target search. The spectroscopic selection required a mass function above 0.15 solar masses. | Require a stand-alone single-lined orbit without an Orbital or AstroSpectroSB1 solution, at 0.02–0.15 solar masses. No priority claim for individual targets. |
| [Rowan](https://arxiv.org/abs/2612.19298) | Independently found the 79.6-day lens TIC 272090787 through astrometry. | Count this star once as a control. Predict its pulse using only the spectroscopic orbit. |
| [Yamaguchi et al.](https://arxiv.org/abs/2410.13939) | Five Kepler lenses imply 1.1 ± 0.6% of solar-type stars have white dwarfs at 100–1,000 days. The inferred density is 20–100 times the astrometric estimate. | Only 927 tested primary systems reach 100 days, all at ≤400 days. At 1 ppt only 7/336 long-period injections recovered the right clock, versus 505/1,968 at shorter periods. |

The mass function is what the visible star’s speed and orbital period tell us about the hidden mass. A 0.6-solar-mass white dwarf seen edge-on around a solar twin gives 0.084 solar masses. This search reaches that regime. It does **not** settle the population discrepancy. In a physical injection experiment, only 9/2,304 trials recovered the right clock even with a crossing guaranteed. After weighting by the chance of a crossing we would expect only **0.28 recoveries** if every primary system followed that illustrative companion model. Inclination also affects selection as a spectroscopic binary, so this is a sensitivity illustration, not a field rate.

**Why the weak constraint?** Among draws with a defined white dwarf radius, the median predicted pulse was 0.099 ppt for the higher-gravity group and 0.006 ppt for the others. All nine physical recoveries came from just seven higher-gravity stars. At 100–400 days the last predicted crossing had a median timing error of 98 hours. For 742 of 927 binaries even one standard error exceeded the two-day search limit. Only **one physical pulse in 336 trials** was recovered in this period range, equivalent to about **0.015 expected detections** after allowing for alignment. That estimate rests on a single success. Precise new velocities and coverage of multiple crossings would matter most here.

## Where the 48 primary repeats went

The most favorable simple profile was a shifted dip in 44 cases, a sharp rise with a fading tail in two, a smooth variation in one and a centered pulse in one. These comparisons describe shapes. They do not identify every cause. **All 48** exceed a generous lensing brightness estimate even after subtracting three formal amplitude errors.

| TIC | Period (days) | Primary mass / radius (solar) | Edge-on companion mass (solar) | Expected / measured height (ppt) | Deciding evidence |
|---|---:|---:|---:|---:|---|
| 264171075 | 23.464 | 1.82 / 4.26 | 0.61 | 0.023 / 0.583 ± 0.042 | A roughly 1% dip in 32/32 usable aperture comparisons and five separate image cutouts. |
| 435309638 | 25.865 | 1.66 / 4.25 | 0.61 | 0.020 / 1.18 ± 0.18 | The same aperture check finds a 1.2% dip in five of five sectors. |
| 230052716 | 21.570 | 1.87 / 4.38 | 0.59 | 0.022 / 0.557 ± 0.072 | The only primary case where a centered pulse fit best. A fading pulse costs just 2.1 more in the descriptive fit. It fails the two-sided test. |
| 101574066 | 43.456 | 0.92 / 0.93 | 0.59 | 0.435 / 5.37 ± 0.46 | Closest to the generous ceiling. One baseline is in a roughly 1.5% eclipse in both epochs. |

For TIC 264171075 the 21 discovery and 18 validation events give a compelling-looking formal signal. Across the 17 and 15 usable public aperture comparisons the median central excess was actually **−0.42 and −0.48 ppt**. The processed flux gives +0.54 and +0.36 ppt. In the other five sectors, the image losing light is 0.03–0.46 TESS pixels from the target position. No Gaia source brighter than G = 20 lies within 27 arcsec of it. The location is consistent with the target, though it cannot exclude an unresolved neighbor. A fit to 46 individual Gaia velocities recovers 23.4636 days. The repeated feature falls more than ten days from periastron, disfavoring a tidal flash at closest approach. An accurate orbital clock can predict an eclipse just as well as a lens.

## Shorter and fainter binaries

After completing the primary search, we applied the same test to two more groups. The short-period cut requires a mass function of 0.04–0.15 solar masses. The fainter sample includes 1,131 stars under that cut and 1,635 at 20–400 days with the primary mass cut. Both groups use the same orbital quality rules as the primary sample.

| Extension | Selected | ≥2 nominal events | Scorable discovery | Sent to validation | Scorable validation | Joint passes | Balanced |
|---|---:|---:|---:|---:|---:|---:|---:|
| G < 13, 10 to <20 days | 3,538 | 3,401 | 3,325 | 600 | 571 | 92 | 15 |
| 13 ≤ G < 14, dwarf selection, 10–400 days | 2,766 | 2,250 | 2,202 | 521 | 491 | 60 | 9 |

Of these 152 repeats, 142 fit a shifted dip best, four a centered pulse, three a fading tail and three a smooth change. **Across both searches, 199 of 200 repeats were brighter than the generous lens estimate even after subtracting three formal errors.** This depends on the adopted stellar sizes.

The exception, **TIC 70301206** in panel F, has a 14.35-day orbit. Its apparent pulse is 1.29 ± 0.13 ppt against a nominal prediction of 0.14 ppt and a generous estimate of 1.09 ppt. Both events come from sector 91. In each, the center barely rises above the earlier starlight. The later dip makes it look bright by comparison. A displaced eclipse fits much better. No signal passed both the light-curve and physical checks.

## Primary methods and limits

**Sample.** [Frozen selection](sample.adql) and [assignments](split.csv) precede target light curves. Gaia DR4 supplied 31,427 rows before the mass cut. Require G < 13, period 20–400 days, significance >10, goodness of fit <5, positive parallax at >10 times its uncertainty and eccentricity <0.5. Of 14,933 unique binaries, 4,440 had no nominal conjunction in the footprint and 3,658 had only one. For 35 targets with two or more events in a single sector the test separates cycles only. No timing cycle occurs in both partitions. The primary decisions used 17,678 sector products or partition reads, including 1,542 cutouts. In 36 discovery and two validation records a sector was unavailable or unusable. These losses remain in the denominator.

| Primary stratum | Selected | ≥2 nominal events | Scorable discovery | Sent to validation | Scorable validation | Joint passes | Balanced |
|---|---:|---:|---:|---:|---:|---:|---:|
| log g ≥3.5, falling back to absolute G >2 if missing | 7,658 | 4,243 | 4,130 | 859 | 790 | 41 | 1 |
| Remaining stars | 7,275 | 2,592 | 2,457 | 159 | 131 | 7 | 3 |

**Timing.** Front conjunction is ν + ω = π/2 for the visible star, with velocity falling through the eccentricity-adjusted midpoint. Propagate Gaia’s correlated period, eccentricity, argument and periastron time into the conjunction and period covariance. For SLB5 a 17.16-day periastron error shrinks to 0.302 days near the reference epoch. The median final-event error across targets is still 28.6 hours. Use barycentric TDB times. Search only the 2.5σ ellipse, with endpoint shifts capped at the smaller of two days and 5% of a period. These caps lose sensitivity. [Journal](JOURNAL.md) records the grid, timing conversion and sector exceptions.

**Light.** Fit an exposure-integrated box at five durations from 0.5 to 1.5 times an estimated central crossing, clipped to 1.5–24 hours. Fit straight baselines 0.75–2.5 widths from center, requiring both sides and at least half the pulse. Use the larger of propagated point noise and the sector’s empirical scatter of same-width contrasts. These are screening errors. Stellar variability and an eclipse in a baseline can dwarf them. Require discovery significance ≥4, then ≥3 at the frozen time, period and width in reserved data, combined ≥6, heights within three combined errors. Missing data never change the split. The extra balance check requires the central median to clear **each** side by at least one third of the fitted height in both partitions.

**Controls.** IDs and approximate periods were known. No literature pulse times, inclinations or astrometric orbit parameters set either prediction. SLB5’s stand-alone SB1 yielded 1.025 ± 0.108 and 0.794 ± 0.064 ppt in discovery and validation. **SLB6 has no stand-alone SB1.** A blind period search of 31 Gaia velocities yielded 21.7058 days and TESS gave 0.251 ± 0.024 and 0.253 ± 0.022 ppt. This second recovery checks the sign and RV fit, not the catalogue covariance.

**Physics.** Solve the mass function at 90° using Gaia FLAME primary masses and radii, with photometric proxies where absent. At conjunction separation r, use R_E² = 4GM₂r/c² and [Agol’s large-source approximation](https://arxiv.org/abs/astro-ph/0303457), (2R_E² − R_WD²)/R₁², with a [cold white dwarf mass–radius relation](https://doi.org/10.1086/151568). For the generous comparison raise the primary mass by 50%, reduce its radius by 35%, remove occultation and allow a central brightness 1.5 times the disk average. This stress test is not a universal upper bound. No candidate reaches a credible mass and duration match. No white dwarf temperature or secondary eclipse is inferred.

### How often could we have seen one?

Inject a limb-darkened crossing into the observed flux of 512 randomly chosen higher-gravity systems and 256 others, three draws each. Vary impact parameter, correlated timing, stellar size and mass. Count only recoveries within half the injected chord. A phase scramble produced seven repeats and zero balanced repeats in 2,304 trials, of which 1,232 had scores in both subsets. Repeated trials share stars. Eclipses preferentially occur near the actual conjunction, so random phases underestimate this specific contaminant.

| Injected height before limb darkening | Correct clocks / 2,304 | Effective targets, original test | Conservative 95% upper bound | With retrospective balance check |
|---|---:|---:|---:|---:|
| 0.2 ppt | 14 | 44 | Unconstrained | Unconstrained |
| 0.4 ppt | 123 | 371 | 38.5% | 7.29% |
| 0.7 ppt | 336 | 998 | 10.4% | 1.85% |
| 1.0 ppt | 512 | 1,507 | 6.23% | 1.14% |
| 1.5 ppt | 673 | 1,977 | 4.51% | 0.83% |

Each column assumes the stated apparent height and the same incidence across the selected binaries. Multiply each stratum’s mean recovery by its two-event population and sum. The upper bounds use a lower recovery allowance at the **star** level and an upper count allowance, with no background subtraction. They count all 48 or all four possible positives respectively. At 1 ppt, restricting the balance test to ≥4 scheduled events gives 1.54%. The bounds apply separately at each height. They assume independent underlying systems conditional on these light curves. They cannot protect against a wrong physical population model. [Reproduction instructions](REPRODUCE.md) cover the offline verifier, per-source evidence and input hashes.

**What could change the conclusion?** A much smaller luminous star, an unresolved source supplying the variation, or a second instrument showing a genuine positive pulse could reopen a target. The larger limitation is sensitivity. A field abundance estimate would require a selection model for Gaia spectroscopy, inclination and stellar evolution, plus independent timing and much longer photometric coverage.

## External Handoff

- For the search and control recoveries, Hajime Kawahara’s Gaia–TESS self-lensing team.
- For the occurrence comparison, the Yamaguchi et al. TESS self-lensing occurrence team.
- Share the selection, assignment table, recovery ledger and figure together.
- Request independent aperture photometry before prioritizing any apparent lens.
- Neither search yielded a candidate recommended for registration or follow-up.
