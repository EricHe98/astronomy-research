# Kepler-34 and Kepler-35 · Two planets and the changing rhythm of four suns

Each of these planets circles two stars. From Earth we see one star cover the other, then watch them swap roles. The time between those two eclipses tells us which way the stars’ oval orbit points. A planet’s gravity can slowly turn that oval. So can Einstein’s gravity, even if the planet weighs nothing.

**Established · The interval shortened in both systems.** By the last 2024 TESS season the second eclipse came **14 ± 1 minutes** sooner in Kepler-34 and **7 ± 2 minutes** sooner in Kepler-35 than a fixed orbit fitted to Kepler would predict. Relativity alone predicted about 5½ and 1 minute. Including the known planets predicted 15½ and 6½ minutes. TESS tested numerical forecasts made from earlier Kepler observations. An independent ground survey favors the planet calculation in both systems.

**Probable · The known planets account for most of the extra turn.** The measured changes also agree with shorter timing wiggles from the same planets. This lets us check their masses without finding another transit of either planet. The most serious limitation is that another, unseen gravitational pull could contribute to the slow turn.

**Suggestive · A second effect in Kepler-35.** Both kinds of eclipse appear early in TESS even after allowing for the planet. This could happen if the entire pair were speeding toward Earth. **The independent checks failed to establish that interpretation.** Ground timings fit slightly better without the extra drift. Keck spectra lack the precision to decide. A single change in the binary period fits the space data at least as well. There is no detection of a third star or another planet here.

![The two binary orbits turn. By 2024 both systems have shorter waits between eclipses than relativity predicts. In Kepler-35 both eclipses also arrive earlier than the Kepler fit, but the independent tests do not establish acceleration.](eclipses.png)

*A shows the geometry from above, with exaggerated rotation and stellar sizes. We watch along the arrow. B and C use the same scale. The dots show the difference between eclipse types in each season with the revised errors. D separates their shared timing change, conditional on the fitted planet term. Points are quarter or season means with the larger of propagated and scatter errors, nudged horizontally for clarity. The green shading shows the formal common slope and curvature uncertainty at fixed reference. The dashed alternative fits one change in period. E compares single-night Keck velocities with the 2011 mean. The band is the one-error prediction recorded before checking those velocities.*

## What was already measured

| Earlier work | Earlier result | What this test adds |
|---|---|---|
| [Welsh et al. 2012, Nature, supplementary Tables 1–2 and §8](https://arxiv.org/pdf/1204.3955) | Found both planets. In early Kepler data the primary eclipse period exceeded the secondary by 4.91 ± 0.59 and 1.89 ± 0.48 seconds. | Independent period search, then timing through quarter 8 gives 4.62 and 1.70 s. Test the accumulated effect in another instrument a decade later. |
| [Spalding & Orosz 2024, DPS 402.03](https://baas.aas.org/pub/2024n8i402p03/release/1) | Already combined Kepler and TESS on Kepler-34, Kepler-16 and Kepler-1647. The abstract gives no event table. | Compare fixed competing predictions for both Welsh systems, including Kepler-35. |
| [Esmer & Daylan 2025](https://doi.org/10.3847/1538-3881/ae0f9e) | A survey of TESS eclipse timing variations lists both known transit discoveries. | Use the changing interval between opposite eclipses to isolate the slow turn. |
| [Abdul-Hadi 2026, Fig. 3 and public times](https://doi.org/10.5281/zenodo.25341323) | Already plots Kepler-35 primary and secondary times through the 2022 TESS season. | Our median offsets from method A for 7 and 8 shared TESS events are −0.1 and −13 s. We extend the comparison through two 2024 seasons and subtract the planet prediction. |
| [Jurado et al. 2025, AJ 169, 127](https://doi.org/10.3847/1538-3881/ada5f5) | Long-period companion constraints of 0.12 and 0.13 solar masses at about 52 and 55 years under circular, coplanar assumptions. | Test an explicit velocity prediction from the timing residual with their velocities and our separate reduction including 2018. |

This is a measurement on known planets. **Priority for this particular comparison is unresolved.** The [journal](JOURNAL.md) records the search, decisions and changes made after seeing the measurements.

## What the timing implies

| Physical quantity | Kepler-34 | Kepler-35 |
|---|---:|---:|
| Distance from Welsh et al. | 4,890 light-years | 5,370 light-years |
| Stellar masses in Suns | 1.048 + 1.021 | 0.888 + 0.809 |
| Stellar radii in Suns | 1.162 + 1.093 | 1.028 + 0.786 |
| Binary period and eccentricity | 27.796 d, 0.521 | 20.734 d, 0.142 |
| Planet period and radius | 288.82 d, 0.764 Jupiter | 131.46 d, 0.728 Jupiter |
| Published planet mass in Jupiters | 0.220 ± 0.011 | 0.127 ± 0.020 |
| TESS interval scale relative to the predicted planetary contribution | 0.86 ± 0.07 | 0.97 ± 0.25 |
| Kepler short-period scale after removing separate linear trends | 0.84 ± 0.10 | 0.89 ± 0.19 |
| Equivalent mass from TESS under those orbits | ~60 Earths | ~39 Earths |

The last row multiplies the published mass by the TESS scale. Changing mass by ±20% in the integration verifies local proportionality. The timing errors alone translate to about 5 and 10 Earths. Alternate photometry and fit windows span **60–67 and 39–46 Earths** in central value. Allowing stellar distortion would lower them slightly. A full mass estimate would require fitting the transit shapes, orbit and velocities together. The short-period test reuses Kepler and the discovery elements.

## Methods and error budget

**Sample and clocks.** These are the two systems announced together, selected before light-curve retrieval. A search without a supplied binary period recovers 27.79586 and 20.73370 days. We use quality-zero simple aperture flux, BJD TDB at mid-exposure. A limb-darkened two-star overlap model is integrated over each cadence. Fit local flux, slope, depth and time, requiring both flanks and baseline on each side. Of 105 and 141 Kepler long-cadence opportunities, 88 and 119 pass. Of 18 and 26 TESS two-minute windows with usable points, 17 and 24 pass. [Event table](timings.csv) includes the sampled failures. Faster cadences share the observations.

**Prediction.** Integrate the three bodies from the published instantaneous elements, including the leading relativistic correction to the stellar orbit and light travel within the system. Repeat without planetary gravity and with both effects switched off. Fit two eclipse origins and a common slope to Kepler separately for each forecast. Subtract the reference without either effect. Within each TESS season take the weighted secondary result minus the weighted primary result. A shared delay then cancels. The five rows below are the revised comparison, all in seconds. Negative means a shorter wait.

| TESS sectors | Kepler-34 observed | Relativity / with planet | Kepler-35 observed | Relativity / with planet |
|---|---:|---:|---:|---:|
| 14–15 | −466 ± 119 | −207 / −574 | −72 ± 150 | −43 / −239 |
| 40–41 (41 only for Kepler-34) | −754 ± 123 | −258 / −716 | −245 ± 119 | −53 / −295 |
| 54–55 | −738 ± 69 | −281 / −792 | −325 ± 153 | −59 / −325 |
| 74–75 | −768 ± 75 | −319 / −867 | −408 ± 168 | −67 / −370 |
| 81–82 | −830 ± 70 | −333 / −932 | −445 ± 121 | −69 / −382 |

**Calibration.** Initial injections into ten field stars assumed much deeper eclipses than TESS saw, especially in Kepler-35. We repeated them in the actual targets away from eclipse, at their observed depths. One Kepler-35 secondary spanned a change of aperture. Giving each sector its own baseline moved its fitted time by 34 minutes. We kept the original comparison below. The revised errors take the larger calibration scale, add 25 s per seasonal interval for shared offsets and check whole-season deletions. No point was removed for disagreeing with a forecast.

| Comparison on five seasons | Kepler-34 | Kepler-35 |
|---|---:|---:|
| Frozen χ², relativity alone → with planet | 189.55 → 6.56 | 42.07 → 4.62 |
| Revised χ², same comparison | 151.21 → 5.43 | 19.51 → 1.74 |
| Smallest revised improvement leaving out a season | 96.89 | 8.36 |
| Simulated passes without planet, revised | 0/16,384 | 16/16,384 |
| Simulated passes with planet, revised | 16,384/16,384 | ~13,970/16,384 |

The screen required improvement ≥9 overall, positive improvement in every deletion and a scale more than three empirical errors above zero. Both pass. These simulations recycle a limited set of backgrounds. Even doubling the larger simulated null fraction for two targets gives about 0.002, **a calibration diagnostic** with no claim to that precision on the sky. A separate calibration using full timing profiles instead of local curvature gives gains of 137 and 18. Real spots crossing an eclipse can skew it differently from a synthetic one.

**Independent check.** In a retrospective comparison, the Zwicky Transient Facility (ZTF) contributes 119 and 121 samples near eclipse across 2018–25. Holding the two Kepler forecasts fixed and refitting only eclipse depths, adding the planet lowers the robust cost by 23.4 and 9.7. Every year deletion favors the same model. The fitted scales are 0.92 ± 0.23 and 1.48 ± 0.46. Sparse sampling makes the second estimate particularly sensitive to eclipse shape.

## What could overturn the interpretation?

**Could the stars turn their own orbit?** Even assuming aligned spins at 5 km/s and stellar structure constants of 0.01, tides and rotation together give about 4.3% and 1.6% of the relativistic turn. Those estimates depend on spin alignment. A different, smoothly turning orbit could fit the seasonal intervals. Yet after fitting a separate slope to each eclipse type in Kepler, adding the planet’s short oscillations reduces χ² by 68.6 and 21.0 for one scale each. A different companion model would need to explain those wiggles too.

**Is Kepler-35 accelerating?** Fitting one shared curvature to the space timings would imply −30 ± 4 m/s each year, or an apparent period loss of 0.18 s per year. Changing the fit and flux product moves the central value to −26 through −31. A period step of about −3.45 s near the end of the mission gap fits comparably well. The separate ZTF test recovers only **0.34 ± 0.33** of the forecast change. Its cost rises from 70.8 to 74.1 with the curved clock. Keck gives −0.13 ± 0.44 km/s over a decade versus −0.30 predicted. A positive velocity trend printed by Jurado et al. also warrants caution about its units and calibration, detailed in the journal. Long-term acceleration, intrinsic period changes and timing bias remain unresolved.

## External Handoff

1. William Welsh and Jerome Orosz’s San Diego State circumbinary group could check the two interval forecasts against full joint orbit fits.
2. Patricia Spalding and collaborators could compare the Kepler-34 timings with the DPS analysis.
3. The BEBOP team at Birmingham could assess a two-star velocity campaign on Kepler-35 using stable, simultaneous calibration.
4. Obtain repeated spectra near both velocity extremes and complete primary and secondary eclipses on several nights per year.
5. A continuing early drift with matching velocity change favors motion. A stable new period or filter-dependent shifts would favor alternatives.
