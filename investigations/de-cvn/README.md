# DE CVn · The eclipses arrive early, but the stars lack the predicted wobble

A white dwarf disappears behind a red dwarf every 8 hours and 44 minutes. In 2024 the eclipse came **almost six minutes early** against the 2010 timetable. One explanation was a giant planet tugging both stars toward and away from us. Their light would then take a little less or a little more time to reach Earth. The same tug should move them sideways.

**Established** · TESS measured the early arrivals. Gaia rules out the specific dark planet on the circular orbit proposed by [Han et al. (2018)](https://arxiv.org/abs/1811.08625). [Hustad (2026)](https://doi.org/10.5281/zenodo.25334203) already reported the Gaia result. We reproduce it and ask what else could fit both telescopes.

**Suggestive** · Keep just the proposed 11.22-year wave and re-estimate the binary’s underlying clock using observations through 2017. That recipe predicts five later TESS timings to **7.5 seconds RMS**, compared with 64 seconds for the smooth clock alone. It also works on a second set of ground timings. The wave’s exact shape matters. Even a better fit to the early data can give far worse predictions.

**Inconclusive** · An elongated orbit can hide much of its motion during Gaia’s observing years, especially if the binary’s own period changes too. The best such examples run into our allowed eccentricity limits. Gaia gives them almost no positive support. **An accurate eclipse prediction alone cannot establish this planet.** The most useful next measurement is a complete eclipse timed to ten seconds or better.

![An edge-on orbit would produce both a light delay and a sky displacement. The fixed wave predicts the later eclipse times, but 136 Gaia visits scatter around zero instead of tracing the predicted displacement. More elongated orbits reduce the conflict.](orbit.png)

*A* shows an illustrative orbit from above. *B* shows observed minus calculated eclipse time. Negative means early. Shading propagates the fitted clock error with the wave held fixed. *C* compares measured and required displacements along Gaia’s scan after fitting the same nuisance terms to each. *D* lets the orbit change to fit both datasets. The dashed line is a screening rule, not a confidence level.

## What was known and what changes

| Evidence | Earlier work | This test |
|---|---|---|
| Binary clock | [Parsons et al. (2010)](https://arxiv.org/abs/1005.3958) measured 0.3641393156 d. Han et al. inferred a period derivative of −3.35 × 10⁻¹¹ s/s and a 28.08 ± 5.01 s wave. | The same wave with a freshly fitted smooth clock gives −9.44 × 10⁻¹¹ s/s over the early data. Neither rate need be permanent. |
| Later eclipses | [Pulley et al. (2022), §3.7](https://arxiv.org/abs/2206.06919) found the published prediction failed. [Şimşir et al. (2026), Table 1](https://doi.org/10.55064/tjaa.1937418) add three timings through May 2024. | 103 well-covered TESS eclipses from 2019–24 test the wave separately from the smooth clock. |
| Sideways motion | [Hustad’s December analysis](https://doi.org/10.5281/zenodo.25334203) found a penalty of at least 459 in χ² at the proposed phase on 117 Gaia visits. [Baycroft et al., Table 4](https://arxiv.org/abs/2603.02198) forecast DR5 sensitivity. | +492 on the 117-visit cut, +412 on 136 visits. Requiring the **same orbit** to fit both clocks and sky positions costs +151 even after refitting a circular orbit, but +24.5 with eccentricity up to 0.6. |
| Alternatives | [Yates et al. (2026), Appendix A](https://doi.org/10.1093/mnras/stag358) use 23.1 years as a minimum timescale for stellar magnetic models. | A circular 23.1-year delay plus a changing inner clock costs +132 when forced onto the sky. The literature timescale itself is no orbital detection. |

The [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/overview/DE%20CVn%20b) lists a 4,098-day companion. An observer using that entry needs to distinguish a useful timing term from a measured orbit. **Priority remains unresolved** for the joint test. The [research record](JOURNAL.md) gives the checks, selection history, withdrawn work and unavailable material.

## Methods and evidence

### One timing experiment, five later TESS sectors

We measure seconds from BJD(TDB) 2452784.554043 + 0.3641393156 × E, with E the integer eclipse count. Fit 39 distinct eclipse epochs through 2017. Allow the epoch, period and a quadratic term to change. Then predict the other 19 retained ground entries and five sector means without refitting. The early wave was published using overlapping historical data. Later ground times were partly known to us. We reserved the TESS fluxes in our recorded commit sequence. This is an archival prediction test.

| TESS sector | Eclipses | Measured (s) | Curved local baseline (s) | Smooth clock only (s) | Smooth clock + Han wave (s) |
|---|---:|---:|---:|---:|---:|
| 16 | 17 | −230.7 ± 4.3 | −235.0 | −160.0 | −231.5 ± 11.0 |
| 22 | 11 | −242.4 ± 3.7 | −245.6 | −172.3 | −243.7 ± 12.0 |
| 23 | 22 | −246.0 ± 3.1 | −249.1 | −174.7 | −246.0 ± 12.1 |
| 49 | 26 | −287.6 ± 5.9 | −293.4 | −233.8 | −296.4 ± 16.9 |
| 76 | 27 | −356.2 ± 8.4 | −364.7 | −303.2 | −370.5 ± 22.7 |

The primary fit integrates a trapezoid over each two-minute exposure, with separate local slopes and depths. A curved baseline reduces the residuals and moves the center up to 8.4 s. We take the largest of that shift, the change with pipeline-corrected flux, a five-orbit block jackknife and 3 s. A different injected eclipse shape on real off-eclipse data gave biases up to 9.7 s. Treat differences of a few seconds cautiously. Sector 49’s 20-second sampling gives −292.0 ± 3.0 s on overlapping photons.

| Early fit | Early χ² | Later TESS RMS (s) | Later ground RMS (s) |
|---|---:|---:|---:|
| Quadratic alone | 176.3 | 64.3 | 69.8 |
| Same + published wave | 53.7 | **7.5** | **9.8** |
| Same + refitted wave height and phase | 35.0 | 52.9 | 49.1 |

Han’s Table 2 labels −1.22 × 10⁻¹¹ d as twice the quadratic coefficient. Read literally, the predicted Sector 76 shift is only −57 s. Using it as the coefficient gives −287 s. Only the literal version fails the prespecified two-year test after allowing the published errors to move together. The table above refits the polynomial for every model. Its uncertainties condition on the exact wave. Within the quoted one-error ranges for height, phase and period, a grid of 4,913 shapes gives TESS RMS **1–66 s**, median 15.6. An additional timing series checked afterwards includes an unexplained 427 s miss.

### Does the motion fit?

The light delay fixes the projected size of the stars’ orbit independently of their masses. For a circular orbit the corresponding angular semimajor axis is at least 28.08 light-seconds × 32.784 mas / 499.005 light-seconds per au. Turning the orbit changes which direction Gaia should see the bend.

| Physical quantity | Value or assumption |
|---|---|
| Identity and distance | Gaia DR4 1550299304833675392, TIC 446175401. Catalogue parallax 32.764 ± 0.009 mas, about 100 light-years. G = 11.99, BP−RP = 2.27, RUWE = 1.375. |
| Stars | White dwarf ≈0.51 and M3 red dwarf ≈0.41 solar masses, inclination ≈86° [from spectroscopy and eclipses](https://arxiv.org/abs/astro-ph/0701560). |
| Inner orbit | Separation ≈0.0097 au. If the red dwarf supplied all the light, its angular orbit would be ≈0.176 mas. Fitted center of light 0.149 mas, χ² improvement 33.5. |
| Proposed outer orbit | 11.22 ± 0.36 yr, phase 135.55 ± 12.5°, projected size 0.0563 au, at least 1.84 mas. Roughly 12 Jupiter masses for an edge-on orbit. |

We fit one median per crossing, 1,194 CCD measurements in 136 visits, July 2014 to January 2020. We remove position, proper motion, parallax and four projected terms at the inner period. With a 0.126 mas empirical scatter term, χ² is 77.1 for 127 degrees of freedom. Adding a free projected 11.22-year circle improves it by just 2.6. Imposing Han’s physical orbit **worsens** it by 412.4 even at the best orientation. Doubling the scatter term leaves 133.5. No half-year deletion gives less than 266.6.

We recovered Gaia BH1 and Gaia-4b without supplying their periods to the solver. Of 48 matched field stars, two exceed a free-fit improvement of 25. We recover 2,908 of 3,072 nominal injections on those same fields. With true orbits injected on DE CVn’s sampling, no block resampling produced a miss as bad as observed in 4,096 trials each by day group and half-year. The trials reuse stars and residuals. They do not measure the probability a planet exists.

### What could still hide?

For each orbit we predict the line-of-sight delay and both sky coordinates from one Kepler ellipse. We refit the underlying eclipse clock and sky motion. Below, χ² measures squared residuals in error units. The joint column subtracts the same 77.1 sky baseline throughout. The difference measures the cost of enforcing one physical orbit. The two costs do not give model odds.

| Allowed eccentricity | Orbital years | Timing alone | Joint | Extra χ² |
|---|---:|---:|---:|---:|
| Circular | 8–40 | 94.31 | 245.12 | 150.81 |
| Up to 0.3 | 8–40 | 93.53 | 153.81 | 60.28 |
| Up to 0.6 | 8–40 | 93.53 | 118.06 | **24.53** |
| Up to 0.8 | 8–60 | 93.53 | 106.34 | **12.81** |

The 0.6 result misses our threshold of 25. Adopting curved local TESS baselines puts it just above, at 29.9. Doubling timing errors and the sky floor lowers it to 7.2. Enforcing a constant inner period raises it to 134.8. At high eccentricity the stars can move slowly during Gaia’s coverage and turn rapidly outside it. Neither limiting example improves Gaia’s fit by even one unit. Both require substantial timing residuals and a changing binary period.

**Strongest objection.** Han’s observations fill most of a long gap in the timing record. Drop any one of their eight observing years and the refitted circular penalty stays above 104. Drop the whole campaign and it falls to −1.8. This limits the broad orbital inference. Gaia’s independent rejection of the specific published motion stands even without those times. Magnetic changes inside the red dwarf or shifts in the shape of the eclipse remain possible.

## What would settle it?

Around January 2027 the two limiting models put the eclipse **561 or 439 seconds early** against Parsons. By January 2028 they differ by 162 s. These are examples, not scheduling uncertainties. Losing a whole observing program can move either prediction substantially. A single new timing can reject an example. Several seasons and a longer astrometric arc can test whether the stars follow the same orbit in both dimensions.

[Reproduce the tests](REPRODUCE.md) · [Design, source checks and limitations](JOURNAL.md) · [Ground timings](literature.csv)

## External Handoff

1. S. G. Parsons and the Sheffield ULTRACAM team could time both eclipse flanks to better than 10 s.
2. D. Pulley’s eclipse observers could test whether independent sites agree in the same season.
3. Ö. Şimşir and the TÜBİTAK observers could extend their 2023–24 baseline with documented BJD(TDB) times.
4. T. A. Baycroft and Gaia binary researchers could test the predicted fast turns with the longer DR5 arc.
5. NASA Exoplanet Archive curators could distinguish the published timing interpretation from an independently verified planetary orbit.
