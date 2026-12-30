# KIC 9832227 · A probable third star explains about a minute of the eclipse timing

Two stars in Cygnus touch and circle each other every eleven hours. Each eclipse is a tick of a clock. Years ago those ticks seemed to be speeding up toward a stellar merger in 2022. [Socia and colleagues](https://arxiv.org/abs/1809.02771) overturned that forecast in 2018. A smaller puzzle survived. What makes the ticks arrive a little early, then late, then early again?

**Probable · A small companion carries the pair toward and away from us every 616 days.** Gaia already measured their sideways wobble. That orbit also tells us how much extra distance the light would travel, with two possible directions. Looking back at Kepler's eclipses, one direction gets the timing swing right to within the measurement errors. The opposite direction makes the fit much worse. This links two earlier findings. Priority for the link remains unresolved.

**Established · The larger drift is real. Its cause is inconclusive.** In the final two TESS sectors of 2024 the eclipses came **54 minutes early** relative to a published 2019 prediction. The size of that miss depends on how the old eclipse times were measured. A third star on the proposed 13½-year path would have moved the pair sideways much more than Gaia saw. The 616-day orbit is far too small to explain this drift. There is no new merger date.

**Where the case is weakest.** Kepler saw only 2.3 turns of the outer orbit, and its later data carry most of the timing evidence. Dark patches on either star can move the apparent time of minimum light. A separate check with ground cameras failed to recover the minute-long signal. A velocity measurement could now decide the direction without timing an eclipse.

![A moving pair follows the short Gaia orbit. Earlier Kepler timings favor one of two possible directions. Gaia lacks the required long wobble and later TESS eclipses run early.](clock.png)

*In A and C, a correct prediction follows the diagonal. A uses the same observations that went into Gaia's published orbit. The inset traces the center of light around the system center (+), with a dot at closest approach. In B the green and orange curves look identical on the sky. Only the green one tracks the eclipse times. In D the orange band covers 95% of year-grouped trials for one historical timing method. The tan band spans five different methods.*

## What was already known

| Work | Earlier measurement or interpretation | Test here |
|---|---|---|
| [Molnar et al. 2017](https://arxiv.org/abs/1704.05502), §§3.2, 5 and Fig. 10 | A 590 ± 8 d Kepler signal they attributed to component C. They printed a 1.69 ± 0.03 min semiamplitude, an inferred 0.11 solar mass times the inclination factor and a predicted 1.9 km/s velocity amplitude. | The short companion was anticipated. An independent circular fit to the Kepler double wave gives 600 d and 1.05 min. The **eccentric** Gaia orbit gives about 54 s and 2.14 km/s. |
| [Socia et al. 2018](https://arxiv.org/abs/1809.02771) and [2022 AAS follow-up](https://baas.aas.org/pub/2022n6i205p14/release/1) | Earlier light curves invalidated the merger prediction. The longer record already raised doubts about a periodic explanation for the drift. | The new test uses the motion on the sky required by the proposed delays. |
| [Kovács, Hartman & Bakos 2019](https://arxiv.org/abs/1909.00255), Tables 1 and 3 | A quadratic trend plus a 4,925 ± 142 d wave of amplitude 10.976 min. Minimum companion mass 0.38 Suns. They warned of forecast uncertainty. | Both the projected motion and the subsequent timing disagree with the central model. |
| [Salinas & Howell 2023](https://doi.org/10.3847/2515-5172/accc8b) | No resolved companion from 20 milliarcseconds (mas) outward. | A separation scale of 2.73 mas lies inside that limit. |
| [Borkovits et al. 2025](https://arxiv.org/abs/2502.09480), Table A.4 | Very uncertain 12,057 ± 1,077 d orbit, minimum mass 1.03 Suns. Their inputs include TESS through Cycle 6. | The nominal sky curvature also fits poorly. The wider family remains open. TESS overlaps their fit. |
| [Gaia DR4 orbital solution](nss_two_body_orbit.csv) and [mass table](nss_masses.csv) | Period 615.82 ± 3.31 d. The flagged single-primary estimate gives 1.16 Suns and companion bounds 0.098–1.50 Suns. | Use the **measured mass of both bright stars** and test the two possible directions of the orbit against earlier light curves. |

## How the two clocks compare

Gaia measures a position along a different scan direction at each visit. After allowing for distance and motion across the sky, the same projected ellipse can mean either that the stars are coming closer or that they are moving away at a given instant. Farther means later. We project Gaia's published ellipse along the line of sight and turn that distance into minutes at the speed of light. **No period, phase, eccentricity or amplitude is fitted to Kepler for this comparison.** The choice between the two directions is made on Kepler. This is a retrospective test on independent observations.

Kepler recorded 59,463 usable long-cadence readings, ending 571 days before the first usable Gaia position. In each of 61 windows of 24 days, fit eight harmonics of the 0.4579515 d reference cycle. The primary timing estimate is the phase of the wave that repeats twice per orbit. It follows both eclipses and is less sensitive to one eclipse changing depth. Remove a quadratic drift from **both** measured and predicted times at identical dates. The score is the sum of squared timing residuals in minutes². Lower is better.

| Kepler clock | No short orbit | Gaia direction shown in green | Reversed | Best multiple of the prediction |
|---|---:|---:|---:|---:|
| Twice per orbit, primary test | 90.25 | **59.11** | 165.29 | 1.21 ± 0.36 |
| Four times per orbit | 56.62 | 30.67 | 126.48 | 1.09 |
| Six times per orbit | 38.41 | 16.32 | 104.42 | 1.00 |
| Half the difference between eclipse times | **249.46** | 268.09 | 274.74 | 0.08 |

The last row is a check on spots. Light travel delays both eclipses equally and cancels in their difference. The three wave estimates use the same photons. For the primary error, deleting blocks of one, two and three Kepler quarters gives 0.21, 0.28 and 0.35. Combine the largest with 0.08 from Gaia orbit uncertainty in quadrature. A separate quadratic in each half gives scales **0.12 and 1.98**. Most of the predicted signal survives detrending only in the second half.

Applying the same alternative processing to the target and 64 similar Kepler binaries, 62 controls had enough coverage. One had a stronger absolute correlation, with a much smaller swing of opposite sign. None beat the target's 31% fractional improvement at the fixed amplitude allowing either direction. These ranks describe this particular comparison. We already knew to look for a roughly 590-day wave. The locked ground check with 3,326 ASAS-SN measurements gives **0.04 ± 0.81** times the prediction and favors no short wave. Gaia's blended spectroscopic velocities are too noisy to decide.

## Why the years-long drift needs a different explanation

The longer the light path, the farther the stars must also travel across the sky in the course of an orbit. We tried both senses of rotation and let each proposed long orbit choose the direction that best hides its motion during Gaia's five years. The comparison allows position, proper motion, parallax and the short orbit to readjust. Each of 81 visits gets equal weight. The table gives sums of squared position errors along the scan in mas², **not** χ². The last column checks the local linear fit by refitting both orbits nonlinearly.

| Model | Dark extra companion | 5% of system light | Nonlinear fit at 5% |
|---|---:|---:|---:|
| Position, drift and parallax alone | 1.004 | — | — |
| Short eccentric orbit alone | **0.059** | — | **0.059** |
| Short plus published 13½-year orbit | 3.098 | 1.672 | 2.232 |
| Short plus nominal 33-year orbit | 0.938 | 0.711 | 0.641 |

A bright extra star could shift the center of light back toward the center of mass. In the best edge-on projections, bringing these scores within twice the short-orbit score takes roughly 15% or 26% of all optical light, respectively. That is hard to reconcile with the published search for extra spectral lines. The test assumes constant light fractions and the published timing geometry. The 33-year orbit is especially uncertain. Moving all five elements across their quoted error ranges reduces the best tested nonlinear cost to 0.235.

**A failed calibration matters here.** A broad field search recovered just 260 of 4,608 additions of the long orbit above its detection threshold. The nearby stars include large real wobbles. We cannot claim a complete search for companions. At this particular target's dates, adding even the hardest-to-see nominal long orbits to grouped residuals never produced so poor a match in 4,096 trials each. These trials reuse the small residuals and have bounded support. They test sensitivity to measured noise, without providing a false-alarm probability.

| TESS sectors | 2019 prediction | Observed | Early by |
|---|---:|---:|---:|
| 14–15 | −99.2 | −108.2 | 9.1 min |
| 40–41 | −120.5 | −143.9 | 23.3 min |
| 54–55 | −129.8 | −164.8 | 35.0 min |
| 74–75 | −142.7 | −191.0 | 48.3 min |
| 81–82 | −147.8 | −202.0 | **54.2 min** |

Values are mean offsets in minutes from the same linear clock, rounded separately. The last prediction has a 5.9 min year-resampling scatter for the preferred historical method. Refitting the five published timing definitions gives −148 to −187 min, a much larger uncertainty in extrapolation. The eclipses arrive earlier than all five forecasts. The **size** of the miss does not clear a three-error requirement across that full method spread. TESS cannot cleanly extract the one-minute signal from the much larger drift.

## Physical scale and the deciding observation

| Quantity | Value and assumptions |
|---|---|
| Bright contact pair | 1.395 + 0.318 solar masses, radii 1.581 and 0.830 solar radii, temperatures 5,800 and 5,920 K, inclination 53.19° ([Molnar et al. Table 4](https://arxiv.org/abs/1704.05502)). |
| Distance | Gaia orbital parallax 1.5696 ± 0.0048 mas gives 637 ± 2 pc, about 2,080 light-years. Formal error only. The earlier light-curve estimate was 565 ± 16 pc. |
| Center of light | Semimajor axis 0.204 ± 0.008 mas, eccentricity 0.377 ± 0.059, inclination 120.5 ± 2.6°. The inner separation alone subtends just 0.022 mas. |
| Faint companion limit | The pair's semimajor axis is 0.130 au around the shared center of mass. The relative orbit has a semimajor axis of 1.74 au. Light-time scale 56 ± 3 s before the eccentric projection. |
| Companion mass | **About 0.14 Suns** if faint. The catalog orbit gives 0.138 ± 0.006, the visit refit 0.145. At 1% or 2% of total light the same wobble implies 0.158 or 0.178 on the branch dominated by the bright pair. No spectral type is established. |
| Predicted velocity | 2.14 ± 0.15 km/s semiamplitude for a faint companion. The inner stars have rotational broadening of about 150 and 85 km/s. |

**What could overturn the interpretation?** A changing starspot pattern can bias the short clock, though the surface of the contact pair is much too small to cause Gaia's full displacement. An unresolved variable blend could instead move the apparent center. Gaia flags a failed attempt at a combined spectroscopic and astrometric solution. Neither a magnetic cycle nor mass transfer is established as the cause of the long drift.

**A test using spectra.** Between **22 September 2027 and 18 April 2028**, the favored direction predicts that the pair's common velocity becomes **4.3 km/s more positive**. The opposite direction gives −4.3 km/s. The central 95% of catalog draws spans +3.2 to +4.7 and omitting individual Gaia years gives +3.8 to +4.6. These are seasonal targets, not a visibility calculation. A stable zero or a reversal at better than 1 km/s precision would challenge the proposed link. Fit both rotating stars across matched inner phases on multiple nights. A single blended spectrum would be misleading.

[Methods, controls, priority and failures](JOURNAL.md) · [Offline replay and public inputs](REPRODUCE.md)

## External Handoff

1. Larry Molnar's Calvin University group could remeasure the common velocity in the original spectra with a rotating two-star template.
2. William Welsh's San Diego State group could test the short wave using independent spot corrections and its timing archive.
3. Tamás Borkovits and the Baja team could refit the long timing trend with the short orbit included.
4. Gaia DPAC's non-single-star team could check the failed joint fit and scan-dependent blending.
5. A northern high-resolution spectroscopy team could compare both 2027–28 seasons at matched binary phases to distinguish the two signs.
