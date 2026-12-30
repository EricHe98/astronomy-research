# TU Ursae Majoris · A heavy dark companion looks unlikely

**Probable, conditional on the 23-year orbit.** An old star pulses about every 13 hours. Its pulses have long seemed to arrive early and late in a repeating pattern, as if an unseen object were tugging the star toward and away from Earth. A 2019 study put the companion near twice the Sun’s mass, raising the possibility of a neutron star. That much gravity should also move the visible star much farther across the sky than the observations allow.

**The deciding observation.** Using Gaia alone to predict where Hipparcos saw the star a quarter-century earlier, the best light-companion model missed by **4 milliarcseconds**. The two directions of motion for a dark companion of 1.98 solar masses missed by **32 and 45**. A joint fit favors a companion of roughly **0.4 solar masses**. An ordinary faint star or a low-mass white dwarf could fit. Its identity is **inconclusive**.

**The strongest objection is the clock.** TESS measured only 204 seconds of additional delay from 2020 to 2022 against a prediction of 352. And Gaia alone failed our threshold for independently detecting the orbit. We keep the mass comparison because it passed a separate, predeclared test and still disfavors a heavy object when the size and orientation of the timing signal are left free. If the 23-year cycle itself is spurious, the inferred mass has no standing.

![Two possible apparent stellar orbits, their forecasts against the Hipparcos measurement, mass penalties with and without a fixed delay amplitude, historical timing residuals, and the missed TESS prediction.](orbit.png)

*A shows two model paths, with the larger orbit drawn for its better-fitting direction. East is positive to the right. B compares forecasts and observations relative to the same straight track. The forecast bars include a control-star allowance and are correlated between axes. C shows the cost of forcing a particular mass above each model’s best fit. The dotted line marks the screening threshold. D puts all maxima on the same reference clock. The photographic points have more scatter and systematic drift. E compares two historical forecasts with one space-based timing measurement. The two forecasts share 220 observations.*

## What was already known

| Prior measurement | What this test adds |
|---|---|
| Szeidl et al. (1986), Saha & White (1990) and Wade et al. (1999) investigated the recurring delays. [Liška et al. (2016), Table 3](https://arxiv.org/abs/1502.03331) found 23.27 yr, eccentricity 0.686 and a minimum of 0.339 Suns for a 0.55-Sun primary. | Refitting the [published maxima](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/A%2BA/589/A94) recovers the timing orbit. The sky motion favors a mass near the minimum. |
| [Kervella et al. (2019), Table 3](https://arxiv.org/abs/1903.03632) inferred 160 ± 6° and 1.98 ± 0.33 Suns from two velocity anomalies. They emphasized the uncertain Hipparcos motion. | Fit the individual scans with the orbital phases enforced. A nearly edge-on orbit fits much better. The direction of revolution is poorly determined. |
| [Barnes et al. (2021)](https://arxiv.org/abs/2106.05208) found the radial velocities alone inconclusive. [Salinas et al. (2026)](https://arxiv.org/abs/2603.28684) excluded wider main-sequence companions above 0.69 Suns at 0.1″. | The nominal relative orbit reaches only about 0.020″ on the sky. The published wide-star limit cannot identify the orbiting body. |
| [Gaia DR4](https://gea.esac.esa.int/archive/) lists a changing acceleration, parallax 1.470 ± 0.012 mas and a 0.558-day pulsation solution. [Clementini et al., Table 3](https://arxiv.org/abs/2612.03525) report no binary period from their pilot fit. | This is an interpretation of an existing acceleration, using an older instrument to test a particular mass. No claim of first detection or absolute priority. |

**Why the earlier answer can change.** The 2019 method uses two three-dimensional velocity vectors to orient the orbital plane. The published central values reproduce 159.9°. But those vectors are 65° apart, while the timing orbit demands about 10° between the two instantaneous velocities. The observations were almost exactly one orbit apart, making the direction of the plane very sensitive to the noisy earlier velocity. Even averaging the later motion over an approximate Gaia DR2 span and subtracting the long-term drift, 1.98 Suns predicts about 2.95 mas/yr versus the published 0.81. The light model gives 1.02. These are diagnostics of the same astrometry, not additional independent measurements.

## Methods and failure tests

We fitted one position along each satellite scan, including sky position, straight motion and annual parallax. The timing model fixes the orbit’s period, eccentricity, periastron time, orientation within the orbital plane and projected size along the line of sight. Inclination and the sky angle are free. We fitted both directions and allowed position and proper-motion offsets between missions. The primary is assumed to supply the visible light. [Design, controls and amendments](JOURNAL.md) · [frozen predictions](prediction.csv) · [replay](REPRODUCE.md).

1. **Gaia alone failed the detection screen.** In 91 of 93 crossings, weighted squared residuals fell from 12.43 to 6.80. The gain of 5.63 misses both 9 and the largest of 64 comparison stars, 13.40. Two controls beat the target. The deliberately broad 0.25 mas crossing floor exceeds the typical control scatter of 0.11 mas. Lowering it to 0.10 gives a gain of 31.06, still beaten by two controls.
2. **The early-position prediction passed.** The preferred Gaia model predicts (+14.1, −0.5) mas east and north after accounting for scan sampling. All 111 Hipparcos scans give (+15.5, +3.3). The discrepancy is 0.82 combined error scales, or 1.25 without the extra control allowance. Both heavy forecasts miss by more than six scales. The Hipparcos catalogue summary and earlier published motions were already visible. The individual scans were opened after [recording the predictions](https://github.com/EricHe98/astronomy-research/commit/95edce21165486cda6ea6c8b3fd1f407b7e880ab).
3. **Joint mass test.** We refit every nuisance term at each mass. A straight track costs 164.76 versus 79.46 for the fitted orbit. The mass threshold was an extra cost of 9, with the direction of the result required to survive systematic checks. One of 50 actual two-mission controls, XZ Cyg, has a larger orbital gain. It already has a published motion anomaly. A gain alone cannot establish the specific orbit.

| Extra χ² at fixed dark mass | 0.55 Suns | 1.40 Suns | 1.98 Suns |
|---|---:|---:|---:|
| Published timing shape, both missions | 11.08 | 89.18 | 124.81 |
| Free delay amplitude and periastron angle, same period, eccentricity and epoch | 2.93 | 20.67 | 31.58 |
| Published shape, twice the Gaia noise floor | 3.66 | 31.05 | 41.10 |

**What stops this being a precision mass.** The best-fit mass ranges from 0.31 to 0.44 Suns across published timing-error combinations and primary masses. These are best fits, not confidence bounds. Even at fixed timing, the cost rises by 9 only around 0.53 Suns, or 0.69 with twice the floor. Calibration choices can flip the direction of motion. Absolute fit costs use conservative weights. They should not be converted into headline probabilities.

## Physical scale

| Quantity | Interpretation under model 2 |
|---|---|
| Visible star | RR Lyrae, Gaia DR4 4022618712476736896, mean G 9.72, adopted 0.60 ± 0.10 Suns. [Arellano Ferro et al.](https://arxiv.org/abs/1210.7886) estimate about 6,440 K. |
| Distance | Joint parallax 1.49 mas, about 670 pc or 2,180 light-years. Absolute G about +0.6 before extinction. Gaia semester deletion gives a 0.03 mas parallax scale. |
| Orbit | Projected primary radius 2.99 au and mass function 0.0494 Suns. Best inclination 103°, with 90° costing only 0.19 more. Nominal primary orbit 4.57 mas. |
| Separation | Roughly 2.5 to 13.6 times the Earth–Sun distance. A true separation and its projection on the sky need not peak together. |
| Companion | Best mass 0.368 Suns for the adopted primary, 0.350 for timing model 1. A conventional neutron star is disfavored in this orbit. The data do not tell us whether the companion is a stellar remnant. |

## What could overturn it?

**First, a different long orbit.** The historical quadratic clock plus orbital delay fails on TESS. The 148-second shortfall is equivalent to changing each pulsation by only 0.11 s. The star could change its rhythm, or the orbital model could be wrong. Even a fit that drops the timing amplitude and angle recovers 2.96 au projected from the sky data, close to 2.99. It still assumes the historical period, eccentricity and periastron date. The spectra are too sparse to close this gap.

**Second, light or motion from another star.** At a constant light ratio, a companion contributing 52% of the light can hide most of a 1.98-Sun orbit. But the visible star pulses. Using the observed change in brightness to predict the corresponding shift in the center of light, the preferred contribution at that mass falls to 3%, and the cost remains high. This tests a steady secondary. A variable blend or an additional orbit remains possible.

**Third, a calibration error across decades.** Allowing 5 mas frame offsets, 2 mas/yr spin and twice the formal Hipparcos errors still leaves an extra cost of 60 at 1.98 Suns. A longer independent astrometric arc that turns toward the heavy prediction would carry more weight than further refits of these scans.

## External Handoff

1. Ask Jiří Liška and the GEOS RR Lyrae group to check recent maximum times against the two timing curves.
2. Ask Pierre Kervella and Gaia binary specialists to refit the individual scans with their frame and color calibrations.
3. For the Barnes radial-velocity team, the key window is the expected close approach in mid-2034, with comparison seasons on both sides.
4. Sample the full 13.4-hour pulse at each epoch to separate atmospheric motion from a predicted several-km/s change in systemic velocity.
5. A matching velocity swing would support the long clock. A sustained mismatch would reopen the orbit and the mass estimate.
