# FN Velorum · A probable mass of five to six Suns, conditional on the companion

Astronomers use pulsing stars called Cepheids to measure distances to galaxies. To check how well models describe those stars, it helps to weigh one in a binary. FN Velorum has two clocks. It expands and contracts every **5.32 days** and orbits a hot companion every **472 days**. The orbit tells us how the stars move. Hubble's ultraviolet spectrum helps estimate how much of the pair's mass belongs to the companion.

**What changed.** Gaia DR4 already publishes the orbital tilt. Combining that tilt with the ground-based orbit and two published interpretations of the Hubble spectrum gives **5.1 or 6.0 solar masses** for the Cepheid. Those are two central estimates, not the limits of an interval. Our refit gives **5.0 or 5.9**, with roughly a solar mass of uncertainty either way and additional sensitivity to geometry. The mass estimate is **probable only if the hot star is the single orbiting companion**. Two model estimates for the same star differ by 41%, **4.53 versus 6.40 Suns**. Today's data leave both viable. Two ultraviolet spectra six months apart in 2027 could tell them apart.

**What failed.** Two of 24 nearby comparison stars beat the predeclared score. Both have real published orbits. Our detection screen is **inconclusive**. The conditional mass calculation stands separately on the published orbit and can be repeated without using our astrometric fit. A separate check using 32 Gaia spectra recovers the motion predicted from ground-based observations. We claim neither discovery of the binary nor priority for a mass determination. Full-text priority remains unresolved.

![Four panels show the Gaia displacement, the two comparison stars beating the original score, the orbital velocity after accounting for pulsation, and the mass inferred for each companion temperature.](mass.png)

*The points in A are one-dimensional scans. Both axes use the fit. In B the original test ran horizontally. The vertical fraction was added after the test. C subtracts pulsation and systemic velocity predicted from other semesters, conditional on the ground orbit. D varies the tilt at fixed mass function. The shaded model bands are sensitivities, with the temperature calibration shared between them.*

## What observers had already measured

| Evidence | Prior measurement | What we obtain |
|---|---|---|
| [Anderson, as credited by Shetye et al.](https://arxiv.org/abs/2405.19840) and [Kovtyukh et al.](https://arxiv.org/abs/1503.04754) | Spectroscopic binary by 2013, 471.654 d. In 2015, a blue companion inferred from excess hydrogen absorption near Ca II H. | Our archival blue spectra cannot isolate the secondary's speed. |
| [Shetye et al. 2024, Table 3 and Fig. B.7](https://arxiv.org/abs/2405.19840) | 471.79 ± 0.06 d, eccentricity 0.218 ± 0.001, orbital speed amplitude 21.908 ± 0.025 km/s. Their Geneva period–mass relation gives **6.4 Suns**. | Gaia spectra at the external clock give 21.99 ± 0.41 km/s along the expected waveform and −0.11 ± 0.90 km/s in quadrature. |
| [Evans et al. 2024, Tables 3–5](https://arxiv.org/abs/2410.01934) | With tilt unknown, roughly 4–9 solar masses for 50–130°. Hubble gives two temperatures depending on how much light interstellar dust removes. | Both temperature fits carried through the mass function below. |
| [Gaia DR4](https://gea.esac.esa.int/archive/) `nss_two_body_orbit`, also cross-matched by [Russell](https://doi.org/10.5281/zenodo.25089021) | 472.54 ± 1.73 d, 63.72 ± 1.71°, light-centre axis 0.396 ± 0.011 milliarcseconds (mas). | A circular scan peaks at 474.68 d. Refitting at the spectroscopic phase gives 62.87 ± 2.54° and 0.399 ± 0.016 mas before external systematics. Same Gaia scans. |
| Gaia DR4 [stellar models](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu4nss/sec_cu4nss_masses/ssec_cu4nss_masses_m1.html) | `nss_masses` gives 4.53 (4.07–5.02) solar masses for the primary by isochrone fitting. No point estimate for the secondary. | At our tilt, 4.53 would require a companion of 3.54 solar masses, about 14,000 K on the adopted relation. Plausible near the cooler Hubble fit. |

## From tilt to mass

A nearly face-on orbit hides much of a star's true speed. Knowing the tilt removes that ambiguity. The remaining problem is how to split the total mass. For inclination *i*, companion mass *M₂* and spectroscopic mass function *f* = 0.480 ± 0.0017, all masses in Suns,

**M₁ = √[(M₂ sin i)³ / f] − M₂.**

We use the [eclipsing-binary calibration](https://arxiv.org/abs/2308.01374) with Evans et al.'s −0.02 dex adjustment for youth. The two reddenings describe the same ultraviolet spectrum. Neither is an independent repeat.

| Physical quantity | Less reddening, E(B−V) = 0.56 | More reddening, E(B−V) = 0.60 |
|---|---:|---:|
| Companion temperature | 14,535 K | 15,391 K |
| Companion mass | 3.74 Suns | 4.09 Suns |
| Cepheid using **published Gaia tilt** | 5.13 Suns | 6.05 Suns |
| Cepheid using **our refit**, central and 16th–84th percentiles | 5.04 (4.10–6.09) Suns | 5.93 (4.81–7.24) Suns |
| Envelope including ±4.34° benchmark shift | 3.62–6.63 Suns | 4.26–7.86 Suns |
| Relative orbital semimajor axis | 2.44 AU | 2.55 AU |
| Predicted companion velocity amplitude | 29.5 km/s | 31.8 km/s |

**Error budget.** Tilt alone gives about ±0.34 Suns at the hotter solution. The 0.037 dex scatter in the temperature-to-mass relation alone gives −0.86/+1.00 Suns. We propagate that scatter, 500 or 629 K temperature uncertainty, orbital-element errors and the larger of formal or grouped tilt errors. The envelope also shifts the tilt by the largest benchmark discrepancy. It is a stress test with no assigned probability. Dropping the youth adjustment alone raises the hotter estimate to 6.46 Suns. This precision cannot settle a 10% stellar-evolution discrepancy or recalibrate the distance scale.

## Methods and checks

**Sky motion.** We reduced 113 Gaia DR4 transits of source `5307761545524640256` to 104 with at least three usable astrometric readings and 89 with at least three accepted readings. We fitted position, proper motion, annual parallax and a projected ellipse together, allowing both orbital poles. Ground spectra set period, eccentricity, periastron time and angle. Freeing the ellipse orientation at fixed time and eccentricity gives 63.14°. Including visits outside the main selection gives 63.30° using all 104 visits. Colour, pulsation, gate and changing light-ratio tests span 62.87–64.07°. The three independently resolved Cepheids in the [journal](JOURNAL.md) set the external stress test.

**The failed comparison.** Adding the orbit lowers χ² from 869.54 to 41.49 for FN Vel. Among [all 24 controls](controls.csv), four beat the threshold of 25 and two exceed FN Vel's improvement of 828.05. They have published 1,719 and 464 d orbits. The latter peaks at 472.29 d on 60 accepted visits but at 1,437 d using all 106. Its residual χ² at the target clock remains 3,063. In hindsight the fitted orbit removes 95% of FN Vel's residual power versus at most 33.5% for any control. This comparison explains the failure and cannot turn it into a pass. Only 299 of 336 injected orbits recover tilt within 10°.

**A different observable.** At the known spectroscopic phase, fit a constant and four harmonics of the 5.32417 d pulsation to the Gaia velocities. Allowing two orbital components lowers χ² from 4,050 to 22.86 for 21 remaining degrees of freedom. Fixing the orbital velocity to the ground prediction gives 22.97 for 23. Leaving out each of ten semesters in turn and predicting the missing velocities gives 1.57 km/s RMS, against 21.97 with pulsation alone. Gaia observes the bright star. This does not measure the hot companion's velocity.

**Does the light agree?** The two stars pull their combined image in opposite directions. We find 0.373 ± 0.012 mas raw parallax, or 0.433 mas (about 7,540 light-years) after Gaia's tentative −0.060 mas bias correction. For the hotter calibration this implies a companion share of **4.7 ± 2.4%** in G at fixed correction. Without the correction it would be −1.1 ± 2.7%, an unphysical central value. The corrected result is consistent with the expected several percent. The systematic uncertainty in that correction prevents a separate light detection.

## A way to separate the two stellar models

The likely companion is much hotter than the Cepheid and easier to see in ultraviolet light. At our fitted tilt, the **4.53** and **6.40** solar-mass primary models predict secondary speed amplitudes of **28.0 and 32.9 km/s** respectively. Using Gaia's published tilt instead gives 28.3 and 33.2. These are predictions at the models' central values.

Aim near **5 June and 14 December 2027**, when the companion should be moving most strongly toward and away from us. The predicted change is **56 versus 66 km/s**. Two well-calibrated spectra with a few km/s precision on the *difference* could be more valuable than another precise tilt. These are approximate velocity extrema, subject to ephemeris and scheduling checks. [Timing assumptions](JOURNAL.md#velocity-forecast).

## What could overturn the interpretation?

The main risk is that the hot source is itself multiple or a wider third star. Its ultraviolet temperature would then give the wrong mass for the orbiting body. Two observations resolving its ultraviolet lines at opposite velocity extrema should show the predicted **opposite** motion. A different amplitude would change the mass. A stationary hot star would invalidate the identification. The existing VLTI data are too insensitive, and our visible-light line windows follow the pulsating primary. A parallax error changes the light check but leaves the tilt-based mass formula intact.

See the [journal](JOURNAL.md) for the frozen design, controls, competing explanations and prior-work search, and [replay instructions](REPRODUCE.md) for the data and tests.

## External Handoff

1. Nancy Remage Evans and the HST Cepheid team could check the UV temperature and multiplicity assumptions.
2. Richard Anderson's VELOCE team at EPFL could refine the velocity ephemeris.
3. Alexandre Gallenne's binary Cepheid group could assess a resolved interferometric orbit.
4. The deciding observation is high-resolution ultraviolet spectroscopy at opposite orbital velocity extrema.
5. Share the two temperature cases and failed control test together with the predicted 56 versus 66 km/s velocity swings.
