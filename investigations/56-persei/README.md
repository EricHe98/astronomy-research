# 56 Persei · A probable 16.8-day pair beside a white dwarf

**Did we weigh a dead star against the wrong companion?** About 138 light-years away, Hubble shows a white dwarf circling a much brighter point. If that point contains two ordinary stars, the white dwarf can be heavier than a widely used estimate. That would ease the puzzle of how it lost its envelope so early.

Gaia already reported two sets of spectral lines in the bright source, with a **6.4-day** orbit. We find a different rhythm in how wide the lines become. Before examining two older spectra from the Mercator telescope, we predicted that the 2013 lines would be narrow and the 2014 lines broader. They were. Gaia's published orbit predicted almost no change.

- **Established** — the absorption profiles change width. **Probable** — two similar stars circle each other about every **16.8 days**. Along with the white dwarf and the other known pair 4.2″ away, that would make five stars. Neither ground spectrum shows two separate peaks. Just two nights test the prediction. **Priority unresolved.**
- **Inconclusive** — whether the white dwarf weighs less than half a Sun. The sky motion fits roughly **0.51–0.54 Suns** best across two data choices, but a lighter remnant still works. These are fitted values, not error bounds. A more massive bright source changes which masses are plausible.

![Hubble separates the white dwarf from the bright point. The 16.8-day curve follows Gaia line widths and predicts the broader Mercator profile. The mass curves leave both sides of half a Sun open.](orbit.png)

*Panel A shows the median of four long 2001 ultraviolet exposures. B shows individual width estimates, with Gaia's competing prediction at the same times. C compares the averages of ten wavelength intervals. The two curves illustrate the predicted increase in splitting variance applied to 2013, with a common fitted velocity shift and decreases clipped to zero. The quantitative comparison below allows either night to be broader. In D, lower costs fit better.*

## A test within a few nights

Take high-resolution spectra of **HD 27786** near 04h 24m 38s, +33° 57′ 34″. Watch for the lines to **merge and then separate**, or the reverse. The table gives absolute velocity separation in km/s, near 00:00 UTC. Brackets round sensitivity ranges outward. They are not confidence intervals. Times are examples, subject to local visibility.

| January 2027 | 16.80 d | Gaia 6.40 d | Refit near 6.40 d | 18.18 d | 8.40 d |
|---|---:|---:|---:|---:|---:|
| 5 | 0.9 [0–8] | 26 [16–41] | 16 | 47 | 3 |
| 14 | 22.5 [16–26] | 17 [12–23] | 27 | 19 | 8 |
| 22 | 2.7 [0–10] | 35 [27–43] | 39 | 8 | 4 |
| 26 | 43 [36–45] | 8 [3–13] | 16 | 36 | 45 |

January 5 tests the 18-day alternative. January 14 distinguishes the 8.4-day solution, which otherwise mimics the later change. January 22 and 26 reverse the ordering of the leading clocks. Use the actual observation times for a comparison, preferably with R ≥ 50,000, similar apertures and repeat coverage of both velocity extrema over a month. A spectrum when the separation is large could resolve two line systems directly.

## What was known

| Evidence | Previous result | What this test adds |
|---|---|---|
| [Landsman et al. 1996](https://arxiv.org/abs/astro-ph/9512117), IUE | White dwarf next to the F star. Photometric distance 30.1 ± 2.8 pc implied 0.90 ± 0.12 Suns at 16,420 K. | Two equally bright stars with the assumed individual luminosity give 30.1 × √2 = **42.6 ± 4.0 pc**. Our orbit gives 42.4 pc. A single evolved star can also be overluminous. Their Table 3 at 43 pc gives **0.435 Suns at 14,520 K**, a real counterargument to a heavier remnant. |
| [Barstow et al. 2001](https://articles.adsabs.harvard.edu/pdf/2001MNRAS.322..891B), [Multiple Star Catalog](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/ApJS/235/6) | Four stars, Aa and white dwarf Ab plus distant Ba and Bb. | Hubble in 2001 places Ab 418 milliarcseconds (mas) from Aa at position angle 294°. Our proposed 4 mas pair is **inside Aa**. |
| [Zhang et al. 2023, Table A3](https://arxiv.org/abs/2303.08198) | Aa mass prior 1.540 ± 0.077 Suns, fitted 1.714 ± 0.061. Ab 0.443 ± 0.012. Period 28.42 years, eccentricity 0.402. | Removing that stellar-mass prior and fitting individual Gaia visits and five Hubble positions permits a more massive Aa. Our fit does not reproduce their full likelihood. |
| [Jenkins et al.](https://arxiv.org/abs/2406.18638), TIC 429102184 | TRES single-star fit near 6,410 K, projected rotation 35.8 km/s. | A constant rotation width alone misses the change between the two high-resolution spectra. A blended pair can look like rapid rotation. |
| [Gaia DR4](https://gea.esac.esa.int/archive/), source 172817599818083712 | Double-lined orbit, 6.39566 d, eccentricity 0.737, goodness-of-fit statistic 32.78. Conditional masses 1.37 and 1.19 Suns. | We test a different period and a different eccentricity. Gaia identified the double lines. Its masses depend on its solution and are not independent evidence for ours. |

## Methods and physical scale

### Read the lines without naming the stars

When two similar stars move in opposite directions, their combined absorption lines broaden while the middle barely moves. We fit the **unsigned** separation of two shifted copies of a common profile to [all 23 Gaia spectra](spectra.csv). The reference is the median of the nine single-template visits, excluding the current visit. We omit the three strong calcium cores and fit a shift, depth and sloping continuum. Separations range from unresolved to 43.4 km/s and are width proxies. The single-template velocities scatter by just 0.82 km/s.

Squared separation repeats roughly twice per orbit. Searching 0.005–2.2 cycles/day gives an 8.4-day width cycle. We fit the absolute Kepler velocity difference to the individual visits. The line search was exploratory. We had seen the Gaia solution and classifications. Grouping nearby visits into 19 observing days, **2/1,024** permutations reach the strongest sinusoid anywhere in that scan. This measures the frequency search conditional on the statistic. It does not cover the choice of statistic or the later eccentric fits.

| Clock | Sum of squared separation residuals (km/s)² | Predicted 2013 → 2014 (km/s) | Mercator mismatch, lower is better |
|---|---:|---:|---:|
| 16.80449 d | 218 | 0.43 → 16.01 | **0.00232** |
| Published 6.39566 d | 1,320 | 23.12 → 22.65 | 0.01217 |
| Local 6.39475 d fit | 930 | 24.52 → 25.03 | 0.01664 |
| 18.18315 d | 826 | 10.79 → 25.98 | 0.03861 |

The [Mercator/HERMES](https://mercatorvo.ster.kuleuven.be/hermes/q/web/form) comparison uses two 249 s exposures, 452186 and 584982. We correlate ten optical intervals with a solar spectrum. If the stellar profiles are alike and stable, applying the second night's predicted splitting to the first profile should give the same shape as doing the reverse. The mismatch is the root mean square difference in correlation units after fitting relative shift, slope, offset and scale. **All ten intervals favor 16.8 days**, but they share the same two nights. No period or phase was adjusted to them.

A different test fits 2014 with two translated copies of the 2013 profile. It wants **16.67 km/s** separation (16.19–17.36 across intervals) and nearly equal weights. The residual is 0.00045, versus 0.00328 for extra rotational broadening and 0.00456 for Gaussian broadening. This assumes the first observation was nearly unsplit. The two tests use the same photons.

| Physical quantity | Estimate | Main limitation |
|---|---|---|
| Bright pair period and eccentricity | 16.8045 d, 0.277 | Removing whole years gives 16.802–16.809 d and 0.21–0.35. This is local to one cycle count. |
| Sum of velocity amplitudes | 35.8 km/s | A nonzero reference width can raise it to about 40 km/s. Individual masses are unmeasured. |
| Projected mass (M₁ + M₂) sin³ i | 0.071 Suns | Assumes separation traces center-of-mass velocities of the two stars. |
| Bright pair at 2.4 Suns total | Tilt 18° or 162°, orbital size 0.172 au, closest approach 27 solar radii | Almost face-on. An angular scale of 4 mas makes interferometry attractive. |
| Aa–Ab orbit | 27.10 yr, 305 mas (12.9 au), tilt 160°, eccentricity 0.382 | Including Hipparcos gives 27.45 yr. The two orbital planes need not coincide. |
| Aa and Ab masses | 2.40 and 0.539 Suns, or 2.23 and 0.513 with Hipparcos | A shared Hubble position error of 15 mas can push the second Ab estimate down to 0.48 or up to 0.55. |

### Two independent kinds of check

**Tides in the light curve.** The published eccentric orbit brings the stars within 5.1 solar radii. For two similar 1.4-solar-radius stars an equilibrium tide should change the light by about 1.4% from trough to peak. In 76,373 TESS readings from five sectors, fitting a quadratic baseline per half-sector gives a template coefficient of −1.8 parts per million (ppm) against +307 expected. Even shifting the model through 100 phases gives at most 2.5 ppm in absolute value. This challenges that particular high-eccentricity model. The weaker 16.8-day tide gives +95 ppm against +44 expected, but the early and late fits **change sign**. TESS does not independently detect 16.8 days.

**Weighing the white dwarf.** Gaia tracks the bright source's motion while Hubble measures the separation of Aa and Ab. We fit a common orbit, parallax, position, proper motion and photocenter fraction. Kepler's law gives the total mass from physical orbital size and period. The bright point's share of the motion, corrected for faint light from Ab, gives the white dwarf's share of the mass. We allow for the pull of the distant pair.

The held-out 2001 Hubble position missed the forecast by just 8.9 mas. On 17 later Gaia visits the locked orbit beat a straight track by 23,674 in χ². **The published orbital shape with an adjusted amplitude predicted those visits even better**, χ² 7.6 versus 73.4. The white dwarf's orbit is secure. Its mass is harder. At fixed Aa masses of 1.54, 2.40 and 2.60 Suns the best Ab masses are 0.445, 0.539 and 0.563. Refitting all other parameters at Ab masses of 0.443, 0.500, 0.530 and 0.600 costs just 3.42, 0.40, 0.02 and 0.81 extra χ². The calibration [often overestimates mass](JOURNAL.md). We cannot exclude early envelope loss or infer a core composition.

## What could overturn this?

1. **A single variable star.** Pulsation or changing line asymmetry can mimic splitting. The independent profiles prefer two shifted copies over smooth extra broadening, but neither resolves the two stars. A stable single line system at several predicted wide separations would undermine the interpretation.
2. **An alias or a nearby star.** Some perturbed predictions overlap in fit quality. An eccentric 8.40-day rival also survives as a poorer fit. Gaia's scan angle explains some width variation. A narrow ground aperture and a time series resolving both velocities would distinguish a close orbit from intermittent contamination by Ba/Bb.
3. **Biased masses.** Similar luminosities can hide motion of the center of light. The nearly face-on wider orbit, Hubble calibration and treatment of the distant pair matter. The old ultraviolet flux still favors a light white dwarf at Gaia's distance. A new resolved ultraviolet position and spectrum would test both the orbit and radius.

[Research record and alternatives](JOURNAL.md) · [Offline replay and archive sources](REPRODUCE.md)

## External Handoff

1. Hans Van Winckel and the KU Leuven Mercator/HERMES team could compare the archived profiles with new spectra at the January phases above.
2. A double-lined velocity fit across a month should test the 6.4-, 8.4-, 16.8- and 18.2-day clocks and measure the mass ratio.
3. The CHARA Array team could test for two similar stars about 4 mas apart and determine the inclination.
4. Zhang and Brandt's dynamical-mass team could refit the wider orbit with a measured Aa mass and an additional Hubble ultraviolet position.
5. The Gaia DPAC spectroscopy team could inspect component assignments and contamination at the widest predicted splits.
