# KIC 5731312 · The eclipses are shrinking. The fainter star may be heavier than expected.

Every eight days a smaller star grazes the face of a larger one. A third star slowly tips their orbit, so from Earth their outlines overlap less and less. **The shrinking eclipse is established.** In 2019 it took away 7.2% of the light in our TESS aperture and lasted 73 minutes at half depth. By late 2024 it took away 2.0% and lasted 52 minutes. All seven eclipses in the last two observing sectors were shorter than the early reference. The 2022 model predicted 53 minutes after calibration on early data.

**Probable** · The fainter star has about three quarters of its companion's mass. In 19 infrared spectra the two sets of absorption lines move in opposite directions. The lighter star moves faster. Their relative speeds give a mass ratio of **0.76 with a working uncertainty of about 0.04**, versus 0.665 in the published model. The difference is **suggestive**. This was a follow-up prompted by the data. It matters because a model can get the changing silhouettes right while dividing the mass incorrectly between the stars.

**Inconclusive** · The date of the last eclipse. The nominal calculation still points to early 2029, but a small change in stellar size or tilt moves it by years. Gaia already reports the third star's orbit. Our separate test fits it well but **fails** the planned field comparison. Four of 120 comparison stars beat its raw improvement. Priority is unresolved.

![Model silhouettes, fading and narrowing measured by TESS, Gaia's projected motion, and two opposing infrared line systems.](eclipses.png)

*The silhouettes use the published radii and projected separations. Panel B aligns on measured centres and fits each depth independently. Error bars there describe the scatter of seven eclipses divided by √N. Panel C uses larger, window-level uncertainties and fits the overall width scale of each model. D subtracts position, proper motion and parallax from the same fit. E shows the 11 visits expected to separate by more than 60 km/s. Lines use the same systemic velocity. F uses all 19 visits. E and F share photons.*

## What was known and what changes

| Evidence | Prior measurement or prediction | Here |
|---|---|---|
| [Kepler eclipsing binaries](https://doi.org/10.3847/0004-6256/151/3/68) and [VSX 243501](https://www.aavso.org/vsx/index.php?view=detail.top&oid=243501) | Known detached binary. VSX lists 7.946416 days. | A search without an input period finds 7.94648 days. The clock itself is old news. |
| [Borkovits et al. 2022, Table 3](https://doi.org/10.1093/mnras/stac1983) | The secondary eclipse was already lost. The primary should disappear around 2029. An inclined third orbit changes our viewing angle. | Compare a numerical forecast from their elements against the later **widths**, even allowing arbitrary eclipse depth and timing. |
| [Borkovits et al. 2025, Table A.5 and Appendix B](https://arxiv.org/abs/2502.09480) | Kepler, TESS and Baja **times** already fitted. Outer period 919.7 ± 0.8 d, inner total 1.36 ± 0.02 solar masses. | Later TESS seasons were reserved within this analysis. They are public data already studied for timing. |
| [Gaia DR4](https://gea.esac.esa.int/archive/) · 2073820874376609536 | Outer period 911.75 ± 4.96 d, inclination 112.20 ± 1.34°, apparent semimajor axis 0.632 ± 0.018 mas. | A free sky projection at the 2022 photometric phase gives 112.15° and 0.634 mas. The specified comparison against other stars failed. |
| [Cañas et al. 2023, Table 1](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/ApJS/265/50) and [SDSS DR17](https://www.sdss4.org/dr17/irspec/radialvelocities/) | 19 visits in 768 days, flagged as a planet false positive. The survey already reports two correlation components on 13 visits. | Recover the opposing motion over all visits and measure the mass split. The original paper's mass ratio came from the photodynamical model. |

### Physical scale

The 2022 model gives a K dwarf and a cooler M dwarf with an even lighter companion orbiting the pair. The inverse DR4 parallax distance is about 372 pc (1,214 light-years). The 2022 fit gave 353 pc. Differences between photometric and orbital distances matter for the predicted angular motion.

| Quantity | Published model, 2022 | This check |
|---|---|---|
| Inner period at the model epoch, eccentricity | 7.946521 d, 0.45866 | Used as inputs. The observed interval between eclipses need not equal the osculating period. |
| Stellar masses, in Suns | 0.773, 0.510, 0.153 | Illustrative inner masses 0.74 and 0.56, total 1.31. No new mass for the third star. |
| Radii in Suns, temperatures in K | 0.728, 0.505, 0.184 and 5,079, 3,693, 2,911 | Adopted. A joint refit could change the radii and the disappearance date. |
| Velocity semiamplitudes | 52.05 and 78.48 km/s | About 56.5 and 74.6 km/s conditional on the orbital shape. |
| Inner mass ratio | 0.665 (+0.031, −0.042) | Residual spectra 0.758. A two-peak fit gives 0.792. Use about 0.76 ± 0.04 across methods and controls. |
| Outer period, inclination | 917 d, 67.65° | Gaia favors the mirror inclination 112.35° allowed by the eclipse data. The sky orbit alone does not determine the inner ascending node. |

## How the test works

### 1 · Separate changing width from changing brightness

We used every available Kepler long-cadence quarter and TESS full-frame sector at all four positions in the 2022 study. We propagated the published three-body elements, corrected only the calendar with Kepler and calibrated the ratio of half-depth width to predicted width on 2019–21 TESS. The 2022 and early 2024 measurements came next. We recorded the eight projected times for late 2024 before examining those sectors. Seven landed on usable data. See [the record of decisions](JOURNAL.md).

For each eclipse we fit a baseline, slope, centre, amplitude and symmetric profile integrated over each exposure (30, 10 or 3⅓ min). A larger aperture adds unrelated light. It need not change the measured width. We also tried a curved baseline, two other apertures and two other shapes. We keep poorly sampled or unconstrained comparison events in the [replay](REPRODUCE.md).

| TESS window | Usable primary eclipses | Depth, parts per thousand | Minutes at half depth | Forecast, min |
|---|---:|---:|---:|---:|
| 2019 · 14–15 | 6 | 72.1 ± 3.3 | 73.1 ± 3.9 | 72.1, calibration |
| 2021 · 41 | 3 | 49.0 ± 2.1 | 64.2 ± 3.1 | 65.3, calibration |
| 2022 · 54–55 | 6 | 39.8 ± 3.8 | 61.3 ± 3.6 | 63.5 |
| Early 2024 · 74 | 3 | 28.6 ± 2.2 | 57.2 ± 4.9 | 58.4 |
| Late 2024 · 81–82 | 7 | 19.9 ± 1.0 | 52.4 ± 3.6 | 53.2 |

We take medians per sector and weight sectors equally within each window. The planned comparison averages the first two windows against the last two. It gives **36.3 ± 8.1 parts per thousand less light lost and 13.9 ± 4.1 minutes less time at half depth**. Errors include actual event scatter, injected signals, fitting uncertainty, differences between sectors and the largest change across the reduction variants. They are working scales. If all four window errors conspire in the direction of the trend, the duration change falls from 3.41 to 1.78 scales, below the two-scale requirement.

On the seven reserved events the changing widths reduce the weighted squared residuals by **33.29 and 10.79** in the two sectors relative to constant early width, or by 20.06 and 2.80 relative to 2021 alone. Both rivals can change depth, centre and trend separately on every event. The maximum fitted timing correction among all 25 primaries is 6.6 minutes or less. Allowing the direction of closest approach to turn while holding the tilt fixed gives a five-window cost of 16.25, versus 0.42 for the changing tilt. These are diagnostic costs, without a tail probability.

**Could it be a blend?** The missing light itself fell from 72–76 to 23–25 electrons/s in the final sectors. Its centroid is within 0.14 TESS pixel of the star there. Unresolved light or starspots could bias an individual width. A second telescope helps. On 11 nights of [ZTF DR24](https://irsa.ipac.caltech.edu/Missions/ztf.html) the changing profile scores 5.44 versus 20.38 for an unchanging eclipse, with one common depth multiplier per model. The preference survives every single-night deletion at the adopted phase. It weakens with a 15-minute shift. Only two useful measurements are in 2024 and none is in eclipse after TESS.

### 2 · Check the third star on the sky

The 2022 model predicts nearly the same separation and speed at mid-eclipse in 2019 and 2024. What changes is the projected offset of the stellar centres, from 73% to 87% of the sum of the radii. At 100% they no longer overlap.

On 92 Gaia crossings we fit position, proper motion and parallax, then add the predicted eccentric orbit with free size and sky angle, trying both mirror orientations. The gain is 531.46 weighted squared residual units. Deleting any one semester leaves at least 346.56. **Four of 120** stars nearby in colour, magnitude and position gain more. Those four have large unrelated residuals. The predicted orbit removes 96.4% of the target's initial cost versus at most 61.2% in the field, a useful retrospective comparison. The raw test still failed. At the DR4 parallax the 2022 light and mass fractions predict only 0.582 mas, or 0.600 mas for a dark tertiary. The match in angle is better than the match in scale. Gaia's combined spectroscopic and astrometric fit also failed.

### 3 · Weigh the pair from opposing motion

We shifted no infrared spectrum using the predicted secondary motion. [SDSS](https://www.sdss4.org/dr17/irspec/spectra/) supplies the visits in the brighter star's frame. Subtract the mean absorption pattern there, then find the speed ratio that best lines up the **remaining** absorption features. For mass ratio q, the fainter star moves at 1/q times the brighter star's speed in the opposite direction about their common centre. In the brighter star's frame their separation changes by 1 + 1/q times the brighter star's velocity change after removing the common outer motion.

All 171 pairs of visits enter the calculation. They share 19 nights. The three wavelength ranges give 0.758, 0.762 and 0.749. Building the templates separately returns 0.760 through 2019 and 0.751 in 2020, with one unreliable spectral region in each split. The best mean correlation is 0.153 versus 0.106 at the older ratio, 0.023 for a stationary contaminant, 0.047 for absorption fixed to Earth and 0.007 for reversed motion. None of 256 velocity permutations reached 0.153. This tests the motion, not the significance of revising q.

**Why allow ±0.04?** Deleting 90-day blocks gives only 0.002 scatter on the jackknife scale. The method missed two independently measured ratios by 0.012 and 0.019. Synthetic line systems on reordered spectra missed by up to 0.038, and fitting the pipeline peaks instead moves the answer by 0.034. A 2% change of the primary velocity scale at fixed separation moves q by about 0.027. We round the largest of these individual stresses up to 0.04. That is a sensitivity range, not a calibrated 68% interval. The illustrative individual masses can span roughly 0.61–0.92 and 0.48–0.66 solar masses if the ratio and velocity scale move independently to their extremes.

## The full sample and the strongest objections

| KIC | TESS events in range / covered / bounded, both eclipse types | What survived | Gaia comparison |
|---|---:|---|---|
| 6964043 | 40 / 34 / 28 | **Suggestive** return of weak eclipses. Fixed-time depths of 3.5–8.8 ppt in six later sectors, unlike 2019. | No published DR4 orbit in the checked tables. One semester deletion gives gain 21.8. |
| 5653126 | 11 / 8 / 8 | Secondary width falls from 10.4 to 6.5 h. Only five covered secondaries. | DR4 outer period 967.82 d. Predicted primary velocities fail. |
| 5731312 | 53 / 50 / 37 | All 25 covered primary profiles constrained. No comparable secondary. | Published outer orbit. Fails the raw field-rank rule. |
| 8023317 | 28 / 23 / 18 | Primary stays near 4.2%. Three weak secondary fits do not converge. | DR4 inner 16.579 d and outer 608.20 d. Minimum deletion gain 24.5. |

The best objection to the mass revision is that the same pipeline determines the bright star's speed and puts the spectra in its frame. A second instrument resolving **both** stars could overturn it. The strongest objection to a precise end date is that the 2022 inputs are rounded marginal estimates, without their joint uncertainties. At fixed geometry the nominal last graze is 31 January 2029, or 7 February if we change only q to 0.758. Changing the tilt by 0.15° and the fractional radii within their quoted ranges can bring the last crossing forward to January 2027 or leave eclipses at the end of our December 2029 integration. **Do not schedule around a claimed last date.** A joint fit to light, spectra and sky positions is missing.

## External Handoff

1. Tamás Borkovits and the Baja team could compare their joint orbital samples with the 25 measured widths.
2. The APOGEE eclipsing-binary team could check both line systems against independent stellar templates.
3. An optical double-lined orbit near both velocity extremes would decide whether the older mass split survives.
4. A full eclipse plus baseline on both sides in each of 2027 and 2028 would test the rate of narrowing.
5. If widths level off, revisit the tilt forecast. If they keep falling, refit the three-body model before predicting the last eclipse.
