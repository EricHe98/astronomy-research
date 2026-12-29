# Varda’s shadow and a moon’s pull · Suggestive mass estimate for Ilmarë

Varda and its moon circle a common balance point beyond Neptune. Usually Gaia sees their light mixed together. On 10 September 2018, five observers watched Varda cover a star for about a minute. **The star’s disappearance tells us where the solid world was, even with the moon shining beside it.**

The shadow center missed Gaia’s fitted balance point by **about 370 km, almost exactly in the direction of the moon**. Ilmarë lay about 4,750 km from Varda on the sky. Dividing the two distances suggests it carries **about 8% of the pair’s mass, uncertain by about 3 percentage points**. The same calculation missed six comparison shadows on five other worlds by much less.

**Suggestive mass estimate, one shadow.** Separate Hubble pictures show Varda moving the expected way when the moon switches sides. Too few stars tie those pictures to the sky to verify the mass precisely. The shadow itself traces the shape of Varda, which need not be centered on its mass. A second shadow when Ilmarë is on the other side could show whether the offset really reverses.

![Five shadow tracks outline Varda. The balance point inferred from Gaia lies toward Ilmarë, well beyond the offsets measured for five comparison bodies.](shadow.png)

*Figure 1.* Each segment in A joins a disappearance to a reappearance. Small circles represent timing errors converted to distance. In B the arrow gives the moon’s direction, with its full distance off the plot. Diamonds show the geometry for three assumed mass shares. The oval has one-error semiaxes. In C the comparison points are actual prediction errors, once with a smooth orbit alone and again with extra freedom to absorb moonlight. Varda’s bar includes a 2 milliarcsecond (mas) shadow allowance. **1 mas spans 33.8 km at Varda.**

**Established alignment with the moon’s 5¾-day orbit. Probable gravitational motion of Varda.** As the moon moves farther from Varda along Gaia’s scan direction, the pair looks fainter and Varda’s position shifts *away* from the moon. Light from an unresolved moon would pull the measured position toward it. A bright or dark region on Varda rotating in step with the moon could also move the apparent center. ALMA checks the moon’s direction to 5.4 mas but cannot locate the balance point here. Salacia, the only other target, failed the detection tests.

**Credit and scope.** [Souami et al.](https://arxiv.org/abs/2008.04818) measured the shadow. [Proudfoot et al.](https://doi.org/10.3847/PSJ/ae77fa) connected its orientation to the moon. [Liu et al.](https://meetingorganizer.copernicus.org/EPSC2026/EPSC2026-207.html) already reported deriving component masses from Gaia in a study including this pair. Their abstract gives no value for Ilmarë. [Gary Aryg, 26 December 2026](https://doi.org/10.5281/zenodo.25647332) already used Gaia DR4 to weigh trans-Neptunian moons with Orcus–Vanth as a control. **Priority unresolved.** Our contribution is a reproducible comparison of the measured silhouette with the Gaia-only orbit and a check on other bodies.

## What Gaia alone can tell us

![ALMA images of the two pairs, the sign of Gaia's displacement along each scan, and how the mass estimate changes with the image model. Varda shows a shift away from the moon at wide separation. The signal is inconclusive for Salacia.](moons.png)

*Figure 2.* A and D show the central 0.5″ in archival ALMA maps at 0.87 mm, north up and east left. Cyan rings mark predictions, with a common 36 mas display radius. The stretch runs from −2.8 to +10 times the local noise and saturates the primaries for display. D combines two dates. B and E show individual scans after subtracting the smooth solar orbit correction at the calibrated fit, with positive displacement toward the moon. Bars show the larger of the residual RMS and all-strip scatter divided by the square root of the clean count. Colors identify the original split, while curves use all dates. C and F refit the smooth path at each mass. Follow the flat black line in C to see why the mass is uncertain. Lower is better.

## What the measurements add

| System | Prior measurements and physical alternatives | Gaia DR4 test here |
|---|---|---|
| Orcus–Vanth, calibration | [Brown et al. 2010](https://web.gps.caltech.edu/~mbrown/papers/ps/orcus.pdf) measured the relative orbit. [Brown & Butler 2023](https://arxiv.org/abs/2307.04848) measured Vanth’s mass fraction **0.137 ± 0.013** with ALMA. | 69 scans over 1,844.5 d give 0.134 with no supplied mass. Using only scans retained for Gaia’s solar orbit gives 0.112. |
| Varda–Ilmarë | [Grundy et al. 2015](https://arxiv.org/abs/1505.00510) measured the light contrast. [Proudfoot et al. 2026](https://arxiv.org/abs/2605.28636) updated the orbit, with evidence of departures from a simple ellipse. [Kiss et al. 2025](https://doi.org/10.5194/epsc-dps2025-905) resolved Ilmarë with ALMA and estimated moon/primary mass ratios **0.11 or 0.16** from assumed densities. | 47 scans. Positional RMS falls from **3.95 to 2.73 mas**. The moon also changes how much light Gaia recovers. Both prior ratios fit the Gaia scans alone. |
| Salacia–Actaea | [Stansberry et al. 2012](https://doi.org/10.1016/j.icarus.2012.03.029) found ΔV ≈ 2.37. [Collyer et al.](https://arxiv.org/abs/2509.02734) report synchronous rotation and explore ratios **0.013–0.037**. Kiss et al. estimate **0.044 or 0.10**. | 21 usable scans. RMS falls from 3.44 to 3.22 mas. 2,517 of 8,192 shuffles do as well. No mass assigned. |

| Physical quantity | Varda–Ilmarë | Salacia–Actaea |
|---|---:|---:|
| Median Gaia distance | 46.70 au, 6.99 billion km | 44.62 au, 6.67 billion km |
| Mutual period and relative semimajor axis | 5.750824 d, 4,815 ± 29 km | 5.49389 d, 5,700 km |
| Total mass from published orbit | (2.675 ± 0.049) × 10²⁰ kg | (4.861 ± 0.076) × 10²⁰ kg |
| Primary and moon diameters from Kiss et al. | 740 and 403 ± 40 km | 838 ± 44 and 393 ± 33 km |
| Moon’s share of visible light from contrast | 16.8% | 10.1% |

## How we tested the pull

**One prediction per scan.** We took both single-moon systems with new satellite sizes in the Kiss et al. comparison. We registered the published orbits against 15 and 17 relative positions from Hubble and ground telescopes, prior to fitting either Gaia series. We projected the light-time corrected vector onto Gaia’s actual scan direction. The sign and 5.75-day clock were supplied externally. No search over periods. The **primary reduction** retains successful centroids (astrometric_outcome_ccd = 1 and al_pos_info = 2) irrespective of Gaia’s own solar-orbit rejection. This leaves 349/403 Varda and 134/179 Salacia CCDs before requiring at least three per transit. We take a median per transit. Quality filtering is retrospective. We allowed six smooth corrections to position and velocity around the Sun.

**Gravity and light.** Let x be signed separation in milliarcseconds (mas), β the moon’s share of the light and B its share of the mass. We fit the displacement x[β exp(−x²/2w²) − B]. The first term approximates the light that a one-source fit attributes to the target. The second is the primary’s orbit. We chose w = 55 mas on Orcus, where the frozen fit preferred 54 mas and clean scans prefer 53. At fixed width the clean Orcus residual sum of squares (RSS) is 62.0 mas² against 166.6 mas² for the stellar prescription below. The original reduction gave 76.1 against 177.1. Transferring that preference to a fainter, closer pair remains uncertain. The competing 90 mas model follows [Holl et al. 2023, Eq. 6](https://arxiv.org/abs/2212.11971), using the peak of two overlapping profiles. Neither response is a calibration of Gaia’s moving-object images at every magnitude.

**Frozen tests, historical reduction.** All scores in this table use the original finite centroids, including 50 Varda, 44 Salacia and 72 Orcus strips flagged 11 with missing along-scan information. In our recorded commit sequence we fit the first two thirds of date groups, saved [signed predictions](https://github.com/EricHe98/astronomy-research/commit/8fe0672da757e1b81de3a9fb7a9abf93ae869d2c) and compared the last third against zero after removing the six smooth terms locally. This sequence documents the analysis history. It cannot independently date first inspection. The archive orbit itself used both subsets. On all dates we divided the reduction in squared error by the original mean squared residual. Nine comparison bodies set a threshold of 7. We also required a phase-shuffle probability below 0.025 for each of the two targets and a consistent reserve.

| Test | Varda | Salacia |
|---|---:|---:|
| Transit groups, training + reserved scans | 28 groups, 33 + 14 scans | 17 groups, 16 + 8 scans |
| Reserved RMS before → after fixed prediction | 3.39 → 3.10 mas | 0.59 → 0.53 mas |
| Reserved template length, fitted scale for diagnosis | 7.11 mas, 0.76 | 0.24 mas, 5.18, effectively no leverage |
| Full normalized improvement | **22.05** | **4.83**, failed |
| Date-wise phase shuffles at least as good | **0/8,192**, resolution 1/8,193 | **981/8,192**, failed |

**What changes with good centroids?** The same split leaves 33 + 14 Varda and 13 + 8 Salacia visits. Refitting early clean data, Varda’s reserved RMS falls from 3.12 to 2.75 mas. The full score is 24.53, with 0/8,192 phase shuffles as good. Salacia’s reserve has two residual dimensions, its RMS falls from 2.19 to 2.11 mas and its full score is 2.54. Its late mass estimate even changes sign between reductions. **The shuffle tests moonlight and gravity together.** It gives no gravity-only false-alarm probability.

## Measuring the distance to the balance point

**A second observation, a different measurement.** We [set out the test](https://github.com/EricHe98/astronomy-research/commit/42dea08209421e5dcfe9a01665cbe46eb8622c81) after the Gaia search. We fit the common path around the Sun to 47 Gaia visits alone. In each of three ranges of projected separation, the light can shift the reported position by a different fraction of that separation, of either sign. No moon mass is supplied. We then compare the path with the position from the five shadow tracks. Those tracks give one independent epoch. The stellar reference frame is shared with Gaia.

| At 03:34 UTC on 10 September 2018 | East (mas) | North (mas) | Meaning |
|---|---:|---:|---|
| Moon relative to Varda | −67.0 | +123.3 | Orbit from resolved images, 140.4 mas projected separation |
| Fitted balance point relative to shadow center | −5.76 | +9.40 | 11.01 mas along the orbit vector, only +0.57 mas across it |
| Scatter from removing whole years | 3.06 | 1.76 | Correlated components. Along and transverse errors 2.89 and 2.03 mas |
| Same event, [PDS reduction](https://doi.org/10.26033/ehqs-jp27) | −6.08 | +9.56 | 8.1% mass share using the archived star and virtual observing site |

If **s** points from Varda to its moon and **d** from Varda to the fitted balance point, the mass fraction is **B = (d · s) / (s · s)**. We find 0.0784. The error from removing observing dates is 0.014 and from removing years 0.021. Including the comparison scatter gives 0.022, or **0.025** with the larger 2 mas allowance in the PDS record. These are uncertainty scales based on just five years. Including the flagged CCDs gives 0.0707 ± 0.0278. Removing all clean scans within a year of the event gives 0.096.

| Physical interpretation | Estimate | What limits it |
|---|---|---|
| Moon / primary mass ratio | 0.085, roughly ±0.029 | [Proudfoot et al.](https://arxiv.org/abs/2605.28636) use ≈0.08 in a tidal estimate. Agreement with an assumption is no independent mass check. |
| Ilmarë mass | (2.1 ± 0.7) × 10¹⁹ kg | Published total mass and the shadow estimate |
| Varda’s orbital radius around the balance point | 378 ± 121 km | Semimajor axis. The projected distance at the event was about 372 km. |
| Density if Ilmarë is 403 km across | ≈0.61 g/cm³ | Mass error alone contributes ≈0.20 g/cm³. A 10% diameter error changes density by about 30%. |
| Moon diameter for equal densities | ≈326 km if Varda is 740 km across | A size this small remains possible. **Inconclusive** density contrast. |

**What could fool us?** With no lunar terms the shadow still gives 7.7%, while a smooth cubic response gives 8.3%. The five comparison bodies give 1.10 mas RMS per coordinate. But they cannot test a bias unique to Varda. A 34 km shift between its geometric center and mass center would move the result by up to 0.7 percentage point. A second well-timed shadow at an opposite orbital phase matters more than another fit to the same observations.

## Hubble saw the moon switch sides

On 1 September 2010 Ilmarë was south of Varda. On 27 September it was north. After fitting the two sources separately and removing the shared path around the Sun, Varda moved **17.5 mas** opposite the change in the moon’s position. The shadow estimate predicts **21.5 mas**. With a path fitted to 164 Pan-STARRS positions instead of Gaia’s observations of Varda, we get **18.0 mas**. Two visits 32 hours apart on the same Hubble camera give 13.6 against 13.5 mas expected.

**Suggestive agreement.** The two optical reference stars give 13.3 and 21.7 mas separately. One very red infrared reference gives 28.8 alone. Sensitivities of 8–13 mas exceed the planned 6 mas limit. Both paths still depend on the same stars with Gaia coordinates to register the pictures. The images also contributed to the relative orbit. They do not supply a second precise mass or independently rule out zero motion.

## Why Gaia alone leaves the mass uncertain

**A sign test for gravity.** We let the position move by a different fraction of the moon’s separation in each of three bins. Forcing all three shifts to point toward the moon or be zero gives RSS 710.5 mas². Allowing either direction gives 366.8 mas² (643.9 → 370.2 in the original reduction). On the 20 scans at ≥105 mas the position moves **away** by 3.95% of the separation, with 0.66 percentage point date-group and 0.90 point year-deletion uncertainties. That is 4.99 mas at the mean 126 mas. The bin edges were chosen after inspection. The improvement tests the direction of the shift under this model, without a calibrated gravity significance.

The eight closest scans below 55 mas are brighter by **0.202 ± 0.021 mag** after correcting for observer and solar distances, close to the 0.200 mag expected for including or losing all the moonlight. The widths that describe flux and position need not coincide. A moving surface pattern would have to shift Varda’s center of light by nearly half its apparent radius to explain the wide-scan result alone. The [journal](JOURNAL.md) quantifies this alternative.

| Varda model | B | Primary orbit radius | Ilmarë mass | Density at 403 km | RMS |
|---|---:|---:|---:|---:|---:|
| Light alone, width 55 mas | 0 | 0 | — | — | 4.95 mas |
| Orcus calibration | 0.0493 | 237 km | 1.32 × 10¹⁹ kg | 0.39 g/cm³ | 2.731 mas |
| Stellar profile, 90 mas | 0.1178 | 567 km | 3.15 × 10¹⁹ kg | 0.92 g/cm³ | 2.710 mas |
| Kiss ratio 0.11, best width 89 mas | 0.0991 | 477 km | 2.65 × 10¹⁹ kg | 0.77 g/cm³ | 2.686 mas |
| Kiss ratio 0.16, best width 129 mas | 0.1379 | 664 km | 3.69 × 10¹⁹ kg | 1.08 g/cm³ | 2.779 mas |

The ratio q compares moon with primary, so B = q/(1+q). Radius here means semimajor axis about the mass center. At fixed 55 mas the date-group error on B is 0.0051. Changing width from 40 to 75 mas, contrast by ±15% and profile shape gives **0.030–0.109** before statistical error. The broader fits above go further. These are sensitivity examples, not confidence bounds. A 10% diameter uncertainty alone adds about 30% density uncertainty. [Other thermal modeling](https://arxiv.org/abs/2605.22296) permits a still wider size range.

**Strongest objection to the Gaia-only measurement.** A moving image can be fitted differently at different scan angles. Even the 105 mas division was chosen after inspection. If moonlight only pulls toward the moon, the weighted lower bound on B from the scans alone is just 0.020 ± 0.010. The [journal](JOURNAL.md) includes the failed tests, alternative responses and all comparison events. The [replay](REPRODUCE.md) includes the shadow reconstruction.

## External Handoff

1. C. Kiss and the Konkoly Observatory team could compare the resolved ALMA positions with the thermal models.
2. B. Proudfoot and W. Grundy’s Lowell Observatory collaborators could propagate the non-Keplerian orbit to new epochs.
3. The Gaia DPAC Solar System team could test the position and flux responses on simulated moving pairs near G = 20.
4. The Lucky Star occultation network could measure another multichord shadow with Ilmarë on the opposite side and aim for ≲2 mas precision.
5. A roughly 10 mas offset that follows the moon would support the mass estimate. A fixed sky offset or a wrong transverse direction would challenge it.
