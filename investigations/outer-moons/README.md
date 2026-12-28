# Varda’s measured position follows its moon’s orbit · Established signal, uncertain mass

Beyond Neptune, the little world Varda and its moon Ilmarë circle a common center every 5¾ days. **When Gaia sees them farther apart along its scan, the pair looks fainter and the measured position shifts away from the moon.** In the 20 scans with the widest projected separations, the fitted shift is about 4½ milliarcseconds at their mean separation, equivalent to about 150 km at Varda. The direction matters. Light from the moon pulls an unresolved image *toward* it. Gravity puts Varda on the opposite side of their common center.

**Probable gravitational motion.** We predicted where the moon should be using other telescopes. The predicted motion improved the fit on 14 reserved Gaia scans, modestly. A separate ALMA image places Ilmarë within 5.4 milliarcseconds of the prediction. That checks the direction and orbital phase. One image cannot weigh the moon.

**Inconclusive density.** A calibration on another distant moon gives Ilmarë 4.7% of the system mass. A model used for binary stars gives 11.5% and fits just as well. Even a 13.8% share, consistent with equal densities, fits if the response is broad enough. We cannot yet say whether Ilmarë is unusually porous, an important distinction for models of how large moons formed. The only other test system, Salacia and Actaea, failed the Gaia detection tests. **Priority remains unresolved.** Both moons, their orbits and the ALMA detections were known.

![ALMA images of the two pairs, the sign of Gaia's displacement along each scan, and how the mass estimate changes with the image model. Varda shows a shift away from the moon at wide separation. The signal is inconclusive for Salacia.](moons.png)

*Figure 1.* A and D show the central 0.5″ in archival ALMA maps at 0.87 mm, north up and east left. Cyan rings mark predictions, with a common 36 mas display radius. The stretch runs from −2.8 to +10 times the local noise and saturates the primaries for display. D combines two dates. B and E show individual scans after subtracting the smooth solar orbit correction at the calibrated fit, with positive displacement toward the moon. Bars show the larger of the residual RMS and within-transit scatter divided by √N. Colors identify the original split, while curves use all dates. C and F refit the smooth path at each mass. Follow the flat black line in C to see why the mass is uncertain. Lower is better.

## What the measurements add

| System | Prior measurements and physical alternatives | Gaia DR4 test here |
|---|---|---|
| Orcus–Vanth, calibration | [Brown et al. 2010](https://web.gps.caltech.edu/~mbrown/papers/ps/orcus.pdf) measured the relative orbit. [Brown & Butler 2023](https://arxiv.org/abs/2307.04848) measured Vanth’s mass fraction **0.137 ± 0.013** with ALMA. | 69 scans give 0.133 with no supplied mass. Using only scans retained for Gaia’s solar orbit gives 0.112. |
| Varda–Ilmarë | [Grundy et al. 2015](https://arxiv.org/abs/1505.00510) measured the light contrast. [Proudfoot et al. 2026](https://arxiv.org/abs/2605.28636) updated the orbit, with evidence of departures from a simple ellipse. [Kiss et al. 2025](https://doi.org/10.5194/epsc-dps2025-905) resolved Ilmarë with ALMA and estimated moon/primary mass ratios **0.11 or 0.16** from assumed densities. | 47 scans. Positional RMS falls from **3.76 to 2.74 mas**. The moon also changes how much light Gaia recovers. Both prior ratios remain viable. |
| Salacia–Actaea | [Stansberry et al. 2012](https://doi.org/10.1016/j.icarus.2012.03.029) found ΔV ≈ 2.37. [Collyer et al.](https://arxiv.org/abs/2509.02734) report synchronous rotation and explore ratios **0.013–0.037**. Kiss et al. estimate **0.044 or 0.10**. | 24 usable scans. RMS falls from 2.93 to 2.62 mas. Nearly one in eight shuffled trials does as well. No mass assigned. |

| Physical quantity | Varda–Ilmarë | Salacia–Actaea |
|---|---:|---:|
| Median Gaia distance | 46.70 au, 6.99 billion km | 44.73 au, 6.69 billion km |
| Mutual period and relative semimajor axis | 5.750824 d, 4,815 ± 29 km | 5.49389 d, 5,700 km |
| Total mass from published orbit | (2.675 ± 0.049) × 10²⁰ kg | (4.861 ± 0.076) × 10²⁰ kg |
| Primary and moon diameters from Kiss et al. | 740 and 403 ± 40 km | 838 ± 44 and 393 ± 33 km |
| Moon’s share of visible light from contrast | 16.8% | 10.1% |

## How we tested the pull

**One prediction per scan.** We took both single-moon systems with new satellite sizes in the Kiss et al. comparison. We registered the published orbits against 15 and 17 relative positions from Hubble and ground telescopes, prior to fitting either Gaia series. We projected the light-time corrected vector onto Gaia’s actual scan direction. The sign and 5.75-day clock were supplied externally. No search over periods. We reduced 403 Varda and 179 Salacia CCD positions to transit medians, excluding just one two-CCD Salacia transit. We allowed six smooth corrections to position and velocity around the Sun.

**Gravity and light.** Let x be signed separation in milliarcseconds (mas), β the moon’s share of the light and B its share of the mass. We fit the displacement x[β exp(−x²/2w²) − B]. The first term approximates the light that a one-source fit attributes to the target. The second is the primary’s orbit. We chose w = 55 mas on Orcus, where the fit preferred 54 mas. The competing 90 mas model follows [Holl et al. 2023, Eq. 6](https://arxiv.org/abs/2212.11971), using the peak of two overlapping profiles. Neither response is a calibration of Gaia’s moving-object images at every magnitude.

**Frozen tests.** We fit the first two thirds of date groups, committed [signed predictions](https://github.com/EricHe98/astronomy-research/commit/8fe0672da757e1b81de3a9fb7a9abf93ae869d2c) and compared the last third against zero after removing the six smooth terms locally. The archive orbit itself used both subsets. On all dates we divided the reduction in squared error by the original mean squared residual. Nine comparison bodies set a threshold of 7. We also required a phase-shuffle probability below 0.025 for each of the two targets and a consistent reserve.

| Test | Varda | Salacia |
|---|---:|---:|
| Transit groups, training + reserved scans | 28 groups, 33 + 14 scans | 17 groups, 16 + 8 scans |
| Reserved RMS before → after fixed prediction | 3.39 → 3.10 mas | 0.59 → 0.53 mas |
| Reserved template length, fitted scale for diagnosis | 7.11 mas, 0.76 | 0.24 mas, 5.18, effectively no leverage |
| Full normalized improvement | **22.05** | **4.83**, failed |
| Date-wise phase shuffles at least as good | **0/8,192**, resolution 1/8,193 | **981/8,192**, failed |

The shuffle tests alignment with the external orbit, including the changing light. It cannot assign a significance to gravity alone. Salacia has just two residual dimensions in reserve. Its late-only fit even changes sign.

## What keeps the mass uncertain

A retrospective split lets each separation range have its own displacement per unit separation. On Varda’s 20 scans wider than 105 mas, the position moves **away** by 3.53 ± 0.72% of the separation, using the larger date-group or year jackknife error. At the mean 126 mas this gives 4.45 mas. The eight closest scans below 55 mas are brighter by **0.203 ± 0.025 mag** after correcting for observer distance, close to the 0.200 mag expected if all moonlight were included or lost. This checks blending on the same visits. The widths that describe flux and position need not coincide.

| Varda model | B | Primary orbit radius | Ilmarë mass | Density at 403 km | RMS |
|---|---:|---:|---:|---:|---:|
| Light alone, width 55 mas | 0 | 0 | — | — | 4.78 mas |
| Orcus calibration | 0.0467 | 225 km | 1.25 × 10¹⁹ kg | 0.36 g/cm³ | 2.742 mas |
| Stellar profile, 90 mas | 0.1152 | 555 km | 3.08 × 10¹⁹ kg | 0.90 g/cm³ | 2.690 mas |
| Kiss ratio 0.11, best width 92 mas | 0.0991 | 477 km | 2.65 × 10¹⁹ kg | 0.77 g/cm³ | 2.678 mas |
| Kiss ratio 0.16, best width 133 mas | 0.1379 | 664 km | 3.69 × 10¹⁹ kg | 1.08 g/cm³ | 2.741 mas |

The ratio q compares moon with primary, so B = q/(1+q). Radius here means semimajor axis about the mass center. At fixed 55 mas the date-group error on B is 0.0054. Changing width from 40 to 75 mas, contrast by ±15% and profile shape gives **0.027–0.106** before statistical error. The broader fits above go further. These are sensitivity examples, not confidence bounds. A 10% diameter uncertainty alone adds about 30% density uncertainty. [Other thermal modeling](https://arxiv.org/abs/2605.22296) permits a still wider size range.

**Strongest objection.** The instrument could shift the image differently on different scans. Even the 105 mas division was chosen after inspection. If the only constraint is that moonlight pulls toward the moon, a weighted lower bound on B is just 0.018 ± 0.010 on all dates. That is weak. The gravitational interpretation depends on a reasonably smooth response to separation. The [journal](JOURNAL.md) includes the unsuccessful checks and [replay](REPRODUCE.md) covers every scan.

## External Handoff

1. C. Kiss and the Konkoly Observatory team could compare the resolved ALMA positions with the thermal models.
2. B. Proudfoot and W. Grundy’s Lowell Observatory collaborators could propagate the non-Keplerian orbit to new epochs.
3. The Gaia DPAC Solar System team could test the position and flux responses on simulated moving pairs near G = 20.
4. A follow-up team could measure Varda against background calibrators at opposite elongations across two or more orbits, aiming for ≲2 mas relative precision per epoch.
5. A primary semimajor axis near 225 versus 555–665 km would separate the low-mass and heavier interpretations. Significant motion in the opposite direction would overturn the reflex interpretation.
