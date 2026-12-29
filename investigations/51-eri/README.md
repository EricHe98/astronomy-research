# 51 Eridani · A fast stellar rhythm and limits on a hidden giant

A young star has a planet on a surprisingly stretched orbit. Could a heavy neighbor have kicked it there? [Balmer and colleagues](https://arxiv.org/abs/2611.25120) drew a specific example just before Gaia released its individual positions. In their example a companion weighing 20 Jupiters pulls the star around once every 219 days on a nearly circular path.

**Inconclusive for the proposed companion.** The useful result is a set of limits on circular orbits, one period at a time. At about 219 days, the limit is **13 Jupiter masses** in the known planet’s plane. Allow any tilt and it rises to **20.8** across the tested reductions, missing our pre-set requirement of less than 20. Stretch the orbit and even the combined positions and velocities can miss the same heavy body.

**Established, a separate 1.85-day rhythm in both velocity and light.** Gaia lists it as a spectroscopic orbit. It matches the strongest oscillation previously seen by TESS, and the light wave persists in two later seasons through November 2026. A stellar oscillation is a **probable contributor**. Whether an orbit contributes to the velocity is **inconclusive**. This much faster signal cannot be the 219-day wobble.

![Mass ceilings and the projected 219-day stellar path above Gaia velocities and two later TESS light curves folded on the same 1.85-day cycle.](orbits.png)

*In A, higher means less sensitive. Very high ceilings run off the top, notably near one year where Earth's motion can hide a companion. The curves connect tested periods. In B the dashed orange circle projected on the sky and the dotted teal ellipse have the same mass and period. We plot each path about its geometric center because a fixed offset is absorbed in the star’s coordinates. The two disks illustrate the noise allowance at opposite tips of the blue fit, not independent positional measurements. C and D use the same phase origin. D compares the old light-wave prediction with new observations. The latest peak arrives a little later.*

## What was known and what changes

| Prior evidence | Here |
|---|---|
| [Macintosh et al. 2015](https://arxiv.org/abs/1508.03084) imaged planet b. [Maire et al. 2019](https://arxiv.org/abs/1903.07620) and [De Rosa et al. 2020](https://authors.library.caltech.edu/records/8n8sh-2wa25) already favored an eccentric orbit from relative positions. [Balmer et al. 2026, Tables 2–4 and Fig. 10](https://arxiv.org/abs/2611.25120) give b an eccentricity of 0.574 ± 0.003. Earlier Gaia position differences and imaging residuals motivated possible inner orbits near 0.8 and 2.1 au. | No inner orbit clears our search. The **mass–period limits** constrain heavy versions of these proposals. We do not refit their interacting system or measure the origin of b's eccentricity. |
| [Dupuy et al. 2022](https://arxiv.org/abs/2110.13173) put b below 11 Jupiter masses at 2σ. Balmer et al. caution against interpreting their 6.8 Jupiter mass estimate from short-baseline astrometry. | The stellar motion over five years relative to its 25-year average is compatible with a 4-Jupiter b. Similar offsets occur in bright controls. There is no precise new mass for b. |
| [Gaia DR4](https://gea.esac.esa.int/archive/) lists a 1.8526598 ± 0.0000836 d single-lined orbit, velocity semi-amplitude 0.901 ± 0.120 km/s, eccentricity 0.309 ± 0.114. Its poor goodness-of-fit statistic (7.35) cautions against a literal orbit. | A sine alone gives 0.806 ± 0.086 km/s. Three calcium lines reproduce it, but their residual shapes do not decisively vary at that period. |
| [Sepulveda et al. 2022, Table 1](https://arxiv.org/abs/2205.01103) identify a γ Doradus pulsator. Their strongest mode is 0.5398 ± 0.0005 cycles/day, 1.77 ± 0.04 millimagnitudes in TESS. They tentatively identify a Rossby wave, a global ripple moving across the rotating star. | Gaia's velocity frequency is 0.5397645 cycles/day. At this frequency the old light wave predicts structure five and six years after 2020. The four-sector local optimum is 0.539736 cycles/day. The match survives, exact phase locking remains open. |

The connection between the two short clocks was investigated **after** seeing both catalog values. Priority remains unresolved. We claim neither the first report of either clock nor discovery of a companion.

## How the heavy-companion test works

The sky and the spectrum see different parts of the same orbit. Gaia measures one direction on each pass. For each trial period we fit two position coordinates, two proper motions, parallax and a projected Kepler ellipse. We include the gravitational tug of b. We then ask how much extra movement the noise could conceal.

| Physical input or result | Value and use |
|---|---|
| 51 Eri A, HIP 21547 · [Elliott et al.](https://arxiv.org/abs/2401.01468) | 1.55 solar masses, 1.45 ± 0.02 solar radii, about 23 Myr old. Adopt 33.44 mas parallax (~98 light-years). DR4 gives 33.306 ± 0.034 mas, G = 5.16, RUWE 1.059. |
| 51 Eri b | 9.36 au, inclination 152.6°, node 37.1°. Bracket the nominal 4 Jupiter masses with 0 and 12. |
| Illustrated inner body | At 20 Jupiter masses and 219.15 d, separation scale 0.83 au and stellar semimajor axis 0.336 milliarcseconds (mas). The fit allows any phase. |
| Assumptions | One dark inner body, negligible displacement from its own light. Pointwise ceilings apply at the tabulated periods. No stability or occurrence inference. |

**Forecast before later positions.** Of 103 Gaia records, 97 had usable geometry and at least three measurements. The first 52 gave two [signed predictions](predictions.csv). On the later 45, ordinary motion plus b cost χ² = 60.78. Adding the frozen 219-day or best early 33.67-day motion worsened it to 71.08 or 77.59. This tests the specific forecasts, including their phases. It does not exclude other orbits.

**Full search.** We searched 30–2,600 d, including eccentric templates. Both known benchmarks returned within 5% of their periods. The best of 5,863 templates scored 30.00 against a required 40. Flipping residual signs by observing group gave 133/4,096 trials at least this strong. The strongest refined 43.73 d fit reaches the eccentricity cap and predicts a 3.93 km/s velocity wave absent from the spectra. The competing 714 d peak is much harder to test spectroscopically. Neither passes.

**Error budget.** Median internal error is 0.124 mas per visit plus a 0.10 mas floor from similar bright stars. At each circular period we add the largest 99th-percentile coefficient error from independent Gaussian noise and whole-group residual sign flips with 1- and 35-day gap boundaries. The angular semimajor axis is the largest singular value of the four fitted sky coefficients. Fixing b's plane leaves two coefficients. This construction gives a conservative **working sensitivity**, without calibrated 99% coverage. The [410-period table](limits.csv) preserves the annual blind spot and another near half a year (79.8 Jupiter masses at 183.14 d). Refitting individual Gaia detectors with a color term gives just 0.066 mas at 219.15 d, compared with 0.336 mas for the illustration. This is a sensitivity check using the same visits.

| Trial period | Circular ceiling, any plane | Circular ceiling, b's plane either way | Same plane at e = 0.35 | Recovery of 20 Jupiters, e = 0.10, random plane |
|---|---:|---:|---:|---:|
| 208.64 d (0.8 au) | 20.7 | 13.9 | 15.6 | 241/256 |
| 219.15 d (illustration) | 20.8 | 12.6 | 14.4 | 242/256 |
| 887.35 d (2.1 au) | 9.4 | 4.8 | 5.4 | 256/256 |

Ceilings in Jupiter masses take the largest over ten analysis variants. The last column counts recoveries within 15% of period above the search threshold in day-group resamples. Separations label periods for a 20-Jupiter body. The eccentric correction samples 256 pericenter times and takes the least favorable projection onto a circular fit. For 10 Jupiters at 219 days even in b's plane we recover just 115/256. At 139 sampled periods from 450 to 1,600 d, the any-plane circular ceiling stays below 13 Jupiters across the three common variants. Do not interpolate across gaps in sensitivity.

**Independent checks, retrospective.** We imposed the same 20-Jupiter circular orbit on the star's sky position, its line-of-sight velocity and the opposite shift in the imaged planet's position relative to the star. We optimized phase and orientation anew in each column. Positive numbers are extra χ² compared with omitting that body.

| Period | Gaia positions | + Gaia velocities | + SPHERE and VLTI/GRAVITY |
|---|---:|---:|---:|
| 208.64 d | 32.6 | 40.3 | 38.8 |
| 219.15 d | 14.1 | 20.0 | 25.2 |
| 231.50 d | −2.4 | 6.9 | 4.7 |
| 887.35 d | 264.4 | 273.2 | 312.0 |

Balmer’s 0.6 year is approximate. The digits in 219.15 d specify our calculation (0.6 × 365.25). They have no observational precision. After reoptimizing phase and orientation, the combined cost of a circular body falls from +25.2 there to **+3.5 at 225 d**. Keep 219.15 d but allow eccentricities of 0.65 or 0.80, and it falls to +1.7 or −6.8. These exploratory costs carry no probability interpretation. We remove the rapid velocity cycle and its first harmonic and add 0.43 km/s of scatter in quadrature. The six imaging epochs helped motivate the original proposal. They independently test the Gaia fit but some phases fit imaging alone well. At 219 days, fitting separate position and slope corrections to b's arc gives the table above. Allowing quadratic corrections gives 25.6. The ten astrometry variants span **15.1–27.3** jointly.

### Could the very same mass and period hide?

Yes. Balmer et al. specify **low eccentricity** in Fig. 10 but find that the observations they used hardly constrain this parameter. We tested examples at 219.15 d and 20 Jupiter masses. Higher eccentricity means a more stretched orbit. Each row allows a different orientation and periastron time, the date of closest approach.

| Eccentricity | Joint extra χ², same plane as b¹ | Free orientation | Same free path, refit b’s visual orbit² |
|---|---:|---:|---:|
| 0.10 | 91.7 | +23.7 | +24.4 |
| 0.35 | 74.8 | +16.8 | +18.7 |
| 0.65 | 36.7 | +1.7 | +5.2 |
| 0.85 | 5.4 | −9.1 | −6.0 |

¹ Sampled grid including both directions and the node ambiguity. ² Change just the treatment of the six imaging dates, fitting a new six-element path for b at fixed stellar mass and distance. The other columns use the linear corrections above. The two orbits do not interact in this calculation.

**Why it slips through.** The tilted, stretched example in panel B passes closest to the star in a gap. It turns through 180° in just 7.5 days. The nearest Gaia velocity is 9.0 days from that passage and the nearest image 45.7 days away. Gaia did measure positions near passage, but projection onto the sky hides much of the motion. A small improvement after searching orientations and phases is no detection. This counterexample limits what the circular test can rule out. Long-term stability and a simultaneous fit to the full historical imaging and absolute astrometry remain untested.

## What is moving every 1.85 days?

A velocity wave can arise when some parts of a rotating stellar surface contribute more light than others. Of 53 Gaia spectra, 48 have normal outlier status. At the catalog frequency a sinusoid explains 60% of their velocity variance. Its peak phase agrees in both halves (0.145 and 0.142 cycles). Across the published nine TESS frequency intervals, only 1/16,384 day-group sign flips matches the strongest velocity fit. This tests for a wave near that list, conditional on the target and noise model. It cannot tell us whether a planet made the wave.

| TESS sector | Brightness semi-amplitude, parts per thousand | Phase of maximum at Gaia's frequency |
|---|---:|---:|
| 5 · 2018 | 1.66 ± 0.14 | 0.210 ± 0.014 |
| 32 · 2020 | 1.54 ± 0.11 | 0.177 ± 0.008 |
| 98 · 2025–26 | 1.53 ± 0.11 | 0.260 ± 0.011 |
| 110 · November 2026 | 1.25 ± 0.11 | 0.286 ± 0.012 |

We fitted the other eight oscillations and a separate line in time per sector. Errors omit one day at a time at fixed frequency. The 2018–20 prediction reduces residual power by 33% and 21% in the later sectors. Their phase drift is comparable to the ±0.08 cycles accumulated from Gaia's period uncertainty. At the best local TESS frequency all maxima fall within 0.062–0.116 cycles, near maximum recession (peak of the teal curve refitted at this frequency) at 0.065 ± 0.024. In a circular orbit, Doppler beaming should peak as the star approaches, half a cycle away. Simple reflection peaks near conjunction, a quarter cycle away. The comparison depends on the adopted frequency.

A spot carried around once per rotation would imply an equatorial speed of only 39.6 km/s at the measured radius. Gaia DR4 measures spectral broadening of 71.3 km/s. A projected rotation speed cannot exceed the equatorial speed, so that explanation would require substantial nonrotational broadening. Gaia’s width is a proxy, not a pure rotation measurement. A surface wave need not follow the spin period.

**The strongest objection is a real close companion.** If all the velocity is orbital, the mass function implies at least about seven Jupiters at 0.034 au. A circular, edge-on object of that mass would give only about 12 parts per million from relativistic beaming and 50 from equilibrium tides. Even a 1.5-Jupiter-radius reflector with geometric albedo 0.3 gives about 130 parts per million at full phase at that separation, versus a measured **semi**-amplitude of 1,250–1,660. An ordinary planetary light curve struggles. But a planet could force an oscillation or coexist with it. After fitting rigid shifts the calcium line-shape test failed (1,829/8,192 controls as strong). The velocity fraction due to translation remains unknown.

**What would change the judgment.** A coherent displacement in future independent astrometry, with matching velocity and opposite relative imaging motion, would overturn the heavy-body limit at that period. For the eccentric alternative, a velocity series needs to sample the short swing around closest approach while resolving the 1.85-day stellar signal. For the fast wave, resolved distortions traveling through stellar absorption lines at the TESS phase would support pulsation. A rigid residual shift after modeling those distortions would reopen the close orbit.

[Design, prior work and stress tests](JOURNAL.md) · [Offline replay and data](REPRODUCE.md)

## External Handoff

1. William Balmer and the ExoGRAVITY team could test the allowed phases in a full multi-planet fit.
2. Timothy Brandt's Hipparcos–Gaia group could check the small proper-motion difference on a common bright-star frame.
3. Aldo Sepulveda and the TESS asteroseismology community could test mode identity on the longer baseline.
4. A high-resolution spectroscopic team could follow the line shapes and velocities over several 1.85-day cycles with simultaneous photometry.
5. Gaia DPAC could check the bright-gate residuals and the short spectroscopic solution against the next independent epochs.
