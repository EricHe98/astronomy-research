# Kepler-451 · Probable infrared signal from a heated star

[Maintainer’s brief](README.md) · [Code, commands and data inventory](REPRODUCE.md) · [Decisions](JOURNAL.md)

**Probable** attribution to the irradiated companion. The original joint Roman and WISE test is **inconclusive**. The secure empirical result concerns the light entering the WISE measurement. At a period fixed from optical eclipses the fitted full range is **about 20% in W1 and 19% in W2**, with working ranges of **17–24% and 13–24%**. The two bands share exposures. These are changes from faint to bright relative to the mean level of the fitted wave. An unresolved constant neighbour would reduce the fractional amplitude.

A binary-star model can be tested against the **extra flux** between the two viewing directions, about **0.45 mJy and 0.21 mJy**. A constant contaminant cancels from this difference if its instrumental response stays fixed. That makes the absolute differences particularly useful. The test does not yield an albedo. Even the hotter star alone is too bright in a simple blackbody calculation. The clock and comparison stars establish a much stronger result than the image quality permits for the location of the changing light.

![Orbital modulation with both trial heating strengths and the constant alternative](light.png)

The measured points average the original linear fluxes in six equal phase bins per retained interval, scaled by a common fitted midpoint per band. Each bin contains 11–17 seasons. Bars are the central 95% from 6,000 whole-season draws at fixed normalization. Fits use unbinned observations. Blue shading projects the wider working ranges below. All curves stop at the eclipse cuts. The examples use the original monochromatic design calculation and are not fitted stellar atmospheres.

## Prior work and new measurements

Kepler-451 is KIC 9472174, 2M1938+4603, 2MASS J19383260+4603591 and Gaia DR3 2080063931448749824. The [selection record](SELECTION.md) documents the search before epoch photometry. On 18 December 2026 we also checked AllWISE J193832.61+460358.9 and the catalogue position (ICRS 294.635918°, +46.066407°). We found prior evidence of variability in these very infrared data. The potential contribution is the phase-specific quantitative constraint. There is no claim of priority for variability, stellar heating or the binary itself.

| Evidence | Earlier value or interpretation | Result here |
|---|---|---|
| [Østensen et al. 2010](https://arxiv.org/abs/1006.4267) and [Barlow et al. 2012](https://arxiv.org/abs/1204.3321) | Eclipses, strong visible-light heating, pulsations and light-travel effects | Test the predicted sign and phase outside eclipses in the infrared |
| [Baran et al. 2015](https://ui.adsabs.harvard.edu/abs/2015A%26A...577A.146B/abstract) | Primary eclipse BJD 2455276.60843 ± 0.00003, period 0.125765282 ± 0.000000005 d | Held fixed. Full-sample peak relative to phase 0.5 is −0.0004 cycle in W1 and +0.0024 in W2. The time splits differ below |
| [Gaia DR3 eclipsing-binary model](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=I/358/veb) | Frequency 3.9756703 per day, almost half the optical frequency | W1 residual rms 6.74% at that frequency, 3.22% at the optical frequency and 3.49% at twice Gaia’s frequency |
| [Esmer et al. 2022, Table 2](https://arxiv.org/pdf/2202.02118#page=3) | Secondary albedo parameter 0.9566 in PHOEBE 2 and 0.1520 ± 0.0008 in Legacy | Different implementations. The infrared changes provide two targets for forward modelling. Neither parameter is estimated here |
| [AllWISE source catalogue](https://irsa.ipac.caltech.edu/data/WISE/docs/release/AllWISE/expsup/sec2_1a.html), [actual record](prior.json) | W1/W2 12.862 ± 0.023 / 12.920 ± 0.024 Vega mag, single-exposure scatter 0.089 / 0.108 mag. Variability flag **86nn** already favoured variability, especially W1 | Reuse of 2010 epochs gives +22.2% / +17.7% full ranges. Separate NEOWISE data give approximately 0.22 / 0.20 mag fitted bright-to-faint differences |
| [Chen et al. 2018](https://arxiv.org/abs/1807.03448) and [Paz et al. 2026, VarWISE](https://arxiv.org/abs/2605.19059) | No counterpart within 10″ in the two returned Chen tables or 12″ in the VarWISE pure and extended catalogues | [Queries](prior.py) and [counts](prior.json). Catalogues select for different periods and quality. Absence cannot establish novelty |
| [Er et al. 2026 preprint](https://arxiv.org/abs/2606.26817) | Competing explanations for timing changes | No inference about planets, timing variations or magnetic activity |
| F213, F184, W1 and W2 | No comparable set of out-of-eclipse amplitudes located by name, aliases, coordinates or identifiers | W1 +20.35%, W2 +18.58% fitted. F213 and F184 fail coverage. F158 fails the advance control |

The closest physical analogue is HW Vir, another hot subdwarf illuminating a red dwarf. See [the comparison of three systems](https://academic.oup.com/mnras/article/279/4/1380/983730) and [Horvat et al. on irradiation](https://arxiv.org/abs/1809.07963). We selected this system for its short period and known geometry. One selected binary supplies no occurrence rate.

## Physical parameters

| Quantity | Value and units | Status and dependency |
|---|---|---|
| Distance | 410 ± 5 pc, about 1,340 light-years | Reciprocal of [Gaia DR3](comparisons.csv) 2.4410 ± 0.0316 mas. Formal random error only, no zero-point correction or cluster membership assumption |
| Brightness | Gaia G 12.114, BP−RP −0.345. 2MASS J 12.757 ± 0.022, H 12.889 ± 0.020, Ks 12.955 ± 0.029 mag | Catalogue values, separate epochs. Very blue relative to the infrared comparisons |
| Orbit | 3.01837 h, separation 0.891 solar radii or 620,000 km | Published optical period and fixed separation. Inclination 70.1° / 69.92 ± 0.03° |
| Stars | 0.48 and 0.12 solar masses, radii 0.205 / 0.203 and 0.164 / 0.168 solar radii | [Esmer Table 2](https://arxiv.org/pdf/2202.02118#page=3). Masses fixed. Each radius pair gives PHOEBE 2 / Legacy, the Legacy formal errors are 0.001 solar radii |
| Temperatures | Primary 29,564 K fixed, secondary 2,856 / 2,829 K | Adopted optical models. We use the latter as illustrative night temperatures |
| W1 / W2 mean flux of selected samples | 2.23 / 1.15 mJy | Includes any blends. Sampling-dependent averages, not complete-orbit integrals |
| W1 / W2 fitted flux differences | +0.454 / +0.213 mJy, working ranges **0.369–0.539 / 0.153–0.273 mJy** | [Season fits and calibration budget](budget.json). Constant additive light cancels |
| Uniform day-side brightness scale | About 10,800 / 9,800 K. Explored ranges 8,750–13,620 / 7,370–13,020 K | [Response-weighted disk calculation](disk_cases.csv). Conditional on the binary supplying all the changing light. These are brightness temperatures, not atmospheric temperature measurements |

The useful scale is the **difference in radiance**. For two uniform hemispheres the bright-minus-faint flux density is π(R₂/d)² sin(i) times the difference between the day and night Planck radiances, reduced by any extinction. We integrate each spectrum with the [WISE photon responses](disk.json), weighting by response divided by wavelength for constant-Fν calibration. We invert that relation for a temperature scale. The range spans the flux budget, both geometries, parallax ±2 formal errors and trial attenuations of 0 and 0.1 mag. The latter is a stress test. We have no fitted extinction, limb law, line emission model or constraint on the area of a hotter spot.

For scale, a perfectly scattering Lambert sphere would return at most about 2.2% of the primary flux as an orbital swing under this geometry, using (2/3)(R₂/a)² sin(i). An ordinary mirror-like explanation based on diffuse scattering alone falls well short. Energy redistributed into the infrared is plausible. The [original examples](predictions.csv) give 8.7% and 16.8% in W1. Integrated through the band response, they predict extra W1 flux of 0.22–0.28 and 0.45–0.57 mJy and W2 flux of 0.12–0.15 and 0.24–0.31 mJy. W1 favours a larger contrast than the weak example. But the reference primary alone would emit 2.74 and 1.48 mJy, already above the observed system averages. A realistic subdwarf spectrum, independent radius and extinction constraints, and resolved fluxes are essential. **The planned two-instrument discrimination failed.**

## Methods

### Sample and sampling

The [field screen](https://github.com/EricHe98/roman-m13g/blob/d400db6/investigations/window-screen/README.md) matched 2,876 catalogue entries for 2,863 Kepler targets to program 1043. Twenty-nine positions lay in the buffered area and 27 had at least two observing blocks. Kepler-451 was the shortest-period system. The clock and expected temperature contrast justified a targeted test. Applying the same sinusoid to all 27 would mix different geometries and sources of variation. A scalable next sample is independently classified hot-subdwarf binaries with trustworthy eclipse times.

[All 289 program 1043 hits](windows.csv) lie on WFI07 in nine blocks separated by gaps over six hours, 20 September to 18 October 2026. There are 37 F062 and 36 in each other imaging band. The two longest wavelengths were chosen for leverage and calibration. We opened every F213 and F184 target frame. F158 supplied 36 comparison frames only after the original coverage failure. The other 181 shorter-band frames fall outside this test. Only one comparison matches G within 0.5 mag. The cost is no full colour curve or bolometric energy measurement.

A subsequent [all-program footprint search](https://github.com/EricHe98/roman-m13g/blob/b0e0c594d12675bebae3872dd7e05b463c4c0e44/investigations/irradiated/roman.csv) also returned two F146 products on 10 October in program 1087. The WFI17 footprint misses the catalogue position by about 7″. The WFI08 product contains it, 126″ from the edge. This additional 28.46-second exposure lies outside the selected wavelength range and provides no repeat within that program. We did not measure it.

Use UTC exposure midpoints converted to TDB, add the projected Earth barycentric delay and fold on the fixed clock. The reported NEOWISE times have [small epoch-dependent offsets](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec2_1a.html). Applying the 1.57 / 0.57 second corrections changes either fitted amplitude by less than 0.001 percentage point. Earth-based timing omits spacecraft displacement, up to several seconds for Roman. Refitting with ±0.005 cycle (54 seconds), including new eclipse cuts, changes either amplitude by under 0.2 point. Remove intervals within 0.055 cycle of either eclipse. Neither conjunction is observed in the fit. The full range is a model parameter.

### WISE selection and fit

We requested every IRSA detection within 5″ in the [NEOWISE single exposures](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec2_3.html) and [AllWISE multiepoch table](https://irsa.ipac.caltech.edu/data/WISE/docs/release/AllWISE/expsup/sec3_1.html). We kept the nearest per frame within 1.5″ after proper-motion correction. Require a finite magnitude, positive uncertainty, clear contamination and Moon flags, and image quality factor 1. NEOWISE also requires A or B photometric quality, zero saturated fraction and the first two transient flags clear. [The code](wise_test.py) retains rejected target rows. The two flags in the separate aperture analysis below have different definitions.

| Consecutive cuts | NEOWISE W1 | NEOWISE W2 | 2010 W1 / W2 |
|---|---:|---:|---:|
| Records retrieved | 595 | 595 | 69 / 69 |
| Outside eclipses before any other cut, for comparison | 465 | 465 | 53 / 53 |
| Within match radius, all phases | 591 | 591 | 69 / 69 |
| Pass source and band quality | 586 | 582 | 69 / 69 |
| Best frame quality | 344 | 339 | 67 / 67 |
| Also outside eclipse | 274 | 268 | 52 / 52 |
| At least two usable points in that season | 273 | 267 | 52 / 52 |
| Seasons contributing | 20 of 21 | 20 of 21 | 2 of 2 |

A gap over 30 days starts a season. Season 21 has a single retained exposure per band and no within-season leverage. Transform magnitude to flux proportional to 10^(−0.4m). Divide each season by its mean and regress with equal exposure weights on −cos(2π phase)/2 after subtracting each season’s predictor mean. Positive means brighter near secondary eclipse. For absolute differences use unscaled flux and a separate intercept per season, with the [Jarrett et al. Table 1](https://doi.org/10.1088/0004-637X/735/2/112) constant-Fν zero points 309.540 ± 4.582 and 171.787 ± 2.516 Jy. An exact multiplicative seasonal fit returns 20.36% and 18.59%.

We evaluated W1 before W2. All 17 K-matched comparison positions use the same phase and quality rules. Sixteen have at least ten usable NEOWISE seasons. Gaia 2128101182149575808 has only one returned detection, outside the match radius, and no AllWISE epochs. Ten W1 and eleven W2 positions including the target permit a 2010 fit. [W1 counts](w1_counts.csv), [W2 counts](w2_counts.csv), [all W1 fits](w1_tests.csv) and [all W2 fits](w2_tests.csv) include null and failed rows.

### Error budget and competing clocks

| Test | W1 full range (%) | W2 full range (%) |
|---|---:|---:|
| Fixed clock, central 95% of 4,000 seasonal resamples | 20.35 [18.90, 21.78] | 18.58 [16.60, 20.81] |
| First ten / remaining seasons | 21.06 / 19.36 | 18.01 / 19.35 |
| Opposite viewing seasons from Earth’s projected position | 20.24 / 20.43 | 19.81 / 17.64 |
| Best isolated fits / include partly degraded frames | 20.23 / 19.82 | 18.60 / 19.35 |
| Lambert phase shape / fundamental with second harmonic | 20.00 / 20.33 | 18.50 / 18.65 |
| Omit one season at a time | 19.95–20.64 | 18.17–19.07 |
| Resample adjacent season pairs together | 19.19–21.52 | 16.94–20.60 |
| Control 95th percentile / maximum absolute range, in points | 1.39 / 1.64 | 2.22 / 3.29 |
| Largest resampling half-width + control floor + method spread, in points | 1.45 + 1.39 + 0.75 | 2.24 + 2.22 + 0.77 |
| Working range including those terms | **16.76–23.94** | **13.35–23.81** |

The [budget](budget.py) uses the larger resampling or omission excursion, then adds the control percentile and largest method shift linearly. The latter includes the quality, shape, phase, position and profile-residual variants. This deliberately conservative sensitivity range has no calibrated coverage probability. For mJy we resample absolute slopes, vary zero points and add the control and method terms scaled to the measured signal. No uncertainty on intrinsic dilution is included. A constant contaminant contributing 12% of the binary flux would raise the inferred binary-only ranges to 22.8% and 20.8%. Its mid-infrared colour is unknown.

All [20 informative seasons](seasons.csv) have positive signed slopes in each band. Slopes range from 13.4 to 30.7% in W1 and 11.2 to 28.1% in W2. The 2010 halves give 21.9 and 23.3% in W1, 13.6 and 32.5% in W2. Two seasons cannot give a credible season bootstrap. The old W2 amplitude is correspondingly weak evidence. Rotating the sine and cosine predictors together by a different random angle in each season, with retained data and cadence fixed, gives zero slopes as large as observed in 20,000 trials per band. The simulation resolution is about 1 in 20,001. It does not measure the chance of a systematic error. The [frequency checks](aliases.csv) include half, twice, and ±1 cycle/day alternatives. None fits equally well. These controls test a known clock, not an unrestricted period search.

**One caution the pooled fit hides.** The free phases meet the 0.08-cycle screen, yet the [split fits](phase_stability.csv) shift from −0.008 to +0.010 cycle in W1 and from −0.022 to +0.031 in W2. W2 seasonal intervals are [−0.042, −0.003] and [+0.006, +0.052]. This persists with partially degraded frames. A second harmonic, sampling or band-dependent systematics can move a single-sine maximum. Do not interpret this as a measured delay, change in orbit or moving hot spot.

[Barlow et al. 2024](https://arxiv.org/abs/2402.13396) show that relativistic beaming can make the reflection waveform asymmetric. The adopted circular geometry gives projected orbital speeds of about 67 and 269 km/s from 2πa sin(i)/P and the mass ratio. For a blackbody at 3.4 µm the first-order beaming coefficient x/(1−exp(−x)), with x = hc/(λkT), is about 1.07 for the primary and 1.92 for a 2,856 K secondary. Even assigning the entire flux to the faster cool component would give only about 0.35% full beaming variation under these assumptions. This can perturb the phase, but cannot explain the roughly 20% modulation. It also would not naturally reverse sign between epochs at fixed geometry.

### Roman coverage and the failed control

![The WFI field, missing pixels and all comparison-star responses](masks.png)

We propagated Gaia positions to 2026.8, inverted the Level 2 WCS and used 53 × 53 pixel stamps. The original control pool pairs 2MASS and Gaia within 1″, requires 2MASS AAA, RUWE below 1.4, no Gaia variability flag, a second G < 18 star farther than 5″ and at least 6″ footprint clearance. Controls must match Ks within 0.5 mag for F213 or H within 0.5 for F184 and F158. These stars are substantially redder in visible light. Brightness matching alone cannot test a colour-dependent point spread function.

Exclude nonfinite, DO_NOT_USE and saturated pixels. Subtract the median of at least 700 valid pixels at radii 18–25 pixels. Measure the area-weighted mean in the 5–10 pixel ring, using 12 × 12 subpixels at boundaries. Repeat at 10–16 pixels. Require 90% area, positive signal and at least nine peer stars. Divide rates by the star’s median and the frame’s median normalised comparison rate, excluding the star itself. A block uses the median of at least two retained exposures. Regress block medians on the block mean predictor with a free intercept. A seven-block minimum guards against narrow phase coverage.

| Band | Frames outside eclipses | Primary ring left | Usable blocks, inner / outer | Valid controls, scatter, 90th absolute false range |
|---|---:|---:|---:|---|
| [F213](F213_visits.csv) | 31/36 | 16, including two singletons | **4 / 2** | 17, 0.71%, 1.05 points |
| [F184](F184_visits.csv) | 27/36 | 12, including two singletons | **3 / 2** | 16, 0.71%, 1.22 points |
| [F158 ordinary comparisons](F158_slopes.csv) | 28/36 by schedule | Target withheld | No target estimate | 17, 0.89%, 2.05 points |
| F158 with the F184 target mask | Same | Target withheld | No target estimate | **16, 3.61%, 4.18 points** |

The primary target medians have only 89.7% and 89.5% ring coverage. The [precommitted follow-up](FOLLOWUP.md) lowered the area requirement to 80% in an untouched band and tested the effect **before target access**. We intersected each control’s valid pixels with the corresponding F184 target mask, by block and frame order, aligning stamp centres to the nearest pixel. We kept the ordinary reference ensemble so a common offset could survive. This approximates the spatial defect, without pretending to transfer the exact subpixel or colour response. All 16 retained apparent ranges became negative. The largest was −4.86 points for Gaia 2128102698278273536. Gaia 2080064176268764544 lost its seventh block. Both the 2% scatter and 4-point limits failed. The F158 target, pointing pairs and phase-law tests therefore stayed closed. **There is no Roman amplitude or calibrated upper limit.**

## Adversarial assessment

**Could the changing light belong to another star?** This is the strongest objection. [AllWISE](prior.json) fits one component, with W1 reduced χ² about 2.04. Its image combines objects Roman resolves. The closest catalogued 2MASS neighbour J19383246+4603519 is 7.3″ away in that catalogue and about 7.0″ from Gaia positions. Ks = 15.269 ± 0.168 gives about 12% of the binary’s Ks flux, with poor 2MASS quality (BCC). Inspecting the [larger Roman image](field.json) also exposed a fainter peak at about 4.4″, inside both WISE apertures. It recurs in [two visits in each Roman band](context.csv) near 294.63637°, +46.06520°. Five-pixel sums use different valid areas and contaminated cores. They cannot constrain its WISE colour or variability. All four local maxima of the exploratory smoothed frame are retained.

![Two apertures include different possible contaminants. The small-aperture excess is limited by the controls.](location.png)

- **Position.** The W1 full photocentre change projected toward the 7″ neighbour is −10 mas [−37, +19] from seasonal resampling. A simple light centroid with a mean contaminant-to-binary ratio of 0.12 would move about +1.27″ if all the change came from that neighbour. A profile fit need not follow a light centroid. There is also an unexpected transverse change of −63 mas [−98, −22]. Removing common motion using at least eight other stars in each frame leaves −40 mas [−79, +6] transverse and −12 mas [−32, +13] along the neighbour for 265 W1 frames. W2 shares these positions. [Complete position checks](centroids.csv).
- **Spatial growth.** Following the [recorded objection](OBJECTION.md), fit absolute slopes in simultaneous, uncorrected 5.5″, 8.25″ and 11″ radius apertures. Use only measurements with uncertainties. [IRSA flags](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec2_1a.html) leave **zero** fully unflagged three-aperture target fits. Allowing confusion but no bad pixels gives 61 W1 frames over 17 seasons, with slopes 0.226, 0.330 and 0.387 mJy. The ratio of small to large is 0.583 [0.527, 0.635]. The broader cut also admits bad pixels (flags 0–3) and gives 0.575 [0.550, 0.605] on 272 frames. Scan splits give 0.599 / 0.560. Fully clear small apertures alone give +0.248 mJy [0.193, 0.297] on 69 frames. W2 has only 12 no-bad-pixel frames across five seasons and is inconclusive. [All fits and counts](growth.csv).
- **How strong is that comparison?** Ordinary W1 comparison stars have a median steady small/large ratio of 0.616 with a range of 0.239–0.639 in the broader selection. A 5–8″ wide circular Gaussian predicts 0.734–0.965 on axis and 0.197–0.277 at 7″. It describes the controls poorly. We therefore give no Gaussian-derived offset. The small-to-large ratio favours a central source, with limited calibration.

### A useful geometric check and its limit

This argument was developed **after** seeing the growth measurements. For a single positive, circularly symmetric image centred outside radius R, at most half the light inside 2R can lie inside R. Consider a thin ring of radius ρ around the source, whose centre is at distance d > R. If the small aperture cuts off an arc of half-angle α, then α ≤ π/2 and R² = (d−ρ)² + 4dρ sin²(α/2). At angle 2α the squared distance is (d−ρ)² + 4dρ sin²α ≤ 4R². Thus at least twice the arc lies inside 2R. Summing nonnegative rings gives the bound regardless of the radial wings. It applies to a difference signal only with fixed centring, constant response, adequate sky subtraction and a single varying source. Asymmetry, pixel rejection or image motion can break it.

For the broader W1 cut, the small-aperture change minus half the large one is +0.033 mJy [0.022, 0.044], or +1.49% of mean profile flux. The 95th percentile of the absolute comparison residual is 1.09% and the largest is 1.44%. Subtracting the control floor from the lower seasonal edge reaches below zero. For the no-bad-pixel cut the margin is +1.45%, smaller than the 3.51% control floor. The near-centre evidence is **suggestive**. It does not rule out every alternative. The closer 4.4″ peak escapes the bound entirely. These are tests of the same photons, not independent observations. For related localization practice see [Bryson et al. 2013](https://doi.org/10.1086/671767).

## What would change the conclusion?

A neighbour would have to vary at the clock of a known irradiated binary, with the correct sign across both WISE eras. This makes the binary the probable explanation. A resolved series showing the additional light on either other peak would overturn that attribution. A resolved null at the binary with sensitivity well below 0.37 mJy in W1-equivalent light would also demand a new explanation.

The useful next observation covers several complete orbits in two infrared bands with the peaks separated, stable reference stars, independent detector positions and exposure times short compared with the eclipse. For an expert study in a venue such as *Monthly Notices of the Royal Astronomical Society*, add that localization, validate the changing phase, and fit the visible and infrared data with consistent radiative transfer and a realistic subdwarf atmosphere. This public analysis record is for inspection and reuse. No paper submission is planned.

The original discoverers and archive teams supplied the observations and optical interpretation. Automated analysis with OpenAI Codex designed and executed this test, made the figures and drafted the interpretation. Independent human replication is still needed.
