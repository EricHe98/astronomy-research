# HD 158485 · Probable mismatch in how two stars share a Webb reference star’s light

One of the stars used to check the James Webb Space Telescope’s brightness measurements is actually a pair. Each star pulses. As one moves towards us, its pulses arrive early while the other’s arrive late. [Lv et al. (2026)](https://doi.org/10.3847/2041-8213/aeb301) discovered this and showed how one possible pair of stars would change the expected infrared spectrum.

**Probable.** Their illustrative pair should make the centre of the combined light trace an orbit with a semimajor axis of **1.75 milliarcseconds**. Gaia’s positions give **0.16 mas** at the independently fitted TESS clock. The large motion is missing even when we let Earth’s annual motion, a second orbit and a slow drift hide some of it. The simplest explanation is that each star supplies nearly the same share of the light as it does of the mass. Two almost equal stars could do that. So could stars of unequal mass with a different brightness ratio.

**What changes.** Revisit the assumed split before using the published **1.6%** (1–5 μm) and **2.5%** (5–28 μm) model differences to assess this standard. Neither number is a measured Webb calibration error. We have no replacement infrared correction. An optical interferometer could measure the split directly.

**What could fool us.** The orbital year is close to Earth’s. Gaia also publishes a 41.7-day orbit that fits almost the same positions. The precise wobble and mass ratio remain uncertain. At the published central mass ratio and four solar masses, our conservative limits place star B’s optical share around **41–49%** for one orbit, widening to **38–52%** with both clocks and slow drift. These are conditional ranges, not measurements of the stars separately. The example predicts **31–33%**. Priority for this comparison remains unresolved.

![A diagram of the mass and light centres, two TESS clocks moving oppositely, Gaia crossings that miss the large predicted excursions, and the brightness allowed at different mass ratios](binary.png)

*Panel B shows individual half-sector estimates with the standard error among three modes, a measure of internal scatter. The long bar in sector 77 is retained. In C each dot is one crossing with the adopted error. The orange prediction uses the most favourable orientation of the example and has the same fitted position, motion and parallax terms projected out as the data. Rank is for display only. Orbit markers are offset slightly for visibility. D rounds the two upper envelopes outwards to whole percentage points. Peach shows the atmosphere and passband checks.*

## What was known, and what we measured

| Quantity | Prior evidence | This analysis |
|---|---|---|
| Variability | [Mullally et al. 2022](https://arxiv.org/abs/2201.03670), HR 6514, pulsations up to 0.42% peak to peak | Six previously selected modes. 677,348 good two-minute readings from all 43 sectors |
| Orbit | [Lv et al.](https://arxiv.org/abs/2610.14371), 382.80 +0.80/−0.76 d, eccentricity 0.242 | 382.66 d and 0.256, or 385.41 d and 0.187 with shared timing curvature |
| Light travel times | 195.8 and 239.7 s, giving mass ratio B/A of 0.818 +0.046/−0.045 | 195.26 and 239.77 s, or 208.98 and 225.79 s. Ratio 0.814 or 0.926. Dropping blocks changes it further |
| Unresolved orbit | [Gaia DR4](https://gea.esac.esa.int/archive/) main 41.715 ± 0.049 d, 0.168 ± 0.026 mas. Alternative 380.47 ± 3.54 d, 0.202 ± 0.056 mas | TESS elements fixed before opening Gaia positions. Fits of 0.162 and 0.157 mas. The catalogue and our fit share Gaia photons |
| Component light | Lv et al. example, bolometric luminosity ratio 0.42 | Our projection through Gaia G gives B a 0.322 share versus 0.450 of the mass. The discrepancy is too large for the observed motion in the tested models |

### Physical scale

| Quantity | Value and assumptions |
|---|---|
| Identity | HD 158485, HIP 85317, TIC 198456033, Gaia DR4 1434752727380965760. Combined A4 V, G = 6.49 |
| Distance | About 119 pc or 390 light-years from 8.37 mas. The DR4 alternative gives 8.41 mas |
| Orbit from timing | Projected relative semimajor axis 0.87 AU. Total mass times sin³(inclination) about 0.60 solar masses |
| Illustrative stellar model | 2.20 and 1.80 Suns, 9,010 and 7,690 K. Four Suns imply a relative orbit of 1.64 AU or 13.7 mas and a tilt of 32° or 148° |
| Velocity scale | Expected component semiamplitudes about 11.5 and 14.1 km/s. The blended lines are broadened by about 189 km/s |
| Direct test | At four solar masses the projected separations span 14.7–17.0 mas on 15 August and 15.1–17.1 mas on 15 September 2027 across our timing fits. This is a model spread, not a confidence interval |

## How the test works

**Time the stars.** We fitted six sinusoids to the TESS fluxes, allowing each a frequency correction and an opposite orbital delay for each group of three. With sectors 73–86 reserved, a separate half-sector timing fit predicts the final differential delays with 176 s RMS versus 359 s at one year. The fixed short Gaia orbit gives 340 s. The TESS result is a replication. The new test uses the two [frozen forecasts](JOURNAL.md) on another telescope.

**Fit the sky motion.** For each clock we fitted sky position, proper motion, parallax, projected orbit size, tilt and sky angle together. We combined overlapping Gaia records into 77 crossings and added 0.15 mas per crossing in quadrature. Smaller χ² means closer agreement in units of those errors. A fit with no orbit gives 35.53. The small absolute χ² values show that this error allowance is generous.

| Clock held fixed | χ² for 69 residual degrees of freedom | Improvement | Fitted axis (mas) |
|---|---:|---:|---:|
| 382.66 d, TESS | 9.79 | 25.74 | 0.162 |
| 385.41 d, TESS with curvature | 10.11 | 25.43 | 0.157 |
| 41.72 d, Gaia main | 10.54 | 24.99 | 0.159 |
| 380.47 d, Gaia alternative | 9.43 | 26.11 | 0.220 |
| 365.25 d, first TESS shape | 14.47 | 21.06 | 0.134 |

**Calibrate the comparison.** The two reference tilts were recovered within 0.1°. Four of [24 matched stars](controls.csv) beat the raw improvement. None beat the fraction explained (72% versus at most 48.5%). That small comparison set cannot establish a rare-event probability. Dropping one half-year at a time gives 0.151–0.181 mas for the first clock, with a jackknife scale of 0.023 mas. Some deletions fail the improvement threshold of 25. Separate fields of view give 0.128 and 0.222 mas. Allowing scan-angle effects reduces the improvement to 11.59. **Suggestive** identification of the small motion with the TESS orbit.

**Test the missing large orbit.** Let μ = M_B/(M_A + M_B) and β be B’s fraction of G-band light. In a two-star image the angular semimajor axis of the light centre is the relative semimajor axis times |β − μ|. We integrated [BOSZ](https://arxiv.org/abs/2407.10872) model photon counts through [Gaia G](https://www.cosmos.esa.int/web/gaia/dr4-passbands) at the published temperatures. The example implies 13.7 × |0.322 − 0.450| = 1.75 mas. Even its best sky angle and pole give χ² = 488.4. Fitting a separate 41.7-day ellipse and acceleration reduces this to 161.4, still far above the small-orbit fits.

For a conservative bound we let all four projected orbital coefficients float. A joint Gaussian 95% region for them and parallax gives an upper limit of 0.49 mas at the primary clock. Taking the widest bound over both timing models and their block deletions gives **0.53 mas** for one orbit or **0.93 mas** with the short orbit and acceleration. At any tilt the single-orbit limit puts the shares within 7.4 percentage points. At four Suns the corresponding limits are 4.0 and 6.9 points. These limits cover the stated models and noise assumptions. Injections of 1.5 mas cleared both screens in all 6,912 trials per clock. The [journal](JOURNAL.md) includes less favourable field tests.

**Check the spectra.** The 50 Gaia velocities favour a weak signal opposite star A’s velocity (−1.75 ± 0.32 km/s). Allowing a separate annual term gives −1.94 ± 0.75 km/s. A free annual wave alone fits nearly as well. Different lines weight the stars differently. **Inconclusive** for individual velocities, masses or a third body.

## What would overturn this

A resolved contrast near the example’s 0.81 magnitude in G, together with a dynamical mass ratio near 0.82, would require an unmodelled cancellation or an astrometric error. A ratio close to unity could preserve ordinary stellar scaling. The timing ratio varies from 0.62 to 1.03 across deletions without shared curvature and 0.87 to 0.97 with it. We cannot tell which star is brighter from a light-centre orbit alone. A resolved orbit and multi-band contrasts would decide how much of the predicted infrared difference survives.

[Offline replay and data dictionary](REPRODUCE.md) · [Design, prior search and adversarial tests](JOURNAL.md)

## External Handoff

1. The CHARA Array team could resolve the pair near the predicted 2027 wide separations.
2. CHARA/SPICA could test the optical contrast and the 180° sky-angle ambiguity.
3. The Lv et al. pulsation-timing team could refit the two clocks allowing for mode drift.
4. Gaia DPAC’s non-single-star team could compare the 41.7- and 380-day scan solutions.
5. The STScI CALSPEC and JWST absolute calibration teams could propagate measured contrasts into a revised spectrum.
