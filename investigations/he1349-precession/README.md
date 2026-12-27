# HE 1349−2305 · Established reversal in the light from a white dwarf’s gas disc

**The gas moving away from us shone more brightly on 2 May 2025. By mid-July the approaching gas was brighter.** The two published cycles for this disc made opposite predictions, but each put the same side ahead throughout those 75 days. Both missed the switch.

The white dwarf is the remnant of a star about 428 light-years away. Gas from broken planetary material circles it. Calcium in that gas glows at three recognizable wavelengths. Motion stretches the light from one side of the disc toward red and squeezes the other toward blue. A shift in the balance tells us where the light comes from, even though we cannot resolve the disc on the sky.

**Why it matters.** Astronomers use this unusually fast-changing disc to test what turns an eccentric ring around a dead star. [Manser et al. (2021), §5.1](https://arxiv.org/pdf/2110.05533#page=10) proposed using later spectra to choose between two periods, explicitly warning that the pattern might change. Their warning matters. Choosing the better of the two forecasts would give a misleading observing calendar.

* **Established** · The calcium light reversed its asymmetry between the endpoints. Both original exposures on each date show it in all three lines. Its precise size depends on how interpolated pixels are handled. One intermediate night is particularly uncertain.
* **Probable** · The earlier repeating pattern lost coherence. The data through 2020 favor about 458 days. The later observations look closer to a year. The fit changes appreciably when a whole season is removed.
* **Inconclusive** · Whether the orbit’s orientation actually turns faster. Changing excitation can illuminate different gas. The observing season also hides much of the blue half of any roughly annual cycle. **No unique new period or priority claim.**

![Three calcium lines in the original exposures switch from a red peak in May to a blue peak in July. Four forecasts, the 48-night record and both period scans show where the clocks fail.](disk.png)

*The height of a peak and the amount of light on that side are different measurements. A uses direct extractions of the two endpoint exposure pairs. B shows the untouched forecasts with their original predictive spreads. The data bars in B and C include larger retrospective extraction allowances. D uses the original errors. Lines between forecast dates guide the eye.*

## Earlier measurements and this test

| Prior work | Published result | Comparison here |
|---|---|---|
| [Girven et al. (2012)](https://arxiv.org/abs/1202.3784) and [Melis et al. (2012)](https://doi.org/10.1088/2041-8205/751/1/L4) | Dust excess, then asymmetric calcium emission from metal-rich gas. Gas inner edge estimated at roughly 15–20 stellar radii depending on inclination. | The star, gas and asymmetry were known. We test how the asymmetry changes. |
| [Dennihy et al. (2018)](https://doi.org/10.3847/1538-4357/aaa89b) | About 1.4 ± 0.2 years, measuring the point that divides the line light equally. | We retain that definition. The extension spans four more observing seasons, plus a 2020 comparison. |
| [Manser et al. (2021)](https://doi.org/10.1093/mnras/stab2948) | 459 ± 3 or 502 ± 3 days from velocities. Doppler maps gave 464 or 495 days. | The 2020 comparison and 2022–24 data favor 459 over 502. All four central forecasts miss the reversal in 2025. We test their timing, without reconstructing their maps. |
| [Miranda & Rafikov (2018)](https://doi.org/10.3847/1538-4357/aab9a2) | Collective eccentric motion can produce rapid precession in a disc with a small inner radius. | A variable distribution of light limits the use of a single period to infer a physical radius. |

The particular measurement here is the test across **48 nights** through July 2025, including an independently reserved VLT programme. The observers obtained these data to study gaseous debris. We have not established priority over their ongoing work. See the [search record and failed checks](JOURNAL.md).

## What the four reserved nights decided

We committed the [published-period forecasts](predictions.json) before measuring the extension, then the [additional predictions](reserve.json) before retrieving the 2025 spectra. Positive means the red side contains more light relative to the laboratory wavelength. The numbers are velocities in km/s at the halfway point of the integrated calcium light, called **V50**. They do not track motion of the star or one parcel of gas.

| 2025 UTC midpoint | Observed V50 | 459 d | 502 d | 2022–24 fit | Exactly one year | Direct measurements from the two detector positions¹ |
|---|---:|---:|---:|---:|---:|---|
| 2 May | +148 ± 91 | −173 | +161 | +230 | +223 | +116, +73 |
| 20 May | +92 ± 139 | −203 | +194 | +235 | +190 | incomplete, −1 |
| 28 June | −81 ± 163 | −227 | +229 | +184 | +60 | −84, −183 |
| 16 July | −157 ± 95 | −217 | +227 | +136 | −13 | −147, −232 |

¹ Five-pixel extractions, averaged across three transitions when all have positive area. Each pair shares sky subtraction. Errors in the observed column are conservative working scales including the largest shifts in retrospective mask and aperture tests. They are not Gaussian confidence limits. The original extraction errors were 41, 32, 32 and 32 km/s. Both dates at the ends keep the same sign across four aperture widths. The exact crossing date is unresolved.

**The failed prediction is part of the result.** On 14 nights in 2022–24, the 459-day forecast beats 502 days by 96.6 units of twice log predictive density. This score rewards proximity and penalizes unnecessarily wide predictions. It still leads by 14.0–146.5 when any one year is omitted. The separate 2020 FORS2 spectra favor it by 20.3. Yet its 2025 prediction is already blue in May. The longer period stays red in July.

The 2022–24 fit passed both numerical screens on the original errors, beating 459 days by 11.2 and the all-years fit by 56.5 against a required 9, with joint squared residual 8.45 against 9.49. It missed the last two signs. An exact year scored 0.55 better. With the larger extraction errors **both margins fall below 9** (4.5 and 8.7). There is no reliable forecasting victory.

## Methods and error budget

We used [Manser et al., Table 2](published.csv) once per night (28 entries, 27 nights), four FORS2 stacks in March 2020 (67 distinct integrations, three nights), and all 19 public 2022–25 X-shooter visible spectra (18 nights). The last four are separate epochs with the same instrument. Historical re-extractions and a second star test the method. They add no nights to the fit.

In each spectrum we fit a local continuum, integrate the excess within nominal ±850 km/s of each of the three Ca II lines and average the three bisectors of **area**. The VLT times are mid-exposure UTC and velocities are barycentric. We allow for adjacent pixel noise, continuum uncertainty, differences among lines, masks and integration boundaries. The fit adds 35 km/s per night and a shared 30 km/s per year in quadrature. These allowances reflect the earlier scatter. The [journal](JOURNAL.md) records the alternate error models.

We searched 200–1,000 days with weighted sine and cosine fits. A flexible common-period rival allows a different mean, amplitude and phase after the gap. Separate periods add one fitted frequency. The era division follows the observing programmes. It cannot date a physical transition.

| Model | Best period(s), days | χ² / degrees of freedom |
|---|---|---:|
| Same wave throughout | 438.6 | 161.0 / 44 |
| Same period, reset shape and phase | 458.5 | 103.5 / 41 |
| Separate periods | 457.7 and 357.2 | 27.3 / 40 |
| Same period, reset shape and include a second harmonic | 454.2 | 64.5 / 37 |
| Separate periods with a second harmonic | 457.4 and 702.3 | 17.4 / 36 |

The last fit describes two strong swings in about 702 days. A 358-day solution trails by only 1.3 in χ². A precise fundamental period is unjustified. In the single-wave model the price of sharing a period is Δχ² = 76.3. It stays 32.5 with the larger extraction errors and 22.5–76.3 deleting a year at a time with the original errors. The late period ranges from 346 to 382 days across those deletions. A year itself costs only 3.3 above the late minimum.

A stable simulated clock with the real cadence rarely produces such a split. A less favorable check that flips entire years of the observed residuals reaches this large a split in **20 of 1,024** sign patterns. This is a stress test with only ten seasons and fitted residuals. It cannot establish a probability of physical acceleration.

## Physical scale

| Quantity | Value and interpretation |
|---|---|
| Star | [HE 1349−2305](https://simbad.idia.ac.za/simbad/sim-id?Ident=HE%201349-2305), a helium-dominated white dwarf with hydrogen and metals. [Gaia DR3 6287259310145684608](https://vizier.cds.unistra.fr/viz-bin/VizieR-5?-source=I/355/gaiadr3&Source=6287259310145684608) gives G = 16.53 and parallax 7.618 ± 0.068 mas, about 131 ± 1 pc or 428 ± 4 light-years by simple inversion. |
| Adopted parameters | 0.673 solar masses and about 18,200 K following the historical atmosphere and disc studies. Model dependent. |
| Velocity scale | The fitted half-amplitudes are 230 and 245 km/s. The strongest peaks in the direct May and July profiles sit near +300 and −420 km/s in 60 km/s bins. |
| Illustrative relativity calculation | For a test particle of eccentricity 0.35, a 458-day apsidal turn would correspond to 0.190 solar radii and a 16.9-minute orbit. A 357-day turn gives 0.172 solar radii and 14.6 minutes. |

Gas can circle the star many thousands of times while the long axis of an eccentric path turns once. The last row uses the weak-field test-particle relation `P_prec = 2π c² a^(5/2) (1−e²) / [3 (GM)^(3/2)]`. Even in that simple interpretation, a change of about 22% in recurrence time translates to about 9% in size. **We have no measurement of disc contraction.** Pressure couples the gas, and changes in illumination can move the bright region without moving the inner edge.

## What could overturn this

1. **Seasonal coverage is the strongest objection to a new period.** All 18 recent nights fall between January and August. A drifting or intermittent pattern can resemble an annual wave. The proposed periods also fail to predict every observed sign. Another season with coverage near the poorly observed blue maximum is needed.
2. **The pipeline interpolates near the line peaks.** Measuring the original detector frames recovers the reversal. Relative to the pipeline, the direct red peak is much lower. A wavelength error would need to affect all three calcium profiles while leaving stellar Hα nearly still. A new calibrated extraction reversing either endpoint would undermine the main result.
3. **A constant physical orbit can illuminate different gas.** Even a repeat of the late cycle would leave this explanation viable. Predict the velocity-resolved profiles of other ions and the full triplet with one rotating map before inferring a dynamical speed change.

[Analysis and controls](JOURNAL.md) · [Offline reproduction](REPRODUCE.md) · [Measurements and simulations](evidence.json)

## External Handoff

1. Christopher Manser and the ESO 109.2383 team could compare the early maps with the later profiles.
2. The Ramírez Ramírez team behind ESO 115.27XT could check both detector positions and the uncertain 20 May extraction.
3. Erik Dennihy and the Warwick white dwarf group could test a fixed rotating map against changing illumination.
4. Compare the five 2026 visits after their public release with the predictions recorded here, before refitting.
5. Obtain monthly calcium spectra across the seasonal gap and measure a second gas tracer if detectable.
