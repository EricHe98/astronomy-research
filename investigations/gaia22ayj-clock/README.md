# Gaia22ayj · Probable difference between two infrared pulses

Every 9 minutes 22 seconds, this magnetic white dwarf system flashes twice. We asked how much of that rhythmic light survives at longer wavelengths. NASA’s SPHEREx telescope gave us a particularly useful comparison. It measured two colors **at the same instant**. An unusually bright night cannot by itself explain why the pulse is stronger in one color.

In 57 paired exposures, the part of the pulse that follows the visible-light pattern was **51 ± 18 microjanskys stronger near 0.92 µm than near 3.09 µm** (root mean square). Four observing windows had enough information for this comparison. All four gave the same sign. We judge the difference **probable**. The test was devised after seeing the individual bands. A star 12.7 arcseconds away is hundreds of times brighter in some exposures. Small errors in subtracting its light are the main concern.

**The distinction matters.** A steady companion can dilute a flash in percentage terms. It cannot erase a difference in the amount of pulsed light. The color difference gives models of the magnetic emission a number to explain. A change of pulse shape or phase with wavelength could contribute. We have **suggestive** evidence for a pulse at 3–4 µm on its own. Both planned long-wavelength detection tests missed their thresholds. Priority remains unresolved.

![Paired short-minus-long light curve, contrasts in all three detector pairs, WISE tests and location of the pulsing light](pulse.png)

*Panel A removes a fitted background level and wavelength trend in each window. One isolated pair cannot constrain a pulse, leaving 56 plotted points. Bars show individual errors scaled by the residual scatter. Panel B includes comparison stars and model uncertainty. Panel C removes each WISE visit’s average. Panel D shows the optical-shaped component in reserved WISE images after fitting the bright star’s core. It uses the same observations as C. Color indicates signed amplitude per detector pixel resampled on a 1″ grid.*

## What was known

| Earlier evidence | What this analysis adds |
|---|---|
| [Kato (2022)](https://arxiv.org/abs/2203.13975) identified the 0.00649910257 d double wave and a March 2022 outburst. [VSX via VizieR](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=B/vsx&-c=126.360534%20-22.536761&-c.rs=5) lists UG/IBWD+E, r = 16.2–20.5. | We use that clock and exclude the eruption. No new object or period claim. |
| [Rodriguez et al. (2025), Figs. 4 and 10](https://arxiv.org/pdf/2501.01490) measured strong optical polarization, showed binned relative J, H and Kₛ flashes, and used WISE in the spectral energy distribution. Their optical period derivative was +2.89 ± 0.12 × 10⁻¹² s/s. | Absolute pulse differences in simultaneous infrared channels, with time tags for each exposure. A separate phase test uses WISE images spanning 2010–24. |
| [Jiménez Alba (2026), §7, unreviewed](https://doi.org/10.5281/zenodo.25457161) already extended the phase record by 3.94 yr with Gaia and found +2.72 ± about 0.25 in the same units. | Our ZTF-only fit gives +3.62 ± 0.89. The published rate predicts earlier Gaia data better than a steady clock. This replicates the timing result. |

The [research record](JOURNAL.md) gives the sequence of decisions, benchmarks, unsuccessful tests and literature searches. We could not complete the live SIMBAD check. We make no first-measurement claim.

## What the telescope measured

We measured **the part of the signal that rises and falls with the optical pulse**. A scale of one means the same varying flux density as in the optical r band. A scale of zero means no component with that shape and phase. A phase-shifted signal could still be present. The reference waveform has 37.48 µJy rms. All amplitudes below are observed, without extinction or beaming corrections.

| Simultaneous SPHEREx bands, median µm | Pairs | Informative windows | Short minus long in optical units | Difference, µJy rms | Window-rotation tail |
|---|---:|---:|---:|---:|---:|
| 0.92 and 3.09 | 57 | 4 | +1.37 ± 0.49 | **+51 ± 18** | 44/32,769 |
| 1.36 and 4.13 | 65 | 4 | +0.87 ± 1.02 | +32 ± 38 | 1,965/32,769 |
| 2.03 and 4.74 | 58 | 3 | +0.91 ± 1.61 | +34 ± 60 | 3,271/32,769 |

These are three **retrospective** contrasts. The first pair spans 0.75–1.11 and 2.45–3.82 µm. Each exposure samples a narrow channel. The estimates describe the sampled ranges, not two monochromatic measurements. The same weights give individual projections of 1.81 and 0.44. Freeing the phases of both harmonics gives fitted rms values of 70 and 23 µJy, respectively. Free amplitudes are biased upward in noise. We do not infer a color temperature or a precise amplitude ratio.

A permutation diagnostic rotates the two-harmonic reference by one random phase per observing window, keeping the two detectors together. It compares signed, noise-normalized projections. We add one to the exceedance count and draw count. The smallest tail becomes 0.0040 under Holm adjustment for these three pairs. That adjustment cannot account for having devised the contrast after the band tests. The four useful windows gave +0.58, +1.64, +1.24 and +1.53 optical units. With so few independent windows the rotation result depends on the phase-random null.

### The planned tests and their limits

**SPHEREx.** The predicted optical shape was recovered across 185 short-wave exposures (0.74–2.40 µm, scale 1.21, window jackknife 0.13). For the 60 exposures at 2.45–3.82 µm the scale was 0.43 with jackknife 0.25. The fixed prediction improved weighted squared error by 11.65, but the rotation tail was 0.032 and the amplitude fell below three errors. In the 34 exposures ≥3 µm in that detector, the scale was 0.35 ± 0.43 and deleting a window could reverse the gain. The two longest-wave detectors together were inconclusive. This telescope alone did not verify a 3.4 µm pulse.

**WISE.** We learned a waveform on 2018–21 at the optical clock. We then predicted the other NEOWISE years without changing its amplitude or phase. Positive gain means lower weighted squared error than a flat source with identical visit offsets. The tails compare gain with visit-wise phase rotations. They are not odds that a pulse exists.

| Band and test | Frames fitted | Gain | Rotation tail | Decision |
|---|---:|---:|---:|---|
| 3.4 µm training | 82 | +5.55 | 0.472 | Failed. One visit supplied more than the net gain. |
| 3.4 µm reserved | 103 | +17.31 | 0.00122 | Prediction worked, but the two-stage test failed. |
| 4.6 µm training | 78 | +33.71 | 0.058 | Failed. |
| 4.6 µm reserved | 95 | −2.25 | 0.019 | Flat flux wins. |
| 3.4 µm original mission, separate forecast | 23 | +4.70 | 0.045 | Both visits positive, fragile to particle contamination. |
| 4.6 µm original mission | 20 | +1.18 | 0.179 | Visits disagree. |

The independent optical template gave 0.54 ± 0.12 in reserved W1 observations, similar before 2018 and after 2021 and on opposite scans. Training gave 0.12 ± 0.16. We see no secure state transition. The reserved estimate disfavors a full optical-strength copy. We cannot generalize it to every wavelength or phase. An extreme comparison-star residual near the South Atlantic Anomaly makes the 2010 evidence especially weak. The stricter spacecraft cut lowers the 2010 gain to 2.11 (tail 0.095).

## Methods and error budget

1. **Clock.** Convert exposure midpoints to Solar System barycentric TDB. Fit 356 good ZTF measurements outside the eruption with independent g and r shapes. Adopt the published derivative and a period of 561.5224810 s at MJD 59000 from ZTF. Average sine and cosine terms at one and two cycles over each exposure and propagate the joint clock covariance by Gaussian quadrature. Estimate the optical r template from 277 measurements in linear flux. Gaia tests the clock and never sets the infrared phase.
2. **SPHEREx.** Fit Gaia and CatWISE neighbors jointly to DR1 and QR3 detector pixels, using the supplied effective point-spread function, variance, pixel area and wavelength solution. Require good quality, untruncated cores, usable flags and a measured shift from the bright neighbor. Of 391 products, 16 lost core coverage, three met an edge and one failed the mask test. Use 371. All report FINAST = 0, so registration matters. Fit the actual UTC midpoints and integrate over the 115.1 s start-to-end interval. Match exposure identifiers, checking midpoint agreement to 0.002 s. Subtract the two measured flux densities, sum their pixel-fit variances and remove a constant and linear wavelength trend per window separated by >10 d. Use the short channel as the wavelength coordinate for the difference. Apply the same projection to the reference curve.
3. **Uncertainty.** For the main contrast, formal 0.213 optical units increases to 0.258 with the measured residual scatter. The informative-window jackknife gives 0.155. Two nearby stars give −0.395 and +0.164, rms 0.303. Take the largest error, then add in quadrature the largest model shift (0.387 when freeing the target position). Omitting that last position test would give ±13 µJy. We use **±18 µJy**. Rebuilding the normalized template with each optical season removed contributes 0.21 µJy. These are sensitivity estimates, not a calibrated Gaussian interval.
4. **WISE.** Use forced fluxes on positive-quality L1b frames, including non-detections. Fit the frame PSF from field stars, a sky plane and neighboring sources with shift terms for bright stars. Use [the mission timing correction](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec1_2.html) of +0.57 s before barycentric conversion. Exclude South Atlantic Anomaly passages based on off-source failures. Remove one mean per visit separated by >5 d. Use the largest of nominal errors, visit jackknife and field-control scatter. [The evidence archive](evidence.zip) includes all 393 W1 and 395 W2 footprints and every outcome.

### Physical scale

| Quantity | Estimate and interpretation |
|---|---|
| Location | Gaia DR3/4 5697000580270393088, 08h25m26.53s −22°32′12.3″, G ≈ 19.2 |
| Distance | Illustrative 2.5 kpc, about 8,150 light-years, as in Rodriguez et al. Luminosity scales as distance squared. |
| Optical-shaped light near 0.92 µm | About 68 µJy rms in the matched pairs, or isotropic-equivalent νLν ≈ 1.6 × 10³² erg/s rms at that distance. This is a scale for the varying component. |
| Ordinary photosphere comparison | A 20,000 K blackbody of radius 0.01 solar radii would supply only 1.1 µJy **total** at 0.92 µm at that distance, from πBν(R/d)². These are illustrative parameters. |
| Clock and emission | The 561.52 s modulation is established. The stellar spin, an orbital sideband and evolving accretion regions need not have identical timing. The data do not measure a mass or magnetic field. |

### What could overturn this

**The neighboring star is the strongest objection.** The broad detector pixels see a much brighter source 12.7″ away. Freeing its width and shifts changes the contrast from 1.37 to 1.21. Widening the four closest PSFs by 6% gives 1.44. A matched, equal pulse injected through offset, alternative PSFs produces −0.009 optical units of spurious contrast. This checks linear response, not all detector errors. The WISE difference image peaks near Gaia22ayj in the reserved data, but the full stack has a larger noisy residual by the neighbor. A repeating detector error linked to the scan cadence remains possible.

**Color versus phase.** Equal total variability with a wavelength-dependent delay could mimic a projected difference. Rapid simultaneous photometry resolving the neighbor from 0.9 to 4 µm could separate a delay from fading pulse amplitude. If it finds equal in-phase pulses, our interpretation fails. Strong polarization makes cyclotron emission plausible. Identifying it requires phase-resolved spectroscopy or polarimetry.

[Reproduce the results](REPRODUCE.md) · [Decision history and failed checks](JOURNAL.md)

## External Handoff

- The maintainer could share the paired measurements with Antonio C. Rodriguez and the Gaia22ayj collaboration.
- The SPHEREx Science Team could assess the fitted bright-star wings and registration residuals.
- A fast optical team could supply a contemporaneous phase reference over multiple nights.
- A near-infrared team could measure both peaks while resolving the 12.7″ neighbor.
- The decisive comparison is simultaneous 0.9 and 3–4 µm pulse amplitude and phase with independent calibration.
