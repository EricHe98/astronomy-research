> **Why this stopped** — The planned 3–4 µm pulse tests failed in both WISE and SPHEREx.<br>
> A pre-registered D1−D4 test on SPHEREx releases after November 2026 could reopen the colour result.

# Gaia22ayj · Suggestive colour difference in a magnetic white dwarf’s pulses

Every 9 minutes 22 seconds, this magnetic white dwarf system flashes twice. We asked how much of that rhythmic light survives at longer wavelengths. NASA’s SPHEREx telescope gave us a particularly useful comparison. It measured two colors **at the same instant**. An unusually bright night cannot by itself explain why the pulse is stronger in one color.

**Suggestive** — the part following the optical pulse was **46 ± 17 µJy rms stronger near 0.92 µm than near 3.09 µm**. All four informative windows agreed in sign. This 2.8σ comparison was devised after examining the bands. The extraction pipeline itself was not frozen before inspection. A bright star 12.7″ away complicates the measurement.

**The distinction matters.** A steady companion can dilute a flash in percentage terms. It cannot erase a difference in the amount of pulsed light. The color difference gives models of the magnetic emission a number to explain. A change of pulse shape or phase with wavelength could contribute. We have **suggestive** evidence for a pulse at 3–4 µm on its own. Both planned long-wavelength detection tests missed their thresholds. Priority remains unresolved.

![Paired short-minus-long light curve, contrasts in all three detector pairs, WISE tests and location of the pulsing light](pulse.png)

*Panel A removes a fitted background level and wavelength trend in each window. One isolated pair cannot constrain a pulse, leaving 56 plotted points. Bars show individual errors scaled by the residual scatter. Panel B includes comparison stars and model uncertainty. Panel C removes each WISE visit’s average. Panel D shows the optical-shaped component in reserved WISE images after fitting the bright star’s core. It uses the same observations as C. Color indicates signed amplitude per detector pixel resampled on a 1″ grid.*

## What was known

| Earlier evidence | What this analysis adds |
|---|---|
| [Kato (2022)](https://arxiv.org/abs/2203.13975) identified the 0.00649910257 d double wave and a March 2022 outburst. [VSX via VizieR](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=B/vsx&-c=126.360534%20-22.536761&-c.rs=5) lists UG/IBWD+E, r = 16.2–20.5. | We use that clock and exclude the eruption. No new object or period claim. |
| [Rodriguez et al. (2025), Figs. 4 and 10](https://arxiv.org/pdf/2501.01490) showed simultaneous HiPERCAM ugriz colour changes to 0.9 µm, measured strong optical polarization, showed binned relative J, H and Kₛ flashes, and used WISE in the spectral energy distribution. Their optical period derivative was +2.89 ± 0.12 × 10⁻¹² s/s. | Extending the simultaneous colour comparison to 3 µm, with time tags for each exposure. A separate phase test uses WISE images spanning 2010–24. |
| [Jiménez Alba (2026), §7, unreviewed](https://doi.org/10.5281/zenodo.25457161) already extended the phase record by 3.94 yr with Gaia and found +2.72 ± about 0.25 in the same units. | Our ZTF-only fit gives +3.62 ± 0.89. The published rate predicts earlier Gaia data better than a steady clock. This replicates the timing result. |

The [research record](JOURNAL.md) gives the sequence of decisions, benchmarks, unsuccessful tests and literature searches. We could not complete the live SIMBAD check. We make no first-measurement claim.

## What the telescope measured

We measured **the part of the signal that rises and falls with the optical pulse**. A scale of one means the same varying flux density as in the optical r band. A scale of zero means no component with that shape and phase. A phase-shifted signal could still be present. The reference waveform has 37.48 µJy rms. All amplitudes below are observed, without extinction or beaming corrections.

| Simultaneous SPHEREx bands, median µm | Pairs | Informative windows | Short minus long in optical units | Difference, µJy rms | Window-rotation tail |
|---|---:|---:|---:|---:|---:|
| 0.92 and 3.09 | 57 | 4 | +1.23 ± 0.44 | **+46 ± 17** | 43/32,769 |
| 1.36 and 4.13 | 65 | 4 | +0.78 ± 0.97 | +29 ± 36 | 2,038/32,769 |
| 2.03 and 4.74 | 58 | 3 | +0.81 ± 1.52 | +30 ± 57 | 3,455/32,769 |

These contrasts are **retrospective**. D1−D4 spans 0.75–1.11 and 2.45–3.82 µm. The 57 physical pairs leave 56 in informative windows and 54 in contributing blocks after fitting a constant and wavelength slope. D2−D5 and D3−D6 retain 63 and 56. With identical pair weights the first two bands give 1.62 and 0.39 optical units. Each observation samples a narrow channel.

A permutation diagnostic rotates the two-harmonic reference by one random phase per observing window, keeping the two detectors together. It compares signed, noise-normalized projections. We add one to the exceedance count and draw count. The smallest tail becomes 0.0039 under Holm adjustment for these three pairs. That adjustment cannot account for having devised the contrast after the band tests. The four useful windows gave +0.52, +1.47, +1.09 and +1.43 optical units. With so few independent windows the rotation result depends on the phase-random null.

### The planned tests and their limits

**SPHEREx.** The short positive control works across 185 exposures (scale 1.09 ± 0.11 by window deletion). D4 gives 0.38 ± 0.22 on 60 exposures. Gain 11.36, rotation tail 0.036 and amplitude below three errors fail the gate. The 34 at ≥3 µm give 0.30 ± 0.38, tail 0.158.

**WISE.** We learned a waveform on 2018–21 at the optical clock. We then predicted the other NEOWISE years without changing its amplitude or phase. Positive gain means lower weighted squared error than a flat source with identical visit offsets. The tails compare gain with visit-wise phase rotations. They are not odds that a pulse exists.

| Band and test | Frames fitted | Gain | Rotation tail | Decision |
|---|---:|---:|---:|---|
| 3.4 µm training | 82 | +5.55 | 0.472 | Failed. One visit supplied more than the net gain. |
| 3.4 µm reserved | 103 | +17.31 | 0.00122 | Prediction worked, but the two-stage test failed. |
| 4.6 µm training | 78 | +33.71 | 0.058 | Failed. |
| 4.6 µm reserved | 95 | −2.25 | 0.019 | Flat flux wins. |
| 3.4 µm original mission, separate forecast | 23 | +4.70 | 0.045 | Both visits positive, fragile to particle contamination. |
| 4.6 µm original mission | 20 | +1.18 | 0.179 | Visits disagree. |

The independent optical template gave 0.54 ± 0.12 in reserved W1 observations, similar before 2018 and after 2021 and on opposite scans. Training gave 0.116 ± 0.142. We see no secure state transition. The reserved estimate disfavors a full optical-strength copy. We cannot generalize it to every wavelength or phase. An extreme comparison-star residual near the South Atlantic Anomaly makes the 2010 evidence especially weak. The stricter spacecraft cut lowers the 2010 gain to 2.11 (tail 0.095).

## Methods and error budget

1. **Clock.** Convert exposure midpoints to Solar System barycentric TDB. Fit 356 good ZTF measurements outside the eruption with independent g and r shapes. Adopt the published derivative and a period of 561.5224810 s at MJD 59000 from ZTF. Average sine and cosine terms at one and two cycles over each exposure and propagate the joint clock covariance by Gaussian quadrature. Estimate the optical r template from 277 measurements in linear flux. Gaia tests the clock and never sets the infrared phase.
2. **SPHEREx.** Fit Gaia and CatWISE neighbors jointly to DR1 and QR3 detector pixels, using the supplied effective point-spread function, variance, pixel area and wavelength solution. Require good quality, untruncated cores, usable flags and a measured shift from the bright neighbor. Of 391 products, 16 lost core coverage, three met an edge and one failed the mask test. Use 371. All report FINAST = 0, so registration matters. Fit the actual UTC midpoints and apply a 75-read slope response instead of a rectangular average. Match exposure identifiers, checking midpoint agreement to 0.002 s. Subtract the two measured flux densities, sum their pixel-fit variances and remove a constant and linear wavelength trend per window separated by >10 d. Use the short channel as the wavelength coordinate for the difference. Apply the same projection to the reference curve.
3. **Uncertainty.** The formal 0.194 optical units become 0.236 with residual scatter. Window deletion gives 0.148. Two close controls give −0.358 and +0.151 (rms 0.275). Sixteen additional field positions have rms 0.217, largest absolute projection 0.473. These share calibration and crowding. Add the largest model shift (0.348 for free position) in quadrature with the largest empirical error, then propagate optical-template uncertainty.
4. **WISE.** Use forced fluxes on positive-quality L1b frames, including non-detections. Fit the frame PSF from field stars, a sky plane and neighboring sources with shift terms for bright stars. Use [the mission timing correction](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec1_2.html) of +0.57 s before barycentric conversion. We lack per-pixel WISE masks and did not apply the additional +1 s pre-23 June 2015 NEOWISE leap correction (0.0018 cycle). Exclude South Atlantic Anomaly passages based on off-source failures. Remove one mean per visit separated by >5 d. Use the largest of nominal errors, visit jackknife and field-control scatter. [The evidence archive](evidence.zip) includes all 393 W1 and 395 W2 footprints and every outcome.

### Physical scale

| Quantity | Estimate and interpretation |
|---|---|
| Location | Gaia DR3/4 5697000580270393088, 08h25m26.53s −22°32′12.3″, G ≈ 19.2 |
| Distance | Illustrative 2.5 kpc (8,150 light-years) as in Rodriguez et al. Gaia DR4 gives G = 19.30 and only 0.241 ± 0.164 mas. A simple inverse is unreliable. Luminosity scales with distance squared. |
| Optical-shaped light near 0.92 µm | About 61 µJy rms in matched pairs or isotropic-equivalent νLν ≈ 1.48 × 10³² erg/s. |
| Ordinary photosphere comparison | A 20,000 K blackbody of radius 0.01 solar radii would supply only 1.1 µJy **total** at 0.92 µm at that distance, from πBν(R/d)². These are illustrative parameters. |
| Alternatives | At the same distance, a 6,000 K heated donor surface of projected radius 0.3 R☉ gives ~93 µJy total. Modulating most of it at the pulse period would be demanding. A 50,000 K thermal spot of radius 0.001 R☉ gives 0.035 µJy. A nonthermal or cyclotron-emitting accretion column need not obey either thermal estimate. |


### What could overturn this

**Neighbour contamination.** Allowing its width and shifts changes the contrast from 1.23 to 1.09. Widening four PSFs gives 1.30. Freeing the target position gives 1.58. Equal injected pulses leak −0.009 optical units through displaced PSFs. The WISE reserved stack peaks near the target but the full stack has a larger residual near the neighbour. A scan-dependent bias remains plausible.

**Could equally strong flashes simply arrive at different times?** We let the timing and relative strengths of both peaks vary independently in each band. The best equal-strength fit cost an extra 17.9 in χ² on the same 57 pairs. This falls to 7.5 when we let the fitted position move and to 3.0 after also omitting the most influential window. A simple delay is disfavored, but this retrospective check covers only the first two harmonics, and the bright neighbor still matters. Rapid simultaneous photometry resolving the neighbor from 0.9 to 4 µm could separate a delay from fading pulse amplitude. If it finds equal in-phase pulses, our interpretation fails. Strong polarization makes cyclotron emission plausible. Identifying it requires phase-resolved spectroscopy or polarimetry.

[Reproduce the results](REPRODUCE.md) · [Decision history and failed checks](JOURNAL.md)

## External Handoff

- The maintainer could share the paired measurements with Antonio C. Rodriguez and the Gaia22ayj collaboration.
- The SPHEREx Science Team could assess the fitted bright-star wings and registration residuals.
- A fast optical team could supply a contemporaneous phase reference over multiple nights.
- A near-infrared team could measure both peaks while resolving the 12.7″ neighbor.
- The decisive comparison is simultaneous 0.9 and 3–4 µm pulse amplitude and phase with independent calibration.
