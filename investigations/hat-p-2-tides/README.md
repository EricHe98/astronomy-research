# HAT-P-2 · TESS sees little of the two waves reported in infrared light

A planet about nine times as massive as Jupiter swings close to its star every 5.63 days. Spitzer and Hubble teams reported two tiny, regular changes in brightness that could be the star ringing in time with the planet. **If the same pattern continued at the same strength in red optical light, TESS should have seen it easily.** It didn't, in three observing seasons spanning four years.

**Established for the specified waveform.** TESS measures **0.04 ± 0.08 times** the published Hubble pattern, consistent with zero. A deliberately cautious check allowing for uncertain timing, amplitudes and just three observing seasons still puts the upper end below half strength. The 2022 and 2024 data alone reject a full copy. Both waves remain weak even if their peaks can arrive at any time.

**A second test uses the star’s motion.** Earlier work suggested these waves might also explain why the measured speed of the star jitters. We checked 92 published spectra away from transit. Adding the two rhythms did not improve predictions for years left out of the fit. A steady pair has little support in those velocities, even though the instruments clearly see the much larger motion caused by the planet.

**Inconclusive cause.** The telescopes observed different colors **and different dates**. A real wave could have changed, switched on briefly or become nearly invisible at optical wavelengths. Our reanalysis of the Hubble spectra is also sensitive to the detector correction. The result constrains what models of this unusual star must reproduce. It cannot tell whether the planet caused the earlier changes. **Priority unresolved.**

![Orbit of HAT-P-2 b, strength in each optical season and brightness at both wave periods. TESS stays near zero where the infrared prediction rises or falls by 20–30 parts per million.](tides.png)

*The orange prediction uses the entire Hubble pair at the actual TESS times with the same trend removal as the data. In B, one means an unchanged copy. The bars show one working error scale, not 95% intervals. C and D reuse the same measurements, grouped by phase of each wave. Each point averages six sector means with a standard error across sectors. The fits use unbinned data.*

## What changed

| Source | 79 waves per orbit · 102.7 min | 91 waves per orbit · 89.1 min | What was measured |
|---|---:|---:|---|
| [de Wit et al. 2017, ApJL 836 L17](https://doi.org/10.3847/2041-8213/836/2/L17) | 35 ± 7 ppm | 28 ± 6 ppm | Spitzer, 4.5 µm, 2011–2015. Strongest combined signal near occultation, when the planet passes behind the star. |
| [Jacobs et al. 2025, AJ 169 96](https://doi.org/10.3847/1538-3881/ad9b2a), Table 2 | 23 ± 5 ppm | 29 ± 5 ppm | Hubble WFC3, 1.1–1.7 µm, 20–21 Dec 2020. Frequencies fixed, phases fitted. Including the waves improved BIC by 21. |
| TESS 2020, before Hubble | 5.32 ppm | 2.42 ppm | First two sectors. Too few independent blocks for a tight limit. |
| TESS 2022 + 2024, after Hubble | 5.11 ppm | 3.43 ppm | Four later sectors, predicted pair scale +0.036 ± 0.114. |
| **All six TESS sectors** | **1.88 ppm** | **1.73 ppm** | Free phases. Approximate simultaneous 95% upper amplitudes **19.8 and 18.2 ppm**. |

Values are semiamplitudes in parts per million of total light. Free amplitudes are positive even for pure noise. Of 170 neighboring trial pairs, 121 and 129 give at least these amplitudes. The uncertainty in each historical amplitude matters when comparing individual waves. The sharpest test is the **specific pattern** with both phases predicted.

## System and clocks

| Quantity | Value and use |
|---|---|
| HAT-P-2 = HD 147506 = TIC 39903405 | Gaia DR3 1380825667768742144, G = 8.609, parallax 7.781 ± 0.012 mas. Simple inversion gives 128.5 pc or 419 light-years. |
| Star and planet | F star, roughly 6,300–6,400 K and 1.54 solar radii. [HAT-P-2 b](https://exoplanetarchive.ipac.caltech.edu/overview/HAT-P-2) is roughly 9 Jupiter masses. |
| Geometry from Jacobs et al. | Eccentricity 0.509 ± 0.005, inclination 86.20 ± 0.13°, semimajor axis 9.16 ± 0.15 stellar radii. Closest approach is 4.50 stellar radii from the center. |
| Clock | [de Beurs et al. 2023](https://arxiv.org/abs/2309.03256) period 5.63346961 ± 0.00000064 d. Jacobs transit BJD TDB 2459204.11219 ± 0.00014. |

## How we tested the prediction

In our recorded commit sequence, the [question, cuts and failure tests](JOURNAL.md) precede the target analysis. Following Jacobs eq. 5, the prediction adds two cosines with 79 and 91 cycles per orbit. Add 0.99 and 1.15 hours respectively to the time since transit **inside** each cosine. Fit both cosine and sine coefficients with finite-exposure averaging. Project their four-vector on the predicted vector and divide by its squared length. A negative scale means that the pattern tends to be inverted.

We used all six 120 s SPOC sectors. Of 105,417 pipeline rows, 93,711 have clean flags and usable flux and time. We removed transit and occultation windows and short trend segments, leaving **81,119** points. A separate cubic in each one-day interval absorbs slow changes in the star, planet and instrument. We apply the identical operation to each hypothetical wave. We require positive, finite PDCSAP flux and add no outlier clip in the primary fit. Sectors count equally.

| Uncertainty source | Error in scale |
|---|---:|
| Scatter of six sector estimates on their mean | 0.076 |
| Refit after dropping each of 29 whole or partial planet orbits | 0.069 |
| Nearby pairs, excluding orbital harmonics / including all | 0.063 / 0.061 |

The largest error gives an approximate two-sided 95% Student interval **−0.16 to +0.23** for the fixed pattern. The four later sectors give **−0.33 to +0.40**. Treating each year as one block raises the overall upper end to +0.36. Varying the clock, phases and amplitudes across their quoted marginal errors with that three-season penalty gives a largest upper end of **+0.47**. This last range is a sensitivity check without a joint Hubble covariance. None of these limits applies to an arbitrary pulse confined to a few minutes each orbit.

What if the planet’s closest approach shifts relative to its transit? A separate retrospective test lets the orbit turn between −1° and +2° per year. Tying each wave to closest approach instead still leaves a maximum absolute scale of 0.108 and both amplitudes below 4.6 ppm on this grid. These are fitted values, without the error margins above.

The search recovered two known waves in another star without being given their frequencies. Adding the full signal to six same-detector stars recovered both waves in 768/768 phase trials, versus 0/768 with neither added. Those trials reuse stars. Independent confirmation comes from later optical data and the prediction supplied by a different telescope. Subtracting the comparison-star mean gives +0.015 ± 0.100. The less processed TESS aperture series gives +0.047.

## Do the same rhythms move the star?

[De Wit et al. (2017), §4.2](https://arxiv.org/abs/1702.03797) estimated a surface velocity scale of roughly 60 m/s and suggested pulsations could explain much of the roughly 36 m/s scatter in stellar velocities. We tested **coherence at the two orbital harmonics**, using [de Beurs et al. (2023), Table A.4](https://doi.org/10.3847/1538-3881/acedf1). We let the velocity peaks occur at any phase. This retrospective check uses a different physical observable from the light curves.

| Velocity check | 79 per orbit | 91 per orbit |
|---|---:|---:|
| Fitted semiamplitude in 92 of 103 spectra, 2006–2020 | 6.8 m/s | 1.9 m/s |
| Largest amplitude after dropping any year | 10.5 m/s | 7.7 m/s |
| Nearby frequency pairs with at least this amplitude | 107/170 | 165/170 |
| Restrict to 46 spectra in the Spitzer years, 2011–15 | 3.9 m/s | 8.6 m/s |

We fitted the eccentric orbit, slow velocity drift and instrument offsets together with the waves. Adding the waves reduced the residual scatter only from 37.3 to 37.0 m/s. **Predicting each year from the others** gave 44.7 m/s without the waves and 46.5 m/s with them. The spectra span the Spitzer years but end before the Hubble visit. Gas moving toward and away from us on different parts of the star can cancel in a spectrum. These numbers constrain persistent motion averaged across the visible disk. They are neither upper limits on local gas speeds nor a test of sporadic oscillations. [All velocities](velocities.csv) · [Fits and sensitivities](JOURNAL.md#retrospective-velocity-test)

## Could the waves be hiding?

1. **Changing phase or brief activity.** Even if each sector has its own phase, typical amplitudes are 8–9 ppm, comparable to nearby frequencies. Near occultation alone the scale is −0.31 ± 0.31 over 22 events. The second wave there can reach 24 ppm at a different phase with noisy coefficients. Individual δ Scuti-like modes can also wander in amplitude and phase without being locked to the planet. The data leave that explanation as open as episodic tidal forcing.
2. **Color.** A small uniform temperature change on a 6,380 K blackbody gives about 1.49 times more fractional modulation at 0.8 than at 1.4 µm. A persistent, purely thermal copy would be easier to see. Changes in apparent area and temperature could cancel in one band. Hiding the pair this way requires the right relative amplitude and phase separately for **each** wave. Real surface patterns, viewing angle and absorption lines also matter. The [journal](JOURNAL.md) quantifies a cancellation example.
3. **Infrared systematics.** Hubble sampled every 95.3 min, close to the 95.4 min midpoint in frequency of the two waves. Refitting 192 spectra with a different detector model gives +0.88 ± 1.07 times the published pair. The two visits give +1.86 and −0.31. Subtracting the published planet phase curve before our differential fit gives +0.86. Allowing individual slopes largely removes sensitivity. These same photons cannot adjudicate the original fit or explain Spitzer on their own.

A simultaneous optical and infrared recurrence with the predicted relative phases would distinguish a change with time from a wavelength effect. Repeated changes in stellar absorption lines at those frequencies would connect the light to motion of the star. Until then, using the two infrared amplitudes as universal measures of tidal forcing risks assigning the wrong strength to the planet's effect.

[Replay and archive provenance](REPRODUCE.md) · [Selection, controls, prior work and adversarial checks](JOURNAL.md)

## External Handoff

1. Julien de Wit’s MIT group could compare the original Spitzer phases against the [TESS fits](verify.py).
2. The Jacobs et al. WFC3 team could test the visit difference against its charge-trapping correction.
3. A simultaneous optical and near-infrared sequence should span several close passes, including occultations.
4. A repeated infrared pair with a weak optical counterpart would favor wavelength-dependent visibility.
5. Simultaneous peaks in both bands would favor episodic activity. Line velocities could then test a stellar origin.
