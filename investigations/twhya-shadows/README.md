# TW Hydrae · Hubble and Webb saw a bright patch where a shadow was expected

A young star lights a disk of gas and dust 196 light-years away. If both 2021 shadows had kept moving at the same historical rate, **the southwest should have been dark in early 2024**. [Lin and colleagues](https://arxiv.org/abs/2607.23992) already showed that Webb saw it bright. Hubble looked again **27 days later**, in visible light. It too saw the southwest shine.

**Established · The southwest was on the bright side in both images.** At 88 times Earth's distance from the Sun, the forecast southwest shadow was 41% above the Hubble ring mean. The original optical reductions give 36–44% above. The exact contrast depends on how we remove glare. The other forecast sector was still dim. It was about as dark as the north, where Webb found its deepest shadow.

**Probable · A shared broad pattern.** The optical bright side pointed to 245°, compared with 244° at 2 µm and 221° at 4.4 µm. Subtracting the two Hubble views directly, without using a comparison star, still puts the bright side in the southwest (234–249°). **Inconclusive · How many shadows moved, and how fast.** The strongest objection is that the dust itself could scatter more light toward us from a preferred side. Hubble saw the bright side at 245° in **2016** too, with strikingly similar structure. It pointed elsewhere in the intervening years. Agreement in 2024 alone cannot tell us which shadow went where.

![Hubble images of TW Hydrae in 2016, 2021, 2023 and 2024. A southwest sector expected to be dark sits near the peak of the 2024 optical and infrared profiles. The optical bright side falls nearly half a turn from a simple rotation forecast.](disk.png)

*North is up and east is left. Yellow marks bracket the southwest sector at the dashed ring. The four radius-corrected images share a display scale after normalizing at that ring. Compare directions, not total flux. Panel E tests what the 2021 light pattern would look like if the illumination rotated but the dust kept scattering preferentially toward us from the same side. Panel F tests an older description of the entire bright side. It shows the broad wave fitted around the ring, which can peak away from the brightest pixel.*

## What this adds

| Earlier work | Published measurement or forecast | This reduction at 88 au |
|---|---|---|
| [Roberge et al. 2005](https://doi.org/10.1086/427974) and [Debes et al. 2017, Table 2](https://arxiv.org/abs/1701.03152) | Optical asymmetry. Bright side 229 ± 3° in 2015, 243 ± 2° in 2016. Rotation 22.7 ± 0.4°/yr over the historical series. | 223° and 245°. Advancing the 2016 value gives 64° in March 2024. We get 245° with a 237–250° reduction range. |
| [van Boekel et al. 2017](https://doi.org/10.3847/1538-4357/aa5d68) | The projected major axis is near 151°. They favor the west-southwest side at 241° as the near side. Gas kinematics put a minor axis near 242° (Huang et al. 2018, as quoted by Debes et al. 2023). | A fixed bright side in this direction is plausible without any moving shadow. We test whether it could also hide the predicted 2024 trough. |
| [Poteet et al. 2018](https://arxiv.org/abs/1805.01926) and [Teague et al. 2022](https://arxiv.org/abs/2204.06691) | Polarized light also varies. An oscillation with amplitude 55 ± 2° and period 15.8 ± 0.1 yr was already a rival to rotation. | The endpoint agreement allows a reversal or oscillation. The intermediate visits resist one simple clock. |
| [Debes et al. 2023](https://doi.org/10.3847/1538-4357/acbdf1) | Two June 2021 depressions near 49° and 175°, median widths 87° and 93° across radii. They consider two tilted rings precessing at different rates. | Angle search recovers 42.5° and 167.5°. The same recovery fails at 141 au. |
| [Lin et al. 2026, AJ, Table 6](https://doi.org/10.3847/1538-3881/ae90a6) | February 2024 troughs from a single-rate baseline near 110° and 236°. Webb minima 13.9° and 6.1°, maxima 245.9° and 219.6°. | The March optical minimum and maximum are 22.5° and 237.5°. The southwest is bright under every tested reduction. The lowest sector can change. |
| [Debes team GO 18059](https://www.stsci.edu/hst-program-info/download/hst/pdf/18059/) and [18451](https://www.stsci.edu/hst-program-info/download/hst/pdf/18451/) | They already describe as many as three moving shadows. | A quantitative optical comparison with the published infrared maps, plus six optical epochs. **Priority unresolved.** |

Lin’s baseline turns both shadows at 22.7°/yr. **It is not a test of every two-ring model.** Even allowing 13–17 yr periods independently, a feature starting at 175° in June 2021 would land near 232–250° at Webb’s epoch. A persistent deep trough there is difficult to hide. Depth changes or a different motion remain viable.

The useful constraint for models of planet formation is that changing the observing wavelength alone does not restore the expected southwest shadow. Models should reproduce a bright southwest at both dates **and** allow the visible-light profile to have two comparably dark sectors. No planet detection follows.

## Physical scales

| Quantity | Value and interpretation |
|---|---|
| TW Hya, a variable accreting young star | 60.14 ± 0.05 pc, about 8 ± 3 million years old, adopted mass 0.87 solar masses ([Lin et al.](https://arxiv.org/abs/2607.23992) and references therein) |
| Radius on the sky | 88 au = 1.46″, a little over twice Pluto's orbital radius. Outer check at 141 au = 2.34″. |
| Time scales | Matter at 88 au takes about 885 yr to orbit at that mass. The old 15.9 yr period would correspond to 6.0 au if Keplerian. An inner screen can move its shadow across distant dust much faster than the dust moves. |
| Wavelength and time | Webb NIRCam F200W and F444W on 14 February 2024. Hubble STIS broad visible light on 12 March. The 27.2 d gap corresponds to 1.7° at the old rate, but about **7.6 rotations of the star** at 3.56 d. An accretion hotspot could illuminate different parts of the disk. |

## Methods and evidence

**Optical extraction.** We fit the star's location from diffraction spikes and remove a shifted, scaled image of the comparison star HD 85512. We mask diffraction spikes, occulting stops and flagged pixels. At a fixed sky radius we take the median of pixel brightness times radius squared in 5° bins, within ±2.5 STIS pixels (±7.6 au). Scale profiles on their overlap, take the median across masks and orientations, then divide by the ring mean. Angles increase from north through east. A 12° Gaussian smooths only the optical extrema and display. The bright-side direction comes from the cosine and sine terms of one wave fitted to the unsmoothed profile.

**Predeclared optical comparison.** We knew the published Webb directions. Before opening the late Hubble exposures we fixed three ±25° sectors and the contrast D = (110° light + 236° light)/2 − northern light. Each entry under a direction is a median divided by the ring mean. The last two columns describe the fitted wave. Ranges in parentheses span optical reduction variants, not statistical confidence limits.

| Epoch | Rolls | North | 110° | 236° | D | Bright side | Amplitude |
|---|---:|---:|---:|---:|---:|---:|---:|
| May 2015 | 3 | 0.815 | 0.909 | 1.239 | +0.259 | 223° (213–230) | 22% |
| March 2016 | 3 | 0.916 | 0.906 | 1.197 | +0.135 | 245° (239–250) | 18% |
| June 2021 | 2 | 1.046 | 0.952 | 1.148 | +0.005 | 291° (284–296) | 21% |
| December 2021 | 1 | 0.896 | 0.883 | 1.080 | +0.085 | 225° (216–232) | 18% |
| March 2023 | 2 | 1.012 | 0.785 | 1.151 | −0.044 | 280° (273–291) | 20% |
| March 2024 | 2 | 0.779 | 0.767 | 1.406 | +0.308 | 245° (237–250) | 34% |
| Webb 2.0 µm | pooled | 0.906 | 0.977 | 1.140 | +0.153 | 244° | 8% |
| Webb 4.4 µm | pooled | 0.918 | 1.001 | 1.106 | +0.135 | 221° | 6% |

**Uncertainty.** The March 2024 contrast is +0.31. The original 0.10 screening threshold underestimates the later residuals. In 2024, 24 of 72 correlated flat-ring tests cross it in absolute value. It spans +0.22 to +0.41 over reductions. The two orientations give +0.35 and +0.29. The direct southwest minus north difference spans **+0.51 to +0.76**. A serious caveat is that the later comparison-star residuals exceed the June calibration. Adding those residuals and the difference between rolls to a flat ring at all 72 orientations produces D from **−0.25 to +0.17** in 2024. Use that wider stress range for interpretation. The rotations reuse the noise and give no independent false-alarm probability. The reference-star choices alone can move the minimum to 52.5°, and a registration perturbation moves it to 102.5°. A uniquely northern shadow is insecure.

**Another occulting mask.** We revisited eight more Hubble integrations in the same March visits. Blocking the glare with the corners of BAR10 gives a southwest-to-north brightness ratio of 1.28 in 2023 and 1.99 in 2024, a **56% increase**. The original stops give 59%. The change is **probable**. Both rolls show the sign, but only one corner sees north. The [controls and failures](JOURNAL.md) include a swapped-reference stress where one roll loses the change. A static difference between visible and infrared light alone cannot change two visible-light measurements. This comparison still shares the instrument and observing dates.

**Independent photons.** We remeasured [Lin et al.'s released maps](https://doi.org/10.5281/zenodo.21522601) after the optical test. Their three-pixel annuli and 45-pixel running means reproduce all eight reported extrema across both radii to 0.06°. At 88 au, Pearson correlations with the optical profile are 0.82 at 2 µm and 0.67 at 4.4 µm. In 72 rotations by 5° steps, 1 and 8 respectively match or exceed the aligned values. After dropping 210–270° they fall to 0.64 and 0.37. The common southwest peak carries much of the agreement. The less reliable 3.56 µm image also puts the southwest above the mean (1.16) and north below it (0.88). Its fitted angle moves from 227° to 277° after deconvolution. Lin et al. warn of poorer stellar subtraction in this band.

**Why is the visible wave stronger?** Our 2015 and 2016 optical amplitudes of 22% and 18% reproduce the 21% and 18% in Debes et al. 2017. This argues against a gross optical normalization error. It does not explain the whole 34% versus 8% and 6% gap. At 88 au the annulus crosses Gap 2, centered at 91 au in F200W and 85 au in F444W. Webb samples different slopes and heights in the disk. Its broader long-wave beam smooths structure, and Lin et al. flag the mirror’s hexagonal diffraction in F444W. Dust scattering, real illumination changes and the different reductions remain entangled. No extinction or color measurement follows.

**Does the darkest direction change with radius?** March 2024 STIS, same sector definitions. These neighboring annuli overlap. The darkest direction switches between troughs, so joining the minima would give a misleading smooth twist.

| Radius (au) | North | 110° | 236° | Smoothed minimum |
|---:|---:|---:|---:|---:|
| 68 | 0.88 | 0.74 | 1.22 | 107.5° |
| 80 | 0.78 | 0.81 | 1.33 | 97.5° |
| 85 | 0.82 | 0.77 | 1.38 | 22.5° |
| 88 | 0.78 | 0.77 | 1.41 | 22.5° |
| 95 | 0.77 | 0.76 | 1.45 | 57.5° |
| 110 | 0.83 | 0.78 | 1.32 | 57.5° |
| 141 | 0.83 | 0.92 | 1.21 | 27.5° |

Only 88 au passed the primary calibration. The comparison-star dithers were median-combined without first aligning individual frames. Keeping that procedure but using the wider 0.41″ annulus from Debes et al. 2023 moves the 88 au minimum to 52.5° while the southwest stays bright (1.41).

## Could preferential scattering hide a moving shadow?

A patch of dust can look brighter simply because it directs starlight toward us. As a retrospective test, divide the June 2021 ring by that fixed brightness pattern, turn just the inferred illumination by 62.7° and put the same scattering pattern back. **The southwest is still too faint in this model.** With a near side at 241° and inclination 5.8°, we predict 0.88 times the ring mean. Even the brightest southwest in the [tested geometries and reductions](JOURNAL.md) reaches only 1.03. Hubble measured 1.36–1.44. The comparison challenges an unchanged pair of shadows moving at the old rate. It leaves room for shadows that change depth, shape or speed, and for more complicated scattering.

## What could overturn it?

1. **Residual glare.** On common angular coverage the two 2024 rolls agree better in sky coordinates than detector coordinates (RMS 0.135 vs 0.189). Both stops and all six choices of individual reference pairs keep the southwest bright. In a separate check, we used the 30° turn of the telescope to subtract each target view from the other. The shift of the disk relative to the optics recovers the bright direction even with no comparison star. The subtraction removes the ring mean, so it cannot verify the 41% contrast by itself. The Webb images have independent optics.
2. **A fixed bright side.** A simple forward-scattering example aligned to favor the southwest gives D = +0.15 (inclination 8.74°, height/radius 0.15, Henyey–Greenstein g = 0.6). It can mimic the infrared contrast. The 2016 and 2024 optical profiles correlate at **+0.93** without rotation and **−0.83** at half a turn. Even after subtracting the broad wave, the 2024 optical and 2 µm profiles correlate at +0.64. Multiple shadows on top of a persistent asymmetry remain plausible.
3. **Timing.** The 2023–24 optical profiles fit better with a small backward shift than a forward one. The improvement is smaller than the disagreement between orientations. A changing shape can move a fitted peak. Neither rotation direction nor a recurrence time is measured.

[Analysis history, controls and priority](JOURNAL.md) · [Offline reproduction and image provenance](REPRODUCE.md)

## External Handoff

1. John Debes and the STScI TW Hya monitoring team could compare the two sectors in their separate STIS reductions.
2. Yu-Chia Lin and the University of Arizona NIRCam team could test the contrast with other reference-star libraries.
3. Compare the same 88 au sectors in the next public multi-orientation optical epoch.
4. A fixed broad maximum with moving narrow troughs would support a persistent scattering component.
5. Coherent motion of the entire optical and infrared pattern would favor a moving illumination pattern.
