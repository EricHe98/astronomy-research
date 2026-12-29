# Two young stars · Probable disk light in both bright and faint states

When a cloud hides a young star, does its planet-forming disk stay bright? Gaia watched **T Cha** fade by a factor of 42 and **RY Lup** by a factor of 4.6 between their brightest and faintest usable visits. It also measured something harder to see. The image was wider when Gaia scanned along the disk than when it scanned across it.

**Probable disk light.** Without supplying a direction, we recovered both known disk axes within 4° of the published values. The separately fitted bright and faint directions stay within 10° of the published axes. Independent images from Chile’s Very Large Telescope (VLT) predicted the pattern in later Gaia scans better than the same images turned sideways.

**Inconclusive change in elongation.** Neither star passed our planned test for an extra stretch *along the disk* during fades. A separate Gaia detector also missed its threshold. A **suggestive** pattern remains in the overall width. In one model, when the system gets four times fainter, the signal from the wings of the image gets about twice as faint. That signal depends on where light falls. This matters because a small cloud in our line of sight can hide the star while leaving most of the disk lit. A larger shadow could dim both. We cannot yet say how much the disk itself dimmed.

![Two VLT images with Gaia axes overlaid, all Gaia scans against the disk and rotated predictions, and brightness bins compared with a steady halo and uniform fading.](disks.png)

*Left.* Polarized H-band light, a masked stellar core and the dashed Gaia direction. Both images have the same angular scale and separate intensity stretches. *Center.* Each dot is an earlier scan, each triangle a later scan. Only the amplitude of each VLT prediction was fitted to the earlier scans. Errors are later root-mean-square residuals, weighting observing runs equally. *Right.* The wing signal is brightness times fractional broadening. Each point averages 9–11 visits. Bars show one standard error from leaving out whole observing runs. Model lines join predictions averaged at those same brightnesses and angles. That is why even the steady halo line bends. Errors on β describe scatter between runs. Model choice adds substantially more uncertainty.

## What was already known

| Source | Prior result | This comparison |
|---|---|---|
| [Pohl et al. 2017](https://arxiv.org/abs/1705.03477), T Cha | VLT polarimetry including visible wavelengths and a model at 114°, tilted 69°. [Huélamo et al.](https://arxiv.org/abs/1501.06483) measured about 113° in millimeter light. | Gaia 118° ± 11°. Our reduction of the H images gives 122° by light distribution, 119° in the signed image. |
| [Langlois et al. 2018](https://doi.org/10.1051/0004-6361/201731624), RY Lup | Scattered-light axis 107° ± 1°, inclination about 75°. [Bohn et al.](https://arxiv.org/abs/2112.00123) give an outer-disk angle equivalent to 107.5°. | Gaia 104° ± 2°. Our H reduction gives 108° by both methods. |
| [Harrison et al. 2026](https://arxiv.org/abs/2612.03891), Gaia DR4 | Both stars are in the [373 diffuse-light candidates](https://www.cosmos.esa.int/web/gaia/dr4-quick-look-images-and-supplementary-data-for-373-diffuse-light-candidates), with images and astrometric fit statistics. | Measure the orientation, then compare scans at different brightnesses. The Gaia observations overlap with theirs. |
| [Manset et al. 2009](https://doi.org/10.1051/0004-6361/200810945), RY Lup | Stronger polarization in faint states, a 1.2 mag range in V over 12 nights. | A larger *fraction* of scattered light alone cannot tell whether the *amount* changed. Gaia adds a spatial test. |
| [Xie et al.](https://arxiv.org/abs/2410.00136), T Cha | Large optical fades and a proposed inner-wall disruption in 2021. | Gaia’s series ends in 2019 and cannot test the 2021 event. |

**Priority unresolved.** The useful product here is a comparison on 141 dated optical scans, with physical alternatives and an independent check of geometry. Neither disk nor its variability is a new discovery. See the [search and decisions](JOURNAL.md).

## Physical scales and coverage

| Quantity | T Cha | RY Lup |
|---|---:|---:|
| Gaia DR4 source | 5199981334076455680 | 5996151172781298304 |
| Parallax, approximate distance | 9.763 mas, 102 pc / 334 light-years | 6.610 mas, 151 pc / 493 light-years |
| Representative stellar temperature | 5,600 K (Xie et al.) | 5,167 K ([Alqubelat et al.](https://arxiv.org/abs/2607.26803)) |
| VLT annulus at that distance | 18–53 au | 27–79 au |
| Gaia G range, bright to faint | 9.79–13.86 mag | 10.14–11.80 mag |
| Gaia image records → with photometry → used | 90 → 81 → 75 | 78 → 73 → 66 |
| CCD profiles / day groups / later groups | 587 / 50 / 17 | 519 / 30 / 10 |
| Image axis in bright / faint halves | 120° ± 14° / 124° ± 14° | 102° ± 2° / 105° ± 4° |
| VLT H science exposures / centering frames | 120 / 2 on 20 Feb 2016 | 32 / 5 on 27 May 2016 |

Here mas means milliarcseconds. One au is Earth’s orbital radius. Distances are inverse-parallax scales only. Both stars fit a single moving point poorly (RUWE 2.61 and 2.51). The annulus selects light in the VLT images. Gaia has no sharp ring-shaped aperture.

## Methods and decisive tests

**Measure the shape.** Sum each usable Gaia AF2–9 image across the scan and remove the median outer background. A broad image has less contrast at a fixed spatial frequency than a point. At two waves across an 18-sample strip (wavelength ≈530 mas), compare the normalized Fourier amplitude with a point-source response learned on 59 nearby stars, allowing for color, brightness, time and detector configuration. Take the median log deficit across CCDs per passage. Fit a constant plus sine and cosine of twice the scan angle. Its maximum defines the long axis east of north, modulo 180°. The angle quoted above uses all scans, with errors from deleting whole runs separated by gaps over one day.

**Test the direction independently.** Combine cycles of four VLT polarization exposures and project the observed H-band light distribution onto Gaia’s actual scan angles. Fit one positive scale on the earlier two thirds of runs. Turning each disk 90° increases the error on later scans from **8.72 to 10.07** parts per thousand for T Cha and **9.02 to 11.25** for RY Lup. This retrospective comparison uses a time split set in advance. It is an imperfect prediction because optical total light and infrared polarization weight dust differently. The VLT observations check direction, not how light varied across the Gaia years.

**Test the fades.** The planned interaction was the coefficient of inverse brightness × cosine of twice the angle from the published long axis, with separate mean-width and static angular terms. It was positive in both time sections of each star, but fell below three run errors in both. Only about nine runs per star carry the effective leverage. The later motion of RY Lup also failed a specific southwest prediction.

| Test, both stars retained | T Cha | RY Lup |
|---|---:|---:|
| Planned stretching coefficient, parts per thousand per unit inverse light | +1.17 ± 0.58 | +0.94 ± 3.99 |
| Run sign flips at least as strong, out of 32,768 | 3 | 12,308 |
| Later error, uniform attenuation / steady halo / fitted interaction, parts per thousand | 9.01 / 8.18 / 6.72 | 8.54 / 12.58 / 6.35 |
| Runs beating those two rivals | 12 and 10 of 17 | 5 and 7 of 10 |
| Sky Mapper prediction after fitting static shape, in run errors | +1.08 | +2.48 |

The flip test holds the observed sampling and leverage fixed. The separate deletion rule tests how much the fitted slope changes when a run is missing. **The combined screen failed**, including on T Cha. A few large misses help explain the later average error advantage.

**What would have to fade?** In an exploratory fit let F be the system’s G flux relative to an early bright reference and D be one minus the measured-to-point Fourier amplitude ratio. Fit D = F^(β−1) × [a + b cos(2θ) + c sin(2θ)]. For a weak halo of fixed shape, F D weights its light by 1 − cos(2πx / 530 mas), where x is the projected separation. A steady halo gives β = 0. A uniform screen gives β = 1. The fits give 0.44 ± 0.07 and 0.57 ± 0.10. Holding out one run at a time, their errors are 6.97 and 6.88 parts per thousand. A static elongated image plus a quadratic change in width with magnitude comes close at **7.18 and 7.21**. Shadowing, changing illumination, a mix of steady and attenuated light, and calibration remain plausible.

## What could overturn the interpretation?

1. **Color is the strongest challenge.** Both stars redden as they fade. Magnitude and color correlate at 0.96. Allow a residual linear color term and β becomes 0.34 ± 0.14 and 0.61 ± 0.38. T Cha alone ranges from 0.22 to 0.74 across two detector modes. The numerical exponents are model dependent.
2. **Saturation and sampling matter.** Rejecting every strip with a nonzero first processing word leaves 71 and 59 visits with axes 118° and 103° and β of 0.46 and 0.59. Sky Mapper used separate photons but flagged saturated samples in 134 of 137 images. Its failure gives little leverage. The two disks also point in similar directions, so a common directional bias could affect both.
3. **A neighboring point could stretch the image.** A fitted point can rival the RY Lup fit at one spatial frequency. It predicts much too much broadening at the adjacent frequencies. Even the proposed 0.04 au inner pair in RY Lup spans only about 0.26 mas. A resolved series finding a separate variable source along either disk would change the attribution.

[Replay the measurements](REPRODUCE.md) · [Calibration, alternatives and failure record](JOURNAL.md) · [Compact observations](scans.npz)

## External Handoff

A. Pohl and the T Cha imaging team could compare the Gaia widths with their optical disk models.<br>
M. Langlois and the SPHERE disk team could check the projected RY Lup light distribution.<br>
The Gaia DPAC diffuse-light team could test variable-color point sources with these scan histories.<br>
The deciding observation is calibrated visible-light imaging polarimetry through a fade and recovery, with simultaneous total flux.<br>
A steady outer signal would favor a narrow occultation. A dimmer disk at the same phase would favor changing illumination or wider obscuration.
