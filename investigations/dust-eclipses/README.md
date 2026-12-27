# R CrB · Probable eastward shift of the light during a deep fade

R Coronae Borealis sometimes makes enough soot to hide almost all of its light. When that happened in 2015–16, **the faint glow appeared wider than a star and its centre shifted east**. Imagine covering one side of a lamp. Its bright spot can shift to the other side, but it cannot move beyond the lamp unless light reaches you from somewhere else.

**Established in the images.** During the fade the image was broader than nearby stars observed with the same Gaia setup. Hubble had already seen a halo in 2009. Measuring those images again with a nearby star as a reference recovers the broadening in two colours.

**Probable.** The light moved well outside the visible stellar disc. At the same apparent brightness the fitted eastward shift is about **12 mas on the way down and 5 mas on the way back**. Different data cuts give roughly 12–14 and 3–6 mas. One milliarcsecond (mas) here is about 1.4 times the Earth–Sun distance. The star itself has an estimated angular radius of just 0.24 mas.

**Suggestive.** Dust catching starlight off to one side could explain both observations. Which part of the halo lit up is **inconclusive**. The difference between seasons is also less secure than the direction. Only one fade supplies the evidence. Hubble’s earlier images cannot verify the direction Gaia measured six years later.

**The first prediction failed.** A constant shift throughout the deep part of the fade made seven withheld measurements worse. A second, specified model in which the extra light stays constant while the star varies did better than zero shift, but still missed several measurements badly. The changing displacement above comes from a retrospective fit. Neither simple model passed as an accurate forecast.

![R CrB faded by seven magnitudes. A fixed shift misses the withheld return. Gaia and Hubble see broader images than point sources, while a model with one neighbour predicts excessive skew.](halo.png)

**Reading the figure.** In B, Gaia measures along a different direction each visit. A westward scan gives a negative projection for an eastward shift. Both predictions use only training positions. The last four groups, shaded, contain the seven withheld crossings. Bars show the larger of the median position error and scatter in the group. C and D use the same eight groups with suitable images. The dashed line is the typical Gaia contrast. The 191 mas pair best fits that one contrast at the fitted direction, yet misses the asymmetry in D. Hubble V and I denote F555W and F814W. Their bars span comparison exposures, apertures and pixel treatments.

## What this changes

The 2015–16 event gives a scale and direction for light that can bias a stellar parallax. A shift of several mas dwarfs the nominal 0.72 mas parallax. A correction based only on the star’s brightness or average colour could leave a different error on the return to full light. For distance work, compare the bright-state solution with the all-epoch fit. For dust models, predict the centre and width of the optical image at the same brightness on both sides of a fade. This study does not provide a revised distance.

| Prior observation | What this measurement adds |
|---|---|
| [Pigott, 1795, via VSX](https://vsx.aavso.org/index.php?view=detail.top&oid=10600) · visual range 5.61–15.1 mag | Gaia G = 6.10–13.50 in 117 matched crossings. The bands and dates differ. |
| [Ohnaka et al.](https://arxiv.org/abs/astro-ph/0201049) · infrared shell model with a 19 mas inner boundary at maximum | The optical image during the fade has a Gaussian-equivalent full width near 60 mas. It is a different observable and epoch. |
| [Clayton et al. (2011)](https://arxiv.org/abs/1110.3235) · marginally resolved Hubble halo, model radii up to 0.3″, faint western star | Relative image contrast 0.71 and 0.84 in those two Hubble bands and about 0.90 in Gaia. The western source lies in the wrong direction. |
| [Jeffers et al. (2012)](https://arxiv.org/abs/1203.1265) · separate cloud 1.3″ southeast | The Gaia measurements concern the inner light distribution. They cannot identify that cloud as its source. |
| [Tisserand et al.](https://arxiv.org/abs/2309.10148) · warned against using the DR3 parallax because of colour changes | Eastward response persists without the nominal colour correction. Independent Hubble imaging supports extended emission. |
| [Marquart (2026)](https://doi.org/10.5281/zenodo.25374000) · 12.68 mas formal pair solution, flagged suspect, below detection threshold | Variable-light astrometry plus faint-state profiles. No secure binary. **Priority remains unresolved.** |

| Physical quantity | Estimate and assumption |
|---|---|
| Star | Hydrogen-poor carbon supergiant, about 6,750 K and 73.4 solar radii in the Jeffers et al. model |
| Adopted distance | 1.4 kpc or 4,570 light-years from the earlier work. Tisserand et al. allow 0.7–1.4 kpc. Physical lengths halve at the near end. |
| Reference to minimum | G = 6.19 to 13.50, a factor of about 837 in light. A partial eclipse confined to the star cannot move the centre more than one stellar diameter between any two states. |
| East component at G = 12.85 | 12.4 ± 1.7 and 5.4 ± 1.0 mas from visit resampling, about 17 and 8 AU. The data-cut ranges above describe extra calibration sensitivity. |
| Image width | Roughly 56–65 mas across three spatial frequencies, or 78–91 AU at 1.4 kpc. This is an equivalent blur width, not a measured shell diameter. |

## How the measurement works

**Selection.** The [decision ledger](ledger.csv) covers 34 GCVS RCB stars, 17 uncertain entries, 36 pulsating controls and seven benchmark sightlines. The four previously problematic bright stars form the primary family. Nine pulsators had enough faint coverage for a comparable test. AW Per, an unresolved multiple, gave a blind direction of 85° against 76–99° measured by [interferometry](https://arxiv.org/abs/2406.17881). Partly resolved pairs failed. This argues for caution in crowded fields. The [journal](JOURNAL.md) records all failures and injections.

**Positions.** Combine each Gaia crossing’s usable astrometric CCDs by their median, excluding Sky Mapper. Fit sky position, motion and parallax, a colour response, field and exposure-gate offsets, and twice the scan angle in sine and cosine. A deep crossing is ≥3 mag below the tenth-percentile G reference. Require six on at least three grouped days, 12 bright crossings and measurable projections in two directions. Eleven stars met those conditions and ten also had stable training geometry. Withhold the final third of deep days, keeping their measured brightness as a predictor. Compare the constant step with displacement **b × (F₀/F − 1)**, where F₀ is the reference flux. A stationary off-axis light source gives this dependence when the centroid measures the total first moment. The coefficient b is an angular response, not a separation.

| Primary star | Deep crossings / days | Step gain | Withheld step gain | Withheld inverse-flux gain |
|---|---:|---:|---:|---:|
| V854 Cen | 5 / 4 | 16.0 | unstable | unstable |
| V CrA | 18 / 11 | 62.6 | −48.3 | −209.9 |
| R CrB | 28 / 11 | 793.6 | −1,059.3 | +579.7 |
| SU Tau | 20 / 11 | 13.1 | −18.0 | −13.0 |

Gain is the drop in weighted squared residuals (χ²) relative to each model’s own zero-shift fit. The step excludes intermediate brightnesses. On the seven held crossings the two predictions give χ² = 1,191 and 146 respectively, so the second model still misses the return. On all 117 crossings, allowing separate coefficients before and after the gap between November 2015 and March 2016 lowers χ² from 203.8 to 32.9 for two extra parameters. With a 0.50 mas error floor and correlated observations these are descriptive scores. At G = 12.85 both seasons have nearby data. The fitted directions are 77° and 94° east of north.

**Images.** Measure how rapidly structure washes out at progressively finer angular scales. Divide the Fourier amplitudes of 190 ungated Gaia detector windows by [empirical point-source templates](https://arxiv.org/abs/2612.32202), then by nearby controls in the same field of view and window class within a day. Average by medians over detectors, crossings and finally eight visit groups. At a spatial period of 354 mas a point gives 1. The eight values are 0.857–0.950 with median 0.904 and group scatter 0.029. Comparable control ratios span 0.976–1.019, with repeated use of the same 16 stars. The middle frequency was chosen after inspection. The adjacent ones agree on broadening. Hubble gives the same qualitative result with a different telescope, detector, year and comparison star.

**The strongest alternative.** A faint companion or background star can pull the centre east. Two point sources must also produce the observed broadening and asymmetry as the scan rotates. A free pair fits the image summaries about as well as a symmetric blur, but needs an extra source around G = 14.26. In 2009 even allocating all the central Hubble light to one persistent, ordinary stellar continuum gives about G ≥ 15.16. Allowing half a magnitude for calibration and spectral differences still leaves tension. This argument weakens for variable or obscured companions, atypical spectra or a changing distribution of light. A changing halo plus a companion is possible.

**What could overturn this.** Matched point sources with the same extreme colours, gate history and spectra showing the same effects would undermine the sky interpretation. The controls do not reproduce every one of those properties. A resolved eastern source with the required flux, trajectory and spectral behaviour could replace scattering as the dominant explanation. The most useful observation is resolved optical polarimetry during a new fade, repeated at the same brightness during recovery, with a bright-state reference.

[Reproduce the measurements](REPRODUCE.md) · [Design, calibration and limitations](JOURNAL.md)

## External Handoff

- Geoffrey C. Clayton’s R CrB group at LSU could compare the two epochs with the original Hubble halo interpretation.
- P. Tisserand and the IAP coauthors of the Gaia study could check the colour and distance implications.
- The [ExPo team](https://www.ing.iac.es/PR/wht_info/whtexpo.html) could advise on separating a compact halo from the larger southeast cloud.
- Target R CrB, Gaia DR4 1224565824009709312, at 15h48m34.42s +28°09′24.3″ (J2000).
- Request a bright reference and two matched-brightness polarimetric visits near G = 13, with a nearby point-source standard.
