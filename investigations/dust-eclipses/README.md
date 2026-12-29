# R CrB · Probable eastward shift of the light during a deep fade

R Coronae Borealis sometimes makes enough soot to hide almost all of its light. When that happened in 2015–16, **the faint glow appeared wider than a star and its centre shifted east**. Imagine covering one side of a lamp. Its bright spot can shift to the other side, but it cannot move beyond the lamp unless light reaches you from somewhere else.

**Established in the images.** During the fade the image was broader than nearby stars observed with the same Gaia setup. Hubble had already seen a halo in 2009. Measuring those images again with a nearby star as a reference recovers the broadening in two colours.

**Probable · about 8 mas east near G = 12.9.** At G = 12.85 the fitted shift is 7.6–8.8 milliarcseconds (mas) east across the original detector checks. Even a more flexible detector fit gives 7.4 mas, and readings used in Gaia’s own position solution give 7.0 mas. That puts the centre of the light about 10–12 Earth–Sun distances east at the adopted distance. The star’s estimated angular radius is only 0.24 mas. **The size is much less certain than the direction.** Leaving out six months at a time gives 5.7–12.8 mas east. The two sides of this one fade carry most of the information.

**Suggestive · the pattern may have changed.** Separate fits give about 12 mas on the way down and 5 mas on the way back. Only one pair of visit groups closely matches in brightness near G = 12.85. The contrast depends on extending an inverse-flux law across the rest of the fade. Dust scattering starlight off to one side could explain the eastward shift and the width. The location of that dust is **inconclusive**. Hubble observed a different fade six years earlier.

**The first prediction failed.** A constant shift throughout the deep part of the fade made seven withheld measurements worse. A second, specified model in which the extra light stays constant while the star varies did better than zero shift, but still missed several measurements badly. The changing displacement above comes from a retrospective fit. Neither simple model passed as an accurate forecast.

![R CrB faded by seven magnitudes. A fixed shift misses the withheld return. Gaia and Hubble see broader images than point sources, while only the 191 mas pair predicts excessive skew.](halo.png)

**Reading the figure.** In B, Gaia measures along a different direction each visit. A westward scan gives a negative projection for an eastward shift. Both predictions use only training positions. The last four groups, shaded, contain the seven withheld crossings. Bars show the larger of the median position error and scatter in the group. Purple squares at groups 4 and 8 mark nearby stars at the matched brightness dates. Their bars span the control range and are almost hidden by the squares. C and D use the same eight groups with suitable images. The dashed line is the typical Gaia contrast. The 191 mas pair best fits that one contrast at the fitted direction, yet misses the asymmetry in D. The 61.5 mas free pair and 71 mas pair locked to the fitted displacement are stronger joint rivals. Only groups with usable ungated detector strips enter C and D. Hubble V and I denote F555W and F814W. Their bars span comparison exposures, apertures and pixel treatments.

## What this changes

The 2015–16 event gives a scale and direction for light that can bias a stellar parallax. A shift of several mas dwarfs the DR4 parallax of 0.717 ± 0.128 mas (RUWE 8.52). A correction based only on the star’s brightness or average colour could leave a different error on the return to full light. For distance work, compare the bright-state solution with the all-epoch fit. For dust models, predict the centre and width of the optical image at the same brightness on both sides of a fade. This study does not provide a revised distance.

| Prior observation | What this measurement adds |
|---|---|
| [Pigott, 1795, via VSX](https://vsx.aavso.org/index.php?view=detail.top&oid=10600) · visual range 5.61–15.1 mag | Gaia G = 6.10–13.50 in 117 matched crossings. The bands and dates differ. |
| [Ohnaka et al.](https://arxiv.org/abs/astro-ph/0201049) · infrared shell model with a 19 mas inner boundary at maximum | The optical image during the fade has a Gaussian-equivalent full width near 60 mas. It is a different observable and epoch. |
| [Clayton et al. (2011)](https://arxiv.org/abs/1110.3235) · marginally resolved Hubble halo, model radii up to 0.3″, faint western star | Relative image contrast 0.71 and 0.84 in those two Hubble bands and about 0.90 in Gaia. The western source lies in the wrong direction. |
| [Jeffers et al. (2012)](https://arxiv.org/abs/1203.1265) · separate cloud 1.3″ southeast | The Gaia measurements concern the inner light distribution. They cannot identify that cloud as its source. |
| [Tisserand et al.](https://arxiv.org/abs/2309.10148) · warned against using the DR3 parallax because of colour changes | Eastward response persists without the nominal colour correction. Independent Hubble imaging supports extended emission. |
| [Walker, Tuntsov & Suvorov (2026)](https://arxiv.org/abs/2609.34357), §8.1 and Tables 1, C.1 · proposed Gaia DR4 as a test of scattered light. Model peak shifts reach 47–110 AU, or 26–86 AU for large grains (~19–79 mas overall at 1.4 kpc). | An initial archival test gives ~11–12 AU near G = 12.85 (~17 AU in the suggestive 2015 fit alone), several times below most model peaks. Their centroid uses direct and singly scattered light. The sampled point-source position and the peak light centroid can differ. Neither measures the orbital radius. |
| [Montiel et al.](https://arxiv.org/abs/1505.04173) · large far-infrared shell. [Decin et al.](https://arxiv.org/abs/2612.08306) · convective photocentre noise in evolved stars | The extended shell and this inner optical glow probe different scales. Photospheric convection alone cannot move the true centre beyond the stellar limb. |
| [Marquart (2026)](https://doi.org/10.5281/zenodo.25374000) · 12.68 mas formal pair solution, flagged suspect, below detection threshold | Variable-light astrometry plus faint-state profiles. No secure binary. **Priority remains unresolved.** |

| Physical quantity | Estimate and assumption |
|---|---|
| Star | Hydrogen-poor carbon supergiant, about 6,750 K and 73.4 solar radii in the Jeffers et al. model |
| Adopted distance | 1.4 kpc or 4,570 light-years from the earlier work. Tisserand et al. allow 0.7–1.4 kpc. Physical lengths halve at the near end. |
| Reference to minimum | G = 6.19 to 13.50, a factor of about 837 in light. A partial eclipse confined to the star cannot move the centre more than one stellar diameter between any two states. |
| East component at G = 12.85 | One response gives 8.75 mas. Separate fits give 12.4 ± 1.7 and 5.4 ± 1.0 mas from visit resampling. **Suggestive** seasonal difference, with data-cut ranges of 12–14 and 3–6 mas. |
| Image width | Roughly 56–65 mas across three spatial frequencies, or 78–91 AU at 1.4 kpc. This is an equivalent blur width, not a measured shell diameter. |

## How the measurement works

**Selection.** The [decision ledger](ledger.csv) covers 34 GCVS RCB stars, 17 uncertain entries, 36 pulsating controls and seven benchmark sightlines. The four previously problematic bright stars form the primary family. Nine pulsators had enough faint coverage for a comparable test. AW Per, an unresolved multiple, gave a blind direction of 85° against 76–99° measured by [interferometry](https://arxiv.org/abs/2406.17881). Partly resolved pairs failed. This argues for caution in crowded fields. The [journal](JOURNAL.md) records all failures and injections.

**Positions.** Combine each Gaia crossing’s usable astrometric CCDs by their median, excluding Sky Mapper. Fit sky position, motion and parallax, a colour response, field and exposure-gate offsets, and twice the scan angle in sine and cosine. A deep crossing is ≥3 mag below the tenth-percentile G reference. Require six on at least three grouped days, 12 bright crossings and measurable projections in two directions. Eleven stars met those conditions and ten also had stable training geometry. Withhold the final third of deep days, keeping their measured brightness as a predictor. Compare the constant step with displacement **b × (F₀/F − 1)**, where F₀ is the reference flux. Gaia’s centroid_pos_al is a point-source profile fit and can differ from the true first moment of asymmetric light. A stationary off-axis light source gives this dependence when the centroid measures the total first moment. The coefficient b is an angular response, not a separation.

| Primary star | Deep crossings / days | Step gain | Withheld step gain | Withheld inverse-flux gain |
|---|---:|---:|---:|---:|
| V854 Cen | 5 / 4 | 16.0 | unstable | unstable |
| V CrA | 18 / 11 | 62.6 | −48.3 | −209.9 |
| R CrB | 28 / 11 | 793.6 | −1,059.3 | +579.7 |
| SU Tau | 20 / 11 | 13.1 | −18.0 | −13.0 |

Gain is the drop in weighted squared residuals (χ²) relative to each model’s own zero-shift fit. The step excludes intermediate brightnesses. On the seven held crossings the two predictions give χ² = 1,191 and 146 respectively, so the second model still misses the return. On all 117 crossings, allowing separate coefficients before and after the gap between November 2015 and April 2016 lowers χ² from 203.8 to 32.9 for two extra parameters. With a 0.50 mas error floor and correlated observations these are descriptive scores. At G = 12.85 both seasons have nearby data. The fitted directions are 77° and 94° east of north.

**Could the detector move the image?** On the same 117 crossings, calibration alone gives χ² 2,605. Allowing detector offsets by magnitude step, exposure gate or inverse flux gives 2,076–2,584. Projecting an eastward displacement onto each scan gives **204**. Even within a single window class the projected sign flips as Gaia rotates, from −14.4 to +9.4 mas in 1D and about −4.8 to +4.7 mas in 2D. A fixed detector jump cannot explain this.

**Could the whole star have moved?** Four closely spaced crossings make the apparent motion unusually fast for a star pulled around by a companion. Gaia left exactly those crossings out of its own position solution. Without them the eastward shift survives, but [the speed test](JOURNAL.md#could-a-companion-pull-the-star-that-far) allows a much more ordinary orbit. The measurements cannot establish a massive companion.

**A check that needs no brightness law.** Gaia scanned almost perpendicular directions on 25 October 2015 and 30 May 2016. The star was within 0.035 mag of the same brightness, on the same detector row with the same settings. Relative to the bright-star trajectory the two readings were −5.01 and +4.49 mas. A fixed detector offset cancels in their **9.50 mas difference**. If the sky displacement stayed the same, its component almost due east was 6.82 mas. If it changed, one or both displacements must reach at least half the difference (4.75 mas at the measured values), assuming no changing bias. This retrospective check reuses the Gaia measurements. The first crossing has a grossly discrepant reading on the separate Sky Mapper detector (−359 mas relative to the main camera). The other field of view, omitting this crossing and relaxing the detector-row match, gives +9.69 mas.

**Did nearby stars move too?** Over the same two dates (groups 4 and 8 in B), R CrB’s median along-scan position changed by 9.53 mas relative to its bright trajectory. For all 16 nearby comparison stars the changes ranged from −0.09 to +0.11 mas. This makes a shared pointing error unlikely. The controls were chosen for good overall Gaia positions. None reproduces the target’s extreme brightness and colour changes, so this comparison cannot give a false-alarm rate.

The nine eligible long-period variables reach only G = 9.41 at brightest and never use Gate 4. R CrB reaches G = 6.10. V854 Cen spans G = 6.94–13.47 and crosses from Gate 4 to 0 without a comparable eastward signal, but has just five deep crossings. These checks cannot exclude a colour-dependent calibration error peculiar to this star.

**Images.** Measure how rapidly structure washes out at progressively finer angular scales. Divide the Fourier amplitudes of 190 ungated Gaia detector windows by [empirical point-source templates](https://arxiv.org/abs/2612.32202), then by nearby controls in the same field of view and window class within a day. Average by medians over detectors, crossings and finally eight visit groups. At a spatial period of 354 mas a point gives 1. The eight values are 0.857–0.950 with median 0.905 and group scatter 0.029. The 178 matched control ratios span 0.976–1.028, with repeated use of the same 16 stars. The middle frequency was chosen after inspection. The adjacent ones agree on broadening. Hubble gives the same qualitative result with a different telescope, detector, year and comparison star.

**The strongest alternative.** A faint companion or background star can pull the centre east. Two point sources must also produce the observed broadening and asymmetry as the scan rotates. A free pair fits the image summaries about as well as a symmetric blur, but needs an extra source around G = 14.26. In 2009 even allocating all the central Hubble light to one persistent, ordinary stellar continuum gives about G ≥ 15.16. At fixed flux × separation this sets a minimum separation of **73.8 mas for any steady source**, including a persistent dust clump under the same spectral assumptions. Relaxing the ceiling by half a magnitude lowers it to 46.6 mas. The Hubble comparison uses one reference star and very different exposures. This argument weakens for variable or obscured companions, atypical spectra or a changing distribution of light. [Looking directly at the Hubble pixels](JOURNAL.md#how-much-steady-light-could-hubble-have-missed) leaves too little light for the 61.5 mas pair even with that allowance. The 71 mas pair survives it. A changing halo plus a companion is possible.

**What could overturn this.** Matched point sources with the same extreme colours, gate history and spectra showing the same effects would undermine the sky interpretation. The controls do not reproduce every one of those properties. A resolved eastern source with the required flux, trajectory and spectral behaviour could replace scattering as the dominant explanation. The most useful observation is resolved optical polarimetry during a new fade, repeated at the same brightness during recovery, with a bright-state reference.

[Reproduce the measurements](REPRODUCE.md) · [Design, calibration and limitations](JOURNAL.md)

## External Handoff

- Geoffrey C. Clayton’s R CrB group at LSU could compare the two epochs with the original Hubble halo interpretation.
- P. Tisserand and the IAP coauthors of the Gaia study could check the colour and distance implications.
- The [ExPo team](https://www.ing.iac.es/PR/wht_info/whtexpo.html) could advise on separating a compact halo from the larger southeast cloud.
- Target R CrB, Gaia DR4 1224565824009709312, at 15h48m34.42s +28°09′24.3″ (J2000).
- Request a bright reference and two matched-brightness polarimetric visits near G = 13, with a nearby point-source standard.
