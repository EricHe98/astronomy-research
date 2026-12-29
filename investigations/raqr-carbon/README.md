# R Aquarii · A brighter ultraviolet core

A red giant sheds gas beside a hot white dwarf. Hubble saw the **ultraviolet glow roughly double**. One carbon feature near 1909 Å nearly tripled, growing faster than its surroundings. A second blend near 2326 Å largely kept pace with the glow. Both sharpened and more of their light fell near the middle of Hubble’s detector.

**Established in the recorded light.** The far-ultraviolet continuum was already brighter in June 2025 than in June 2024. The near-ultraviolet comparison spans June 2024 to July 2026. Its carbon features brightened **2.53–3.35× and 2.03–2.59×** across extraction and calibration checks. Separate acquisition images show a brighter center. **Probable** change in the source within the aperture. **Inconclusive** whether new gas lit up, dust cleared or a different mixture of knots entered the beam. The spectra cannot show that the gas physically shrank.

**The original prediction failed.** We were testing a different pair of carbon lines in the far ultraviolet. We predicted the same line would stay stronger. The measured ratio fell from **1.21 ± 0.07 to 0.88 ± 0.07** in 2025. Pointing changed, the second value is only 1.8 error scales below equality and the July 2026 far-UV exposures recorded no science photons. The near-UV finding is retrospective. In our recorded commit sequence the spatial prediction precedes the measurement of that dimension.

![Separate 52-second images show the brighter center. Both near-UV features are sharper than a scaled copy of the first visit. The predicted ordering of the far-UV pair fails in 2025.](carbon.png)

*The top left shows the second acquisition image at each epoch, smoothed by 1.4 pixels for display. The top right compares the detected row profiles normalized to equal area. In C and D the dashed curve gives 2024 exactly the 2026 integrated line flux. The percentages give the share in the brightest 0.60 Å. EW is the width of surrounding continuum needed to supply the same energy as the whole feature. Ribbons show formal pixel errors plus 5% in C and D, formal errors in E and F. The ratio errors include background and repeatability tests. [Measurements](ledger.csv) · [Test history](JOURNAL.md) · [Replay](REPRODUCE.md)*

## What this adds

A telescope without a narrow slit can confuse a spread in sky position with a spread in gas speed. Here a second dimension of the detector shows that the distribution of light changed too. A model that only changes the speed distribution misses that observation. Models of the system after its recent eclipse have to account for the brighter center as well as the spectrum.

| Earlier work | Prior measurement or proposal | Comparison here |
|---|---|---|
| [Michalitsianos et al. 1988](https://doi.org/10.1086/166573) | C IV 1548/1551 about 0.6 near the stars and about 2 on the jet | Reprocessed IUE gives 0.38 and 0.93. The jet benchmark failed. No claim of a change since 1987. |
| [Meier & Kafatos 1995, Table 2A](https://doi.org/10.1086/176225) | Central C III] flux 4.8–8.7, flagged saturated. [O III] + C II] 4.4–8.2, in units below. | Hubble gives 2.56 → 7.42 and 4.61 → 10.45. Different apertures, spectral resolution and blends preclude a historical record claim. |
| [Liimets et al.](https://arxiv.org/abs/2511.14243) and [Schmid et al.](https://arxiv.org/abs/2610.05118) | New polar structure moving at 66 ± 19 mas/yr, changes in ionized clouds and dust around periastron | At that rate a feature can move about 0.13″ between our visits. We cannot identify individual clouds in these spectra. |
| [Alcolea et al. 2023](https://www.sea-astronomia.es/sites/default/files/archivos/proceedings15/vialactea/oral/alcoleaj.pdf), [Hinkle et al. 2022](https://doi.org/10.3847/1538-4357/ac8a47), [Omelian et al. 2025](https://doi.org/10.3847/1538-4357/adcab7) and Schmid et al. | Closest approach in 2019.9 ± 0.1. Dust associated with the white dwarf passing **in front of the giant** dimmed the giant roughly from 2019.5 to 2023.5. | All three COS visits follow the main dust minimum. A return of light from behind a patchy veil is plausible. The giant did not eclipse the white dwarf. |
| [Sankrit, HST GO 17451](https://www.stsci.edu/hst-program-info/program/?program=17451) | Designed the UV study of the inner nebula and comparison to earlier observations | We measure the repeat spectra, test a fixed shape and check the change across the image. **Priority unresolved.** |

## Measurements and physical scale

| Observable | 26 June 2024 | 9 July 2026 | What can affect it |
|---|---:|---:|---|
| C III] 1905–1911 Å | 2.56 | 7.42 | Includes the 1907 and 1909 components |
| C II] region 2322–2330 Å | 4.61 | 10.45 | Multiple lines and neighboring emission |
| Local continuum at 1909 / 2326 Å, per Å | 0.0650 / 0.0675 | 0.1290 / 0.1443 | Fitted sidebands contain weaker lines |
| Effective emission EW, same order | 39.5 / 68.3 Å | 57.5 / 72.4 Å | Less sensitive to a common flux calibration |
| Fraction in 0.60 Å, same order | 32.5%, 21.3% | 47.3%, 31.5% | Sensitive to the blend mix |
| Fraction in 17 rows, both positions | 68.7–69.4%, 65.3–66.4% | 77.7–78.1%, 79.46–79.54% | Spatial response and background |
| Image rate within 20 pixels, before / after centering | 30.4 / 32.1 s⁻¹ | 68.6 / 80.0 s⁻¹ | Broad band, separate photons |
| Apparent line power in solar units | 0.0054, 0.0097 | 0.0157, 0.0221 | No correction for dust or missing aperture light |

Fluxes are in 10⁻¹² erg cm⁻² s⁻¹. For scale we used 4π times distance squared times flux at 260 pc (about 850 light-years). The 2.5″ aperture spans about 650 AU and 17 rows span about 104 AU. At the [218 pc maser distance of Min et al. (2014)](https://arxiv.org/abs/1401.5574) the powers fall by 30%. The ratio between years does not depend on distance. Two samples 743 days apart cannot date an eruption or disentangle the giant’s 387-day cycle.

### Did every color rise together?

Across both far-UV detector segments and all six near-UV stripes, the underlying spectrum rose by roughly 2×. We estimate this continuum from the 35th percentile of one-angstrom bins to reduce contamination by bright lines. Using the 25th or 50th percentile gives 1.86–2.25×. The far-UV lines changed unevenly. Numbers below are sums of both members where applicable, in the same units as above. **These dates differ from the near-UV table.** The [observing plan](https://www.stsci.edu/hst/phase2-public/17451.pro) identifies the later visits as repeats after failures. We have no usable near-UV spectrum in 2025 or far-UV spectrum in July 2026.

| Far-UV feature | June 2024 | June 2025 | Factor |
|---|---:|---:|---:|
| C IV | 2.372 | 4.520 | 1.91 |
| O III] | 0.429 | 2.063 | 4.82 |
| He II region, 1640 Å | 0.326 | 1.073 | 3.30 |
| N V | 0.317 | 0.306 | 0.97 |
| Si IV | 0.433 | 1.003 | 2.31 |

Oxygen brightened faster than carbon measured in the same grating setting. The O III]/C IV flux ratio grew 2.53×. Applying the same changes in wavelength and integration windows to both ions and both visits still gives at least 2.06×. Allow each line and visit a different displacement and extraction, and the lower extreme is 0.82×. **Suggestive** of a change in the mix of emitting gas, vulnerable to the 2025 pointing problem. The oxygen and near-UV carbon factors cannot be combined into one simultaneous ionization measurement.

## Methods and error budget

We used the public COS spectra through December 2026, one sum per setting and visit. Only 2024 and July 2026 had usable medium-resolution near-UV data. We fitted a straight continuum to 3 Å on each side, integrated signed flux and slid a 0.60 Å window across each feature. We repeated the measurement on the separate detector positions, changed both limits by −0.5 to +1 Å and tried a constant background. The resulting brightening ranges are 2.79–3.03× and 2.24–2.34×. We then allowed opposite 5% calibration shifts at the endpoints. These are sensitivity ranges, not confidence intervals. Photon and fitted-continuum errors on each integral are below 0.5%.

A second check counts photons without flux calibration. With a wider extraction the increases are 2.85–2.90× and 1.98–2.00×. The difference from the calibrated 2326 Å ratio matters because the detector lost sensitivity. Six visits to the standard star G191-B2B in each grating span at most 4.2% in calibrated flux and 0.64 percentage points in spatial concentration. The standard uses nearby settings and cannot reproduce every pointing or focus error.

For the spatial test we subtracted the adjacent wavelength bands row by row, then measured the largest fraction in 17 adjacent rows within the usual 57-row height. The [prediction](https://github.com/EricHe98/astronomy-research/commit/59627ea) was an increase of at least five percentage points in **each** grating and focal position. The four increases were **8.3, 9.4, 14.2 and 13.1 points**. The neighboring continuum also gained 7–11 points. These are four checks of two visits. The two dimensions share photons. The acquisition images are separate exposures on the same telescope.

**Could one new bright spot explain it all?** Leave the old nebula unchanged and add light in the most favorable place. At 1909 Å at least 82–83% of that extra light must land in 17 rows. The point standard reaches 86%, so this check allows a compact addition. At 2326 Å the added light needs at least 90–91% there, above the standard’s 87.5%. This hints at a change in the surrounding nebula too. But the gap shrinks to 0.3–0.9 percentage points at the largest allowed brightening, and disappears for other core sizes at that limit. A point standard at a different wavelength cannot settle so small a discrepancy.

## What could overturn this?

1. **Different light entering the aperture** is the strongest objection. All spectra used the same circular aperture at nearly identical angles (0.021° range). Removing 0.083″ of commanded stellar motion from the 0.16″ guide shift leaves ~0.09″ for the near-UV visits. In the far UV the residual is **0.44″**. The [COS handbook](https://hst-docs.stsci.edu/cosihb/chapter-5-spectroscopy-with-cos/5-9-cos-spectroscopy-of-extended-sources) warns of attenuation beyond 0.4″ from center and losses for extended sources. The 57-row box reaches only ~0.67″ either side. Two knots need not be transmitted equally. The 2025 acquisition failed. In 2024 and 2026 the acquisitions succeeded, the near-UV brightening survives wider extractions and both acquisition image pairs show it. A knot crossing the aperture edge could still change the mixture. Matched, spatially resolved spectra could show whether the same patch of gas changed.
2. **Focus or calibration** would have to do more than rescale the spectra. Blurring the later profiles to the old peak fractions needs about 1.04 and 1.06 Å of added Gaussian width (FWHM). Even 0.25 Å leaves 45.6% and 30.3% in the cores. A point source normally has about 0.1 Å resolution here. An extended source can be much broader. A [separate camera check](JOURNAL.md#independent-camera) finds extended light but fails to reproduce two distinct peaks.
3. **A changing dust screen** can brighten the system. A uniform multiplier across each narrow band leaves its normalized shape unchanged. Selective obscuration, changing illumination and a different mix of emitting regions remain viable. Neither the line ratios nor the images uniquely measure mass transfer.

## External Handoff

1. Ravi Sankrit’s GO 17451 team at STScI could compare the September repeat once public, especially O III] against C IV.
2. Margarita Karovska’s R Aquarii team at the Center for Astrophysics could register the imaging against individual knots.
3. Hans Martin Schmid’s ETH Zürich group could compare the central change with resolved dust and Hα maps.
4. A short-slit UV map at matched roll and Mira phase could separate a brighter center from an entering knot.
5. If only the off-center emission changed, withdraw the central-source interpretation. Repeated central brightening would favor changing illumination or obscuration.
