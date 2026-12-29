# SN 1987A · Established brightening of fast debris in the southwest

A star exploded in the Large Magellanic Cloud in 1987. Decades later, gas racing away from us at about **2,200 km/s** is lighting up, projected against the bright ring left by the star. Between 2022 and 2025, Webb saw the fast part of one spectral feature brighten **roughly two to three times**. A different instrument on Webb saw a similar increase in an iron line. Slower gas in the same patch showed no comparable surge.

**What this adds.** Larsson and colleagues had mapped the debris. Kavanagh and colleagues measured early changes and predicted more. The September–October 2025 data test that prediction, including how much brighter the fast gas became relative to the slow gas. This is an archival measurement of a known interaction. Priority for the 2025 comparison is unresolved.

**Established** refers to the increase in the selected velocity range. **Probable** describes the interpretation that much of this extra light comes from iron-bearing debris. The most important uncertainty is how precisely the images line up. Even without aligning the images, this fast component more than doubles in a large circle. The exact change in the smaller arc is less secure. The fraction due to iron versus blended silicon near 1.64 µm, and whether more emitting material or stronger heating drives it, remain **inconclusive**.

![Webb image and matched spectral maps of the southwest arc. The large redshifted peak grows in both instruments. Iron fits its shape better than silicon moving at the same speeds.](ring.png)

## What could have fooled us

The first two predictions **failed**. We found no reliable evidence that the infrared ring was expanding faster than its optical knots. One arc then caught our attention, but Hubble did not see the predicted optical brightening. Worse, the 2022 Webb camera mosaic understated flux compared with individual exposures. We withdrew the apparent 36% broadband increase. **Do not use the mosaic ratio as a variability measurement.**

The deciding evidence comes from spectra. Motion shifts light to longer wavelengths, so a spectrum separates slow knots in the ring from much faster material projected against them. In our recorded commit sequence the velocity test precedes the 2025 spectral comparison. The added line-identification checks are retrospective. This follow-up was motivated by the images and published work. It was not the original hunt. [Timeline, controls and failed tests](JOURNAL.md) · [Replay](REPRODUCE.md).

## Prior measurements and this test

| Earlier work | Published result | Here |
|---|---|---|
| [Larsson et al. 2019](https://arxiv.org/abs/1910.09582), [Kangas et al. 2023](https://arxiv.org/abs/2301.00172), [Tegkelidis et al. 2024](https://arxiv.org/abs/2410.00625) | Optical and K-band ring expansion 680 ± 50 and 690 ± 190 km/s. Individual late knots 40–660 km/s | Hubble 2011–22 F625W brightness pattern about 520 km/s by a different estimator. No positive Webb differential in the reserve pair. |
| [Matsuura et al.](https://arxiv.org/abs/2404.10042), [Arendt et al.](https://arxiv.org/abs/2309.13011) | Line-rich short-wave emission and exterior 3–5 µm continuum in 2022 | The southwest evolves differently across filters. Camera systematics limit the absolute comparison. |
| [Larsson et al. 2023](https://arxiv.org/abs/2302.03576) and [2025](https://arxiv.org/abs/2508.03395), [Kavanagh et al. 2026, §5.5 and Table 9](https://doi.org/10.3847/1538-4357/ae5e68) | Southwest iron near +2,200 km/s. Southern 5.34 µm flux 51.7 ± 5.4 → 62.4 ± 6.4 in 2022–23 | The broad southern extraction gives 49.4 → 61.7 → **103.6** through 2025. Similar early values despite different apertures and velocity definitions. |

## Measurements and physical scale

Fluxes in 10⁻²³ W/cm², before extinction corrections. The fast interval is +1,200 to +3,500 km/s. These are window integrals. They omit parts of the lines included in published total fluxes. The core covers ±600 km/s. The last column expands the fast measurement to the southern half in ring coordinates. Each row is one visit product. The two 2025 NIRSpec modes overlap in time and instrument calibration.

| UTC | Instrument and feature | Fast arc | Core | Wider arc | Southern half |
|---|---|---:|---:|---:|---:|
| 2022 Jul 16 | NIRSpec G140M 1.644 µm | 13.69 | 8.64 | 16.58 | 20.65 |
| 2024 Feb 19 | NIRSpec G140H 1.644 µm | 21.46 | 7.52 | 25.34 | 31.33 |
| 2025 Sep 27 | NIRSpec G140H 1.644 µm | 39.03 | 6.72 | 45.59 | 54.69 |
| 2025 Sep 28 | NIRSpec G140M 1.644 µm | 38.59 | 6.47 | 44.89 | 52.88 |
| 2022 Jul 16 | MIRI MRS 5.340 µm | 23.81 | 0.85 | 32.65 | 49.40 |
| 2023 Aug 04 | MIRI MRS 5.340 µm | 31.72 | 0.71 | 44.09 | 61.73 |
| 2025 Oct 07 | MIRI MRS 5.340 µm | 53.61 | 0.84 | 76.49 | 103.55 |

| Quantity | Value and interpretation |
|---|---|
| Distance assumed | [49.6 kpc](https://doi.org/10.1038/s41586-019-0999-4), about 162,000 light-years. One arcsecond spans 0.24 pc. |
| Projected location | The 2025 near-IR fast map peaks about 0.45″ west and 0.61″ south of the fitted center, about 0.18 pc in projection. The mask follows the apparent ring, without assuming ejecta lie in its plane. |
| Recession | Smoothed peaks +2,151 to +2,236 km/s, roughly 0.7% of light speed. This is a line-of-sight component, not the ring expansion speed. |
| Apparent luminosity in the fast arc | At the adopted distance, 1.644 µm grows from 0.105 to 0.297 solar luminosities and 5.340 µm from 0.183 to 0.412. These are isotropic equivalents in selected channels only. |
| Discriminator | In G140M the fast/core ratio rises from 1.58 to 5.97. A single throughput change would scale both. The MIRI core is too weak to use as a reliable denominator. |

## Methods and error budget

We register NIRSpec's slow component against Hubble and MIRI's adjacent continuum against Webb imaging, independently of the fast peak. We integrate fractional pixels in the same 45° southwest sector at deprojected radii 0.68–1.08″, then widen to 0.40–1.30″. We subtract a local linear continuum, integrate over frequency and solid angle and compare matching modes. All eight sectors have full coverage in the tested velocity windows. The wavelengths are barycentric, expressed as optical velocities relative to +286.7 km/s. [Exact conventions](REPRODUCE.md).

| Fast arc comparison | Nominal factor | Independent 50 mas displacements and ±10% scales | Same stress at 100 mas | Largest absolute control change vs arc change |
|---|---:|---:|---:|---:|
| 1.644 µm, G140M 2022–25 | 2.82 | 2.02–4.17 | 1.68–5.47 | 2.64 vs 24.90 |
| 1.644 µm, G140H 2024–25 | 1.82 | 1.31–2.58 | 1.10–3.22 | 1.55 vs 17.58 |
| 5.340 µm, 2022–25 | 2.25 | 1.51–3.58 | 1.24–4.89 | 4.25 vs 29.80 |
| 5.340 µm, 2023–25 | 1.69 | 1.17–2.55 | 1.00–3.25 | 5.29 vs 21.89 |

These are **sensitivity ranges**, not confidence intervals. We place each visit at its least favorable of eight directions and allow opposing calibration errors. The control is the largest change in any other arc at the same velocities or any arc at mirrored blue velocities, including real emission. Even after subtracting that entire change from the adverse 100 mas comparison, the 2022–25 increases remain positive in both instruments. The shorter 2023–25 MIRI comparison fails this extreme test. There are too few independent visits to estimate a tail probability.

**How far can we trust the location?** MIRI uses the 2022 F444W mosaic for the two earlier visits and a 2025 mosaic for the last. The demonstrated 2022 camera defect is in F150W. Switching to the Hubble F657N reference moves MIRI by 101–190 mas. That particular choice still gives 1.98× growth from 2022. At 200 mas with opposing flux scales, even **no increase in this small arc** is allowed (0.84–15.00× and 0.76–10.96× for the long comparisons). In a 1.30″ sky circle with no alignment beyond the archive coordinates, NIRSpec gives 26.87 → 60.38 and MIRI 51.47 → 117.20. The corresponding aligned circles give 26.74 → 60.09 and 52.17 → 117.38. The wide-field brightening survives.

## Iron or silicon? A retrospective test

An excited iron ion can release its energy in two different ways (G). If fast iron produced the extra light at 1.644 µm, we should see it brighten in the **same velocity channels** at 1.257 µm. Silicon travelling with that gas would put the peak about 350 km/s farther to the right. Both models can adjust their brightness, but neither can move the peak.

| Change in the southwest | Extra 1.257 µm light | Biggest absolute control change | Fraction of the added 1.644 µm profile left over, iron vs silicon |
|---|---:|---:|---:|
| 2022–25, medium resolution | +27.98 | 3.10 | **5.4%** vs 52.6% |
| 2024–25, high resolution | +19.22 | 1.36 | **5.0%** vs 63.0% |

These percentages compare shapes. They do not measure chemical abundances. Keeping the earlier ratio of the two lines predicts 39.38 and 39.02 in 2025. We measured 38.54 and 39.03 using the same extraction. The 1.257 µm feature grew 2.87× since 2022 (2.80× using symmetric continuum bands). At the speeds where hydrogen could mimic it, a second hydrogen line changed by only +0.21 and +0.06. Webb also measured 2.63× growth in [Ar II] at 6.985 µm.

**Probable** that iron dominates the increase in this arc. Silicon with a different speed distribution could mimic the match. The comparison reuses the same visits, with different wavelengths and a different order of background subtraction. [Extraction, dust alternative and tests that failed](JOURNAL.md#testing-the-element-identification).

## Could an already bright patch have moved into view?

A patch coasting since 1987 would be about **9% farther from the center** in 2025 than in 2022. We traced the edges of our measuring window back to the 2022 maps and counted the light that would arrive if each parcel stayed just as bright. This retrospective test uses the same spectra. Panel D compares that prediction with the measurements.

| Fast feature | 2025 arc if expansion alone | Measured 2025 arc | All directions, center to 1.30″, 2022 → 2025 | Gas velocity from the added light¹ |
|---|---:|---:|---:|---:|
| NIRSpec G140M | 13.56 | 38.59 | 26.06 → 58.80 (2.26×) | +2,272 km/s |
| MIRI | 24.01 | 53.61 | 49.40 → 109.10 (2.21×) | +2,247 km/s |

¹ Fluxes use the units above. The velocity is the centroid of the **difference spectrum** in the original arc. It locates the increase in velocity space. Shifting the apertures by 0.10″ can erase the much smaller change in the centroid of the entire fast component, so we infer no acceleration.

**What remains open.** Simple outward expansion at constant light falls well short. A change in dust obscuration, a change in the gas itself or material crossing the larger boundary could still change what reaches us. The 1.644 µm blend can include [Si I]. Both the 1.257 µm profile and the 5.340 µm [Fe II] line associate the extra light with iron-bearing ejecta. More mass, a specific shock speed or a unique heating mechanism would require a radiative model.

## External Handoff

1. Josefin Larsson and the KTH SN 1987A group could compare the fixed red wing with their full ejecta maps.
2. Patrick Kavanagh and the MIRI team could repeat Table 9 with the identical 2025 southern aperture.
3. The JWST GO 7806 investigators could check the two 2025 gratings and individual dither spectra.
4. Measure [Fe II] 1.534, 1.600 and 5.340 µm with a common spatial response to separate excitation from emitting volume.
5. If independent reductions recover steady wide-aperture flux or find a calibration drift of this size, revisit the brightening claim.
