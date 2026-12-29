# Patroclus and Menoetius · Probable that the smaller asteroid carries about two-fifths of the mass

NASA’s Lucy spacecraft will visit two asteroids that circle each other every 4.28 days. Hubble can see them separately. Most ground telescopes see one moving dot. **That dot hardly wobbles.** This tells us something about the interiors of two worlds roughly 100 km across.

Menoetius supplies about **44% of the visible light**. If it carried only **22% of the mass**, as assumed in a published orbit, the light would sit well away from the balance point. Each time the asteroids traded places, the dot would swing to the other side. Gaia and nine ground observatories both see far less motion than that. Even comparing just **217 pairs of nearby nights**, we measure 0.4 ± 2.1% of the change in separation, against a predicted 22.4%.

**Probable** — Menoetius carries roughly two-fifths of the mass. The simple ground estimates span 40–42% at Hubble’s light split. Allowing 40–49% of the light and two working error scales gives roughly **32–51%**. That range illustrates sensitivity. It has no assigned confidence level. **Inconclusive** — whether the densities are identical or there is a small residual wobble. The biggest uncertainty is how well four resolved Hubble visits describe other viewing angles and filters. Gaia partly separates the pair on wide scans.

**What this adds.** The volume arithmetic was already flagged publicly, and [Liu et al.](https://doi.org/10.5194/epsc2026-207) already studied this pair with Gaia. Their accessible abstract gives no numerical split. **Priority unresolved.** Here a signed prediction from space is tested on 993 ground site-nights, including 529 after the reference orbit’s data cutoff. Changing the split from 22% to 43.8% shifts the predicted location of each asteroid by about 150 km for a fixed balance point. That matters for interpreting occultations and individual densities. This comparison makes no claim about Lucy’s current navigation solution.

![Hubble shows the two asteroids exchanging sides. Gaia and ground observations cluster near the shallow prediction for a 44% companion, far from the steep 22% prediction. Peak-fitting changes the inferred share.](balance.png)

*The Hubble images share one brightness scale. Time runs left to right. In B and C the same smooth orbit terms have been removed from the data and each prediction, so plotted separations can exceed the original selection interval. A milliarcsecond (mas) is 1/1,000 of an arcsecond. B shows median visits with scaled within-visit median absolute deviations. C shows east only, with weighted means in separation bins and the larger of formal or year-block errors. The fit includes both coordinates and all off-scale data. D compares overlapping analyses, with uncertainties from position measurements only. The two reference values in D assume 44.4% light.*

## Prior measurements and physical stakes

| Source | Earlier information | Comparison here |
|---|---|---|
| [Buie et al. 2015](https://doi.org/10.1088/0004-6256/149/3/113) and [IOTA discussion](https://iotaoccultations.groups.io/g/main/topic/ukoccultations_occultation/121327240) | Occultation volume-equivalent diameters 113 and 104 km. The discussion explicitly gave 44% under equal density. | 104³/(113³ + 104³) = 0.4381. We test it with motion, without fixing the fit to equal density. |
| [Grundy et al. 2018](https://arxiv.org/abs/1903.03729), Tables 1–2 | Separation scale 688.5 ± 4.7 km, circular period 4.282680 ± 0.000063 d. Two resolved Hubble vectors (+143.4, −6.2), (−113.8, −49.8) mas. | Same 2017 images give (+143.3, −6.6), (−114.6, −48.3). Their orbit gives a ground coefficient of +0.0262. |
| [Brozović et al. 2024](https://doi.org/10.3847/1538-3881/ad1f6e) and [Horizons](https://ssd.jpl.nasa.gov/horizons/) satellite solution | 4.282753 ± 0.000023 d, total mass (1.424 ± 0.018) × 10¹⁸ kg. Assumed ~22% for Menoetius. Horizons body 120000617 has GM fraction 0.220231. | Keep the total mass and test the allocation. Ground coefficient +0.0268 with their relative track. |
| [Wong & Brown 2019](https://arxiv.org/abs/1904.06379) and [Wong et al. 2025](https://arxiv.org/abs/2512.16714) | Little color change in a 2018 mutual event. Later spectra show possible rotational variation, slopes 2.51 vs 8.13% per 100 nm. | Resolved visit medians span 44–47% across three Hubble filters. No assumption of identical surface colors is required. |
| [Liu, Hestroffer, Desmars & David 2026](https://meetingorganizer.copernicus.org/EPSC2026/EPSC2026-207.html) | Gaia plus other observations of seven systems, including this one, for component masses. | A numerical comparison needs their results. The terrestrial measurements and test below are separately replayable. |

| Conditional model | Patroclus mass | Menoetius mass | Bulk densities P / M | Change in each position from 22% model |
|---|---:|---:|---:|---:|
| Horizons split | 1.110 | 0.314 | 1.47 / 0.53 | — |
| Equal density | 0.800 | 0.624 | 1.06 / 1.06 | 150 km |
| Ground, reference light and RMS weights | 0.830 | 0.594 | 1.10 / 1.01 | 136 km |

Masses in 10¹⁸ kg, densities in g/cm³. The rows translate assumptions into physical quantities. For separation *a*, changing the fraction by Δ*b* shifts both individual coordinates by *a*Δ*b* while leaving their relative separation unchanged. The 32–51% stress range corresponds to roughly (0.46–0.73) × 10¹⁸ kg for Menoetius at fixed total mass. Densities depend cubically on uncertain dimensions. [Lucy’s science goals](https://doi.org/10.3847/PSJ/abf840) include separating the individual masses. Establishing whether the two bodies have very different porosities will require better shapes as well.

## How the test works

Let **x** point from Patroclus to Menoetius. The balance point is *b*x from Patroclus, the light centre *l*x. An unresolved telescope therefore measures **(*l* − *b*)x** about the smooth solar orbit. Compare +0.22377 and +0.00593 at *l* = 0.444. No search for a period, phase or preferred site enters that comparison. We infer a light-minus-mass coefficient first. Interpreting it as a mass demands the separate light measurement.

**Light.** Of [96 Hubble WFC3 images](frames.csv), 12 saturated, 34 more lacked two peaks and 14 more had fitted separations below three pixels. We found peaks before using any predicted direction, fitted two common-shape Moffat profiles and used the relative orbit to identify the bodies. The 24 qualifying F555W frames yield visit shares 0.444, 0.440, 0.466 and 0.444. The other 12 qualifying frames cover F438W and F814W. All 160 simulated pairs passed separation and light tolerances. Fitting a circular profile gives 0.446. Measuring the outer halves of the two images gives 0.442–0.477 in F555W. Shared images check extraction, not sky variability.

**Gaia DR4.** Of 261 CCD positions in 42 transits, 176 meet the image-quality cuts. Of 29 transits with ≥3 such CCDs, 26 have predicted absolute along-scan separation ≤80 mas. Include orbit-fit rejections. Use equal-weight transit medians and remove six solar-orbit tangent columns from both axes. Noise-only tests on 33 comparator objects gave coefficient scatter 0.0042, formal scatter 0.0076 on the target and a larger 0.0160 deleting each of 14 one-day groups. The free linear slope is +0.0045 ± 0.0160. A known benchmark, Orcus–Vanth, returns 0.134 mass share against [0.137 ± 0.013 from ALMA](https://arxiv.org/abs/2307.04848) after registering its phase to Hubble. The literal phase fit failed. See the [calibration record](JOURNAL.md).

**Ground.** We compare 4,055 [Minor Planet Center measurements](positions.csv.gz) from nine sites with topocentric, light-time-corrected JPL #82 system positions. Form site-night medians of residuals and of the component **difference**. Keep ≥5 nights per site segment separated by gaps over 90 days. Fit offset and drift per coordinate per segment to 993 site-nights in 43 segments, with the same projection for each prediction. Use each site’s RMS scatter for weights and repeat with median absolute deviation (MAD) and equal weights. The annual, site and segment jackknives reach 0.021 across RMS and MAD analyses. Ground images are independent of Gaia’s target transits. Some reference stars use Gaia catalogues and some early measurements can enter the smooth JPL orbit. Results survive removing either overlap separately.

| Test | Fitted light minus mass | Cost for zero | For 43.8% | For 22.0% |
|---|---:|---:|---:|---:|
| Gaia, primary 26 | +0.0045 ± 0.0160 | 50.96 | 50.13 | 2,264.77 |
| Ground, RMS weights | +0.0268 ± 0.021 | 1,814.0 | 1,811.9 | 2,092.1 |
| Ground, MAD weights | +0.0423 ± 0.021 | 3,300.6 | 3,295.6 | 3,631.9 |

Gaia cost is summed squared residual in mas². Ground cost divides each squared residual by its site variance, estimated on the same data. Compare **within** a row. The ground zero cost is set by the weighting procedure. The difference of squared slope errors, scaled by the conservative block errors, favors the equal-density reference by 188 and 87, above the planned thresholds of 9 and 4. Those numbers are screening statistics, not calibrated χ² probabilities. In joint injections with a common uncertain light split and empirical block noise, neither side won falsely in both instruments in 16,384 trials per truth per response. With the narrowest response, 5,509 low-mass trials were undecided. The simulation cannot test a systematic outside its inputs.

## What could overturn this?

1. **Menoetius could contribute much less light at the relevant phases.** The low-mass model needs an effective share of ~25% on the ground. In a linear check using nightly means, even allowing *any* light split for 685 exposures at projected separations below 330 km and 40–49% elsewhere leaves a predicted coefficient ≥0.166 versus 0.020 measured. To match the central value by moving the light around on the surfaces alone would require coherent shifts of up to ~79 km, larger than their nominal radii. This geometric check assumes a linear detector response. It is not a statistical exclusion.
2. **The detector can favor the brighter peak.** This is visible in Gaia. Including all 29 transits shifts the linear mass fit from 0.440 to 0.518 and ruins the fit. With a 55 mas Gaussian peak response it gives 0.399. At 45 mas width and 40% light even the primary sample prefers 22% over 43.8%, though both fit poorly. Profiling a common width and light fraction gives squared residuals 225 versus 37 mas² in favor of 43.8%. The ground comparison carries the physical distinction. Its 0.8″ seeing stress changes the slope by 0.005.
3. **A wrong reference or survey bias could hide the wobble.** The coefficient is +0.027 after 2021, +0.041 excluding ATLAS and +0.036 on older reference grids. One small site, D29, favors a larger slope, driven by five nights in 2013–14. Even letting the 2018 circular orbit take any phase leaves the 22% prediction at least 166 ground cost units worse than zero at 40% light. The 217 short pairs use the same ground archive with a different way of removing drift.

[Full selection, failures and injection counts](JOURNAL.md) · [Offline verification and archive rebuild](REPRODUCE.md)

## External Handoff

1. The Lucy science team at Southwest Research Institute could compare the two mass allocations against resolved navigation images.
2. Marina Brozović’s JPL orbit team could refit the component states with the split free and an independent heliocentric orbit.
3. Ziyu Liu and colleagues at Observatoire de Paris could compare their Gaia result and image-response treatment.
4. The Lucy occultation team and IOTA could test individual sky tracks on chords withheld from the orbit fit.
5. A persistent light share near 44% and mass share near 40% would support similar interiors. Much lower light at other aspects would reopen the low-mass case.
