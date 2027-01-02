# J0952−3827: A Candidate 12.73-Minute Orbital Period White Dwarf Eclipsing Binary

Eric He, Independent Researcher.

**[Preprint on Zenodo (10.5281/zenodo.25894598)](https://doi.org/10.5281/zenodo.25894598)** · [Original software archive: 10.5281/zenodo.25560838](https://doi.org/10.5281/zenodo.25560838)

## Abstract

We believe J0952−3827 may be a strong candidate for a detached white dwarf binary. J0952-3827 loses about 40% of its light for roughly 17 seconds every 6.36 minutes. Using Gaia DR4 observations alone, we measured an eclipse interval of 381.86 seconds, shortening by approximately 0.23 milliseconds per year. Extrapolating this model backwards successfully predicted eclipses in archival observations taken at La Silla in 2010.

At an implied orbital period of 12.73 minutes, J0952-3827 would be just 1.5 seconds shorter than the confirmed binary white dwarf system J0651+2844 (Brown et al, 2011); if we measure the masses of all stars in these two binaries, we could separate tidal interactions from relativistic effects in understanding the shrinking orbital period.

We first identified the dips using Gaia DR4’s individual 4.42-second detector readings, and cross-referenced with 80 photographs taken at La Silla in 2010, in which the eight faintest photos fell in the ten eclipse periods predicted by DR4 data. DECam images also support periodic dips. As a result, we can confidently rule out instrumentation artifacts and a steady eclipse interval.

Quiet accretion and magnetic variability remain possible, although eROSITA disfavors bright accretion. Fast southern photometry and spectroscopy in early 2027 could distinguish these explanations.

## Introduction

White dwarfs ("WD") are the dense remains of Sun-like stars. Each one packs roughly half the Sun's mass into a ball about the size of Earth. When two WDs orbit each other in minutes, they form a "compact binary system" that emits strong gravitational waves which are of scientific interest.

A well-known example of a compact binary WD system is SDSS J0651+2844, discovered by Brown et al. (2011) with a 12.75-minute orbital period. It also has orbital decay, detected by Hermes et al. (2012), and whose orbit-period derivative is estimated to be **(−9.20 ± 0.06) × 10⁻¹² s/s** by Brown, Parmar & Kilic (2026) from 15 years of spectroscopy data. Other ultracompact eclipsing systems and searches are described by Burdge et al. (2019, 2020) and Burdge & Householder (2026).

Compact binary systems are hard to find because the eclipses last under a minute, faster than the period of most survey telescope exposures. Our primary dataset, Gaia DR4, scans a patch of sky using nine astrometric detectors in sequence. Each detector measures over a period of 4.42 seconds, and the standard DR4 data averages over the readings of all nine detectors. Thus, a fast eclipse may be smudged out in the averaged DR4 data but recoverable from the individual detector readings.

J0952−3827 is a faint southern white dwarf candidate at G = 20.01. In this paper, we propose it as a candidate for a compact binary WD system. We found no entry for J0952-3827 in compact-binary catalogs; the SIMBAD database identified it as a white dwarf candidate, but did not record its period. 

## Data and Analysis

Using individual sensor readings from Gaia DR4, we discovered that J0952-3827 periodically experienced a "dip" where it loses about 40% of its light. Between dips the light is nearly flat, and the luminosity drops across dips are similar (Figures 1 and 2). Gaia's DR4 dataset recorded 129 flybys between Jul 26, 2014 and Jan 12, 2020; one flyby carried rejection flags across all nine detectors, giving us in total **1,082 readings from 128 visits** **and 14 image-supported dips**.
![Figure 1 — Four real unbinned Gaia DR4 passes](figures/fig1_gaia_passes.png)
*Figure 1. Four examples of J0952 dips in Gaia's DR4 dataset. Each point is one 4.42 s detector reading, and the blue curve is the **estimated eclipse brightness profile**.*

![Figure 2 — 40 s visit average vs 4.42 s per-CCD folded eclipse](figures/fig2_visit_vs_ccd.png)

*Figure 2. Individual 4.42 s readings resolve the dip. Averaging over a visit smears it out.*

From this data, we had to estimate the correct interval between dips.
1. The first thing we ruled out was a steady interval. This was done by testing every possible whole-number count between Gaia's first and last dip for all constant periods between 2 minutes and 3 hours, giving us 1,289,953 possibilities in total. No steady period landed within 15 seconds of all 14 Gaia dips, presenting strong evidence that the eclipse interval is changing over time.
2. Allowing for a constant rate of change in the interval, the best fit to the 1,082 individual Gaia DR4 brightness measurements was an interval of 381.858977 ± 0.000010 seconds, shrinking by 0.233 ± 0.012 milliseconds per year. This was derived using SciPy’s trust-region reflective nonlinear least-squares solver, minimizing the uncertainty-weighted discrepancy between observed brightnesses and a Gaussian eclipse model integrated over each 4.42-second exposure. The resulting model predicts the 14 observed Gaia eclipse midpoints with a weighted RMS timing error of just 1.48 seconds, compared with 22.87 seconds for the best-fitting steady interval using the same cycle counts.
We adopt this Gaia-only brightness fit as our primary estimate throughout this paper. Appendix C examines how sensitive these results are to the fitting method.
### Validating Gaia DR4 estimates against other telescopes
To make sure this wasn't a measurement artifact, we cross-referenced with 80 photos taken of the same patch of sky by the La Silla telescope in 2010, 4 years before the earliest Gaia DR4 observations. Based on our Gaia model, we predicted 10 of the 80 exposures to have been taken during a dip. 

The eight faintest measurements of J0952 all fell in those ten exposures (Figure 3). We applied the same Gaia prediction to 193 similarly faint stars in the field. None showed as strong a standardized response as J0952.

![Figure 3 — All eight faintest La Silla measurements fall in the ten exposures selected by Gaia. The deepest dips bracket the predicted eclipse midpoint. J0952 scores 3.90 against a maximum of 2.08 among 193 comparison stars.](figures/fig3_rats_2010.png)

*Figure 3. (A) All 80 La Silla RATS/WFI measurements, expressed as percentages of their median. Teal bands mark exposures with more than 8% predicted dimming, selected before we measured J0952’s brightness. We examined the brightness ranks afterward. (B) Zero marks the nearest Gaia-only eclipse prediction. Averaging the roughly 40% eclipse over a 29.92 s exposure limits the predicted dimming to about 23% (solid blue). The dashed teal curve also averages over the shared timing uncertainty (25.6 s at 1σ). Both curves set uneclipsed light to 100% and retain the Gaia timing and depth. (C) For each star, we divided the fitted scale of the timing-averaged dimming by its adopted uncertainty. This comparison applies only to this field.*

Gaia measured a brightness drop of approximately 40%, but each La Silla exposure lasted nearly 30 seconds, substantially longer than the 17-second eclipse width at half depth. Even an exposure centered on an eclipse includes brighter light on either side of the minimum, reducing the maximum predicted drop to 22.9%. The two deepest La Silla measurements both showed a 23.2% drop (±2.5 percentage points per exposure). One exposure was centered 4.0 seconds before its predicted eclipse midpoint and the other 3.0 seconds after.

Remarkably, extrapolating our Gaia-only model backwards by nearly seven years from its reference epoch predicted the timing of the La Silla eclipse sequence to within 1.5 seconds, well within the observational timing uncertainty (Figure 4).

![Figure 4 — The independent 2010 La Silla epoch arrived 1.5 seconds earlier than the Gaia-only prediction, within its ±25.6-second uncertainty.](figures/fig4_timing.png)

*Figure 4. Observed minus calculated eclipse times (O−C) relative to a constant interval fixed at the 2017 reference epoch. We fitted the decreasing interval (blue) to 1,082 Gaia brightness measurements alone and the constant interval (dashed) to the 14 Gaia midpoints (circles) at their assigned cycle counts. Both weighted RMS errors use only those midpoints. White bars show measurement uncertainties. The independent La Silla epoch (diamond) arrived 1.5 s early. The shaded band shows the Gaia-only prediction uncertainty (±25.6 s at 1σ in 2010).*

Having completed this independent test, we incorporated the La Silla observations into a separate timing fit, extending our observational baseline to 9.3 years. The resulting eclipse interval shortened by 0.234 milliseconds per year, in close agreement with the original Gaia-only estimate of 0.233 milliseconds per year.

We also cross-referenced with the following other datasets:
1. 31 DECam photos from February 2017 to May 2026 were also analyzed. The 40–90 second DECam exposures dilute the brief dips. A fully covered dip removes the equivalent of about 7.14 seconds of light, so the maximum drop ranges from about 8% in a 90-second exposure to 18% in a 40-second exposure. Two DECam exposures support the expected drops, with a third seeing a larger-than-expected drop, but due to the faintness of the effect we have not cited this as strong corroborating evidence.
2. The sky mapper, a separate Gaia detector, also saw the predicted signal, however, the blue and red photometry failed because one flagged blue reading was nine times the median, skewing the data.
3. TESS observed the field too, but its 200-second exposures dilute the expected luminosity dip to a few percent, and its pixels can't isolate the star, making it insufficient for evaluating the candidate.

## Interpretation

The leading explanation is a detached white dwarf binary with an orbital period of 12.73 minutes, shrinking by 0.47 milliseconds per year. If they take turns blocking each other, that would explain the 6.36-minute dips in luminosity we see in the data.

We tested whether such a pair could also explain the observed brightness and colour of J0952−3827 at the distance estimated by Gaia. Using white dwarf atmosphere models, we found that two stars with surface temperatures of approximately 16,000 K could reproduce both the optical and ultraviolet measurements while contributing comparable amounts of visible light (Table E1). These models illustrate a physically plausible configuration, although the individual stellar masses and temperatures remain unconfirmed.

The short duration of the eclipses is also consistent with white dwarfs. For example, two white dwarfs of approximately 0.51 solar masses each, separated by 126,000 km, would pass each other at a relative speed of approximately 1,035 km/s. A central eclipse would last about 37 seconds from first to last contact. The observed 17-second duration measures only the width of the eclipse at half its maximum depth, making the two measurements compatible.
![Figure 5 — Two possible orbital periods give the same spacing between deep dips.](figures/fig5_orbits_12_vs_6.svg)

*Figure 5. Both models produce deep dips about 6.36 minutes apart. In the longer orbit, stars A and B take turns eclipsing each other. In the shorter orbit, the hot star also hides its faint companion halfway between deep dips, producing a shallow secondary eclipse. The curves are schematic.*
## Alternative Explanations
### Could the orbital period instead be 6.36 minutes?
An alternative explanation is that J0952−3827 consists of one hot, bright white dwarf and a much cooler, fainter companion. When the cooler star passes in front of the hotter star, we would observe a deep eclipse. When the hotter star passes in front of the cooler star, the corresponding loss of light might be too small for Gaia to detect (Figure 5). In this configuration, each observed dip represents a complete orbit.

The challenge for this interpretation is explaining why the orbital period appears to be shrinking so slowly. For the 6.36-minute binary illustrated in Table E1, gravitational radiation alone would shorten the orbital period by approximately 1.20 milliseconds per year, five times the observed rate.

A third star could account for this discrepancy. If the inner binary were itself orbiting a more distant companion, its changing distance from Earth would alter the time taken for its light to reach us. Over a limited observation period, this effect could make the binary's orbital decay appear slower than it actually is.

We constructed one such configuration involving a third white dwarf on a roughly 22-year orbit. This model reproduces the Gaia, La Silla and DECam observations nearly as well as the proposed 12.73-minute binary (Figure 6). The existing observations therefore cannot conclusively distinguish between these two explanations.
![Figure 6 — The long-orbit example predicts 20% more shortening than observed. In the short-orbit example a third star can mask faster decay.](figures/fig6_binary_vs_triple.svg)
*Figure 6. Two explanations for the observed timing drift. The masses in Table E1 come from illustrative photometric models. The predicted rates refer to the interval between deep dips. In the triple, the changing distance to the inner pair alters the arrival times of its light.*
### Could another star be responsible for the dips?

Two unrelated stars sufficiently close together on the sky can appear as a single object in a telescope. If one of them is an eclipsing binary, its eclipses could mistakenly be attributed to the other star.

Gaia allows us to test this possibility because it measures both the brightness and apparent position of a star. When two unresolved stars contribute to an image, its apparent position depends on their relative brightness. As one star fades, the centre of the image should shift towards the other.

We examined 1,017 Gaia position measurements for such a shift during the predicted eclipses. We found that the source of the missing light was consistent with the normal position of J0952−3827, with an uncertainty of approximately three milliarcseconds in each direction. This strongly disfavours contamination by a neighbouring eclipsing system, although an extremely close alignment remains possible.

### Could the dips be caused by a rotating white dwarf?

A rapidly rotating magnetic white dwarf could produce periodic changes in brightness as different regions of its surface rotate into view. If the star were accumulating gas from a companion, the infalling material could also cause it to rotate progressively faster, potentially explaining the shortening interval between dips.

Such systems often emit X-rays as the infalling gas heats up. We therefore examined observations of J0952−3827 from the eROSITA X-ray telescope. During 111 seconds of exposure, eROSITA detected no X-ray photons from the source.

If gas from a disk drives the entire spin-up and 1% of the available gravitational power reaches us in soft X-rays, the example in Appendix E predicts tens of counts. The non-detection disfavors that combination of assumptions. Weak or heavily absorbed accretion remains possible. Spectroscopy could reveal emission lines from hot gas.

Other explanations, including ordinary stellar pulsations and rotating dark spots, have difficulty reproducing the combination of deep, sharply defined dips and nearly constant brightness between them.

## Discussion

### A possible orbital twin of J0651+2844

If both stars in J0952−3827 eclipse each other, they complete an orbit just **1.49 seconds faster** than the stars in J0651+2844. The two orbital periods would differ by less than 0.2%, yet the period of J0952−3827 would appear to shorten **61% faster**.

| Quantity | J0651+2844 | J0952−3827 (two eclipses per orbit) |
| --- | ---: | ---: |
| Orbital period | 765.207 s | 763.718 s |
| Apparent orbital period derivative (10⁻¹² s/s) | −9.20 ± 0.06 | −14.79 ± 0.74 |
| Annual shortening of the orbital period | 0.290 ± 0.002 ms | 0.467 ± 0.023 ms |

For J0651 we use the orbital period measured by Hermes et al. (2012) and the period derivative measured by Brown, Parmar & Kilic (2026). For J0952 we double the dip interval and its derivative from the Gaia-only fit (Table 2).

How much of the difference can the stellar masses explain? For a circular orbit, the rate at which gravitational radiation shortens the period depends on the orbital period and a combination of the two stellar masses called the *chirp mass*. At equal chirp masses, the small difference in orbital period would make J0952's period shorten only 0.3% faster. A larger chirp mass for J0952 could account for the entire observed difference.

If gravitational radiation drives all of J0952's apparent orbital decay, we infer a chirp mass of **0.442 ± 0.013 M☉**. Two equal masses would then be 0.508 ± 0.015 M☉ each. Other mass combinations give the same chirp mass. Under the same assumptions, treating the stars as point masses gives a merger time of about 610,000 years. Mass transfer could change the evolution of the system before then.

Because we inferred the chirp mass from the timing data, we need independent mass measurements to test the prediction. With those measurements for both binaries, we could calculate how fast each orbit should shrink from gravitational radiation alone. Tides can also draw energy from the orbit as they spin up the stars and heat their interiors (Piro 2011). Once we account for changes in light-travel time, any excess decay could help constrain how strongly tides affect the two systems at nearly the same orbital period.

### A potential gravitational-wave source

The proposed 12.73-minute orbit would produce gravitational waves predominantly at 2.62 mHz, close to J0651's 2.61 mHz and within a sensitive part of the Laser Interferometer Space Antenna (LISA) band (Robson et al. 2019, Kupfer et al. 2024).

![Figure 7 — J0952 would emit near the gravitational-wave frequency of J0651 under the 12.73-minute binary interpretation. The chart compares both systems and ZTF J1539 with projected LISA sensitivity.](figures/fig7_lisa.png)

*Figure 7. Estimated gravitational-wave strains for J0952, J0651 and ZTF J1539 compared with the projected four-year LISA sensitivity. Under the 12.73-minute binary interpretation, J0952 would emit at 2.62 mHz, close to J0651’s 2.61 mHz.*

A LISA detection would give us another way to estimate the chirp mass by combining the gravitational-wave amplitude with the distance from Gaia and the inclination from the eclipses. The predicted amplitude in Figure 7 remains uncertain. Gaia's parallax has a 20% relative uncertainty, the mass estimate assumes that gravitational radiation drives all the decay, and a nearly edge-on binary produces a weaker signal at Earth than the same binary viewed face-on.

### Finding eclipses shorter than a Gaia visit

A single Gaia visit spans about 40 seconds, more than twice the width of a J0952 dip at half depth. Averaging a visit dilutes the signal that the individual 4.42-second readings reveal (Figure 2). This makes the individual readings worth searching for other short eclipses. Even under the broader selection criteria, the search recovered the correct period for only 13% of the simulated signals (Appendix A), so the number of candidates we found tells us little about how common such binaries are.

## Conclusion and Future Observations

J0952−3827 loses about 40% of its light for roughly 17 seconds every 381.86 seconds. Gaia alone shows that the interval shortens by 0.233 ± 0.012 milliseconds per year. Extrapolating that fit back to 2010 placed the La Silla eclipse sequence within about 1.5 seconds of its observed timing, extending the observational baseline to 9.3 years.

The central question is whether we see two eclipses per orbit or one. Our leading explanation is a detached pair of similarly bright white dwarfs orbiting every 12.73 minutes. A 6.36-minute binary with a faint companion and a more distant third star can also reproduce the timings.

### High-speed photometry

An hour of observations at a cadence of a few seconds would capture nine or ten dips. Repeated differences in depth, duration or colour between alternating dips would support the 12.73-minute orbit. If the two stars are very similar, their eclipses could still look alike.

For scheduling observations, we combined the 14 Gaia midpoints with the 2010 La Silla epoch. This narrows the 95% prediction interval for January 15, 2027 from ±81 seconds to ±25 seconds. The specific third-body model in Figure 6 predicts a dip **125 seconds later** that day. The gap falls to 60 seconds on February 15 and nearly vanishes on March 15 (Figure 8, Table 3). Observations in January could therefore test this particular third-body model even if the dips look identical.

![Figure 8a — Wide DSS2 field and April 2023 DECam zoom](figures/fig8a_decam_wide.png)

![Figure 8b — Third-body forecast relative to the updated Gaia and La Silla prediction. The offset falls from 125 seconds in January 2027 to less than a second in March.](figures/fig8b_2027_ephemeris.svg)

*Figure 8. The upper panel locates J0952−3827 in the DSS2 and DECam images. The lower panel compares the third-body model with the updated prediction in Table 3. Positive offsets indicate later arrival. Appendix F gives the original Gaia-only reference times and the constant-period comparison.*

### Time-resolved spectroscopy

The examples in Table E1 predict orbital speeds of several hundred kilometres per second. Tracking the Doppler shifts of the same star's spectral lines over several cycles could establish whether its radial velocity repeats every 382 or 764 seconds. Emission lines could also reveal accreting gas.

If we can measure the velocities of both stars, combining them with the orbital inclination from the eclipse profiles would give us individual masses independent of the timing drift. Those measurements would let us test whether the masses alone explain why J0952's apparent orbital decay is so much faster than J0651's.

### Table 1. Datasets

| Dataset | Coverage | What it settled |
| --- | --- | --- |
| Gaia DR4 per-CCD | 1,082 readings in 128 usable visits out of 129 flybys | Discovery and clock |
| La Silla RATS/WFI | 80 exposures, 24 Mar 2010 | Independent timing test |
| DECam | 31 usable images, 2017–2026, including 29 through 2023 | Support for the dips and a later brightness comparison |
| Gaia astrometry | 1,017 positions | Which star fades |
| GALEX / eROSITA | 109 s UV / 111 s X-ray | Hot source; no X-rays |

### Table 2. Gaia-derived eclipse parameters and inferred physical properties
The reference epoch, eclipse interval and its derivative are obtained from the Gaia-only brightness fit. The La Silla observations were excluded from this fit and reserved for validation.

| Quantity | Value |
| --- | --- |
| Position | 09h52m54.26s −38°27′06.6″ (ICRS) |
| G, BP−RP, parallax | 20.01, −0.077, 1.302 ± 0.257 mas |
| Dip interval | 381.858977 ± 0.000010 s |
| Reference epoch | BJD TDB 2457800.497339 ± 0.000011 |
| Interval derivative | (−7.40 ± 0.37) × 10⁻¹² s/s |
| Depths | 40.5% and 38.1%; ~17 s at half depth |
| RATS fixed test | 1.42 ± 0.36; 0/193 controls as high |
| DECam catalogue | 0.95 ± 0.19 of prediction (23 exposures) |
| GALEX FUV | 19.99 ± 0.41 mag |
| eROSITA | 0 counts; flux limit 7.4 × 10⁻¹⁴ erg s⁻¹ cm⁻² |
| Inferred orbital period¹ | 763.717955 ± 0.000020 s |
| Apparent orbital period derivative¹ | (−14.79 ± 0.74) × 10⁻¹² s/s |
| Inferred chirp mass² | 0.442 ± 0.013 M☉ |
| Component masses if equal² | 0.508 ± 0.015 M☉ each |

¹ Assumes two eclipses per orbit. We calculated both orbital quantities before rounding the Gaia fit values.

² Additionally assumes a circular orbit and attributes all of the apparent decay to gravitational radiation. The uncertainties reflect the timing fit. Table E1 gives separate examples based on the photometry.

<a id="a-test-with-a-fast-camera"></a>
### Table 3. Observing windows at Cerro Tololo
We recommend using the updated Gaia + La Silla model to schedule observations. The uncertainties below represent 95% prediction intervals. Positive offsets indicate that the third-body model predicts a later eclipse. Appendix F provides the original Gaia-only predictions and additional timing details.

| UTC date    | Predicted eclipse (UTC) | 95% uncertainty | Third-body model offset |
| ----------- | ----------------------- | --------------: | ----------------------: |
| 2027 Jan 15 | 05:01:58.9              |           ±25 s |                  +125 s |
| 2027 Feb 15 | 04:01:50.6              |           ±26 s |                   +60 s |
| 2027 Mar 15 | 01:58:09.6              |           ±26 s |                    ~0 s |
| 2028 Feb 15 | 04:01:54.2              |           ±31 s |                   −30 s |

## Acknowledgments

We thank the Gaia and DPAC teams, the RATS observers and ESO La Silla, NOIRLab, GALEX and the eROSITA consortium.

This work was conducted independently in a personal capacity and does not represent the views or work of the author's employer.

AI coding agents and large language models assisted with archival data analysis, independent review, and manuscript drafting; the author takes full responsibility for all results, code, and text.

## References

- Barclay, T., Ramsay, G., Hakala, P., et al. (2011). Stellar variability on time-scales of minutes: results from the first 5 yr of the Rapid Temporal Survey. *Monthly Notices of the Royal Astronomical Society*, **413**, 2696–2708. [doi:10.1111/j.1365-2966.2011.18345.x](https://doi.org/10.1111/j.1365-2966.2011.18345.x)
- Bohlin, R. C., Savage, B. D., & Drake, J. F. (1978). A survey of interstellar H I from L-alpha absorption measurements. II. *The Astrophysical Journal*, **224**, 132. [doi:10.1086/156357](https://doi.org/10.1086/156357)
- Brown, W. R., Kilic, M., Hermes, J. J., et al. (2011). A 12 Minute Orbital Period Detached White Dwarf Eclipsing Binary. *The Astrophysical Journal Letters*, **737**, L23. [doi:10.1088/2041-8205/737/1/L23](https://doi.org/10.1088/2041-8205/737/1/L23)
- Brown, W. R., Parmar, S., & Kilic, M. (2026). SPEC. I. Spectroscopic PEriod Change of J0651+2844, a Method for LISA Binaries. *arXiv* preprint, revised for *The Astrophysical Journal*. [arXiv:2612.25616](https://arxiv.org/abs/2612.25616)
- Burdge, K. B., Coughlin, M. W., Fuller, J., et al. (2019). General relativistic orbital decay in a seven-minute-orbital-period eclipsing binary system. *Nature*, **571**, 528–531. [doi:10.1038/s41586-019-1403-0](https://doi.org/10.1038/s41586-019-1403-0)
- Burdge, K. B., Prince, T. A., Fuller, J., et al. (2020). A Systematic Search of Zwicky Transient Facility Data for Ultracompact Binary LISA-detectable Gravitational-wave Sources. *The Astrophysical Journal*, **905**, 32. [doi:10.3847/1538-4357/abc261](https://doi.org/10.3847/1538-4357/abc261)
- Burdge, K. B., & Householder, A. (2026). An Accreting 36 Minute White Dwarf–Hot Subdwarf Binary Discovered in a Periodicity Search of 1.64 Billion Gaia Photometric Time Series. *arXiv* preprint, submitted to *The Open Journal of Astrophysics*. [arXiv:2612.20959](https://arxiv.org/abs/2612.20959)
- Devine, P. P. (2026, December 6). Closing Gaia DR4 Compact-Star Variability Blind Spots (4.86 s to 66 Months): Episodic-Dipping White Dwarfs, Ultra-Short-Period Variables, and a Stratified TESS 20-Second Giant-Planet Limit. *Zenodo*, preprint. [doi:10.5281/zenodo.24904919](https://doi.org/10.5281/zenodo.24904919) · [Data release](https://doi.org/10.5281/zenodo.24903799)
- Gentile Fusillo, N. P., Tremblay, P.-E., Gänsicke, B. T., et al. (2019). A Gaia Data Release 2 catalogue of white dwarfs and a comparison with SDSS. *Monthly Notices of the Royal Astronomical Society*, **482**, 4570–4591. [doi:10.1093/mnras/sty3016](https://doi.org/10.1093/mnras/sty3016)
- Gentile Fusillo, N. P., Tremblay, P.-E., Cukanovaite, E., et al. (2021). A catalogue of white dwarfs in Gaia EDR3. *Monthly Notices of the Royal Astronomical Society*, **508**, 3877–3896. [doi:10.1093/mnras/stab2672](https://doi.org/10.1093/mnras/stab2672)
- Hermes, J. J., Kilic, M., Brown, W. R., et al. (2012). Rapid Orbital Decay in the 12.75-minute Binary White Dwarf J0651+2844. *The Astrophysical Journal Letters*, **757**, L21. [doi:10.1088/2041-8205/757/2/L21](https://doi.org/10.1088/2041-8205/757/2/L21)
- Kupfer, T., Korol, V., Littenberg, T. B., et al. (2024). LISA Galactic Binaries with Astrometry from Gaia DR3. *The Astrophysical Journal*, **963**, 100. [doi:10.3847/1538-4357/ad2068](https://doi.org/10.3847/1538-4357/ad2068)
- Piro, A. L. (2011). Tidal Interactions in Merging White Dwarf Binaries. [arXiv:1108.3110](https://arxiv.org/abs/1108.3110)
- Robson, T., Cornish, N. J., & Liu, C. (2019). The construction and use of LISA sensitivity curves. *Classical and Quantum Gravity*, **36**, 105011. [doi:10.1088/1361-6382/ab1101](https://doi.org/10.1088/1361-6382/ab1101)

<a id="prior-work-and-identification"></a>

## Appendix A. Prior Work, Catalog Audit, and Quasar Exclusion

**Search sensitivity.** The timing solver received no published period, although the eight benchmark identities and morphologies were known at that stage. Only ZTF J0722−1839 cleared the strict eight-dip threshold. Under the broader eight-visit rule, the solver recovered the correct clock in 89 of 672 injected systems (13%). This selection favors binaries that Gaia repeatedly caught in eclipse and cannot measure Galactic occurrence rates.

### Table A1. Prior identifications and searches

| Source | Reported | Bearing |
| --- | --- | --- |
| Gentile Fusillo et al. 2019 (DR2) | P_WD = 0.801; 27,300 ± 8,400 K; 0.54 ± 0.46 M☉ | First white dwarf identification |
| Gentile Fusillo et al. 2021 (EDR3) | P_WD = 0.976; 14,380 ± 3,685 K; 0.28 ± 0.19 M☉ | Single-star fit; no period |
| ESO RATS 084.D-0054(A) | Field B6, 2010 March 24, 80 White exposures | No linked publication found |
| GALEX J095254.2−382705 | 19.97 ± 0.32 catalog; 19.99 ± 0.41 aperture | Hot source; both periods fit |
| Gaia DR3 I/356/qsocand | z = 2.68, flag 10 | GALEX would sample 365–485 Å rest-frame, below the 912 Å Lyman edge |
| Gaia DR4 variability | Class score 0.947; 115.38 min sinusoid | Absent from eclipsing and short-timescale tables |
| ZTF J0722−1839 benchmark | Recovered 711.27445 s | Half of 1,422.548655 s, no period supplied |
| J0651 (Hermes et al. 2012, Brown et al. 2026) | 765.206543 s in the early timing study. Orbital derivative (−9.20 ± 0.06) × 10⁻¹² s/s from 15 years of velocities | Compare with twice J0952’s dip derivative only for the two-eclipse model |
| Burdge & Householder (2026) | arXiv:2612.20959, 1.64 billion time series | J0952 absent from the 88 unequal-minima sources in Table 6 |

**Priority check, 26 December 2026 UTC.** We checked Philip P. Devine’s [6 December preprint](https://doi.org/10.5281/zenodo.24904919) ([version 24904920](https://zenodo.org/records/24904920)). We searched the nine-page PDF, LaTeX source and bibliography for `5432156408416880256`, `J0952−3827` with minus-sign variants and the coordinate stem `095254`, and inspected both figures. We also searched all 48 CSV tables in the [companion release](https://doi.org/10.5281/zenodo.24903799) for the Gaia ID and name. We found no mention of the target.

The positional check covered only the compact-binary and white dwarf transit/dipper tables. In those tables, no listed position lay within 10″ of (148.226079°, −38.451840°). The nearest of 32 compact-binary positions was 30.19° away. The nearest of 56 transit and dipper positions was 19.13° away. Nine additional named binary controls lacked coordinates.

SIMBAD lists the two Gentile Fusillo references. Neither reports this clock. **Priority remains provisional** because unpublished or unindexed analyses could overlap.

## Appendix B. Datasets
We used five archival datasets (Table 1).

**Gaia DR4** facilitated the discovery. We screened 3,179 southern variable white dwarf candidates for repeated sharp losses inside visits, then checked the original detector windows. Only J0952 had at least eight qualifying dips. Gaia also supplied calibrated positions, which later let us ask which star was actually fading.

**La Silla** was our main independent check. The RApid Temporal Survey (RATS) took 80 unfiltered exposures of this field on one night in March 2010, hoping to catch exactly this kind of system. Barclay et al. (2011) describe the earlier survey runs.

**DECam** supplied 31 usable images from February 2017 to May 2026, including two comparison exposures in 2026. The long integrations support the dips but provide limited leverage on the change in their spacing.

**GALEX** measured the ultraviolet light of J0952, providing strong evidence that J0952 is a hot nearby star, not a distant quasar as an automated Gaia DR3 flag had posited.

**eROSITA** looked for X-rays and found none, disfavoring an X-ray-bright accreting binary.

## Appendix C. Gaia Sampling, Timing Uncertainty and the La Silla Test

### Why did Gaia catch only 14 dips in 1,082 measurements?

Gaia took those readings in **128 usable visits**, usually eight or nine 4.42-second readings in a row. One dip could dim several of them. Nine readings cover about 40 seconds of the 381.86-second cycle. With random start times, that gives a full visit a **10.5% chance** of catching a dip’s midpoint (40 ÷ 381.86). That works out to about 13.4 visits out of 128, close to the 14 dips seen in the images. The actual spacing and gaps matter. A partial dip can pass the checks while a poorly sampled midpoint can fail.

How many *readings* fell within 10 seconds of a fitted midpoint? Uniform sampling suggests 1,082 × 20/381.86 ≈ 56.7. The [five central four-second bins](evidence.json) contain **62 readings across 18 visits**, of which 14 passed the image checks. We fitted the clock to these same Gaia data, so this rough comparison gives neither independent confirmation nor a false-alarm probability.

### Table C1. Dip-interval derivative error budget

| Source | Effect (10⁻¹² s/s) |
| --- | --- |
| Local fit curvature | 0.12 |
| Omit each of 56 groups | 0.17 |
| Omit each of 12 half-years | 0.36 |
| Shape or free depths | −7.40 to −7.35 |
| Zero flags / ESA errors | −7.36 / −7.40 |
| Adopted | 0.37 |

To test whether our results depended on fitting the full brightness profile, we separately fitted a quadratic relationship between eclipse number and the measured midpoints of the 14 Gaia eclipses, retaining the cycle counts determined from the primary fit.

This yielded an eclipse interval of 381.8589765 seconds and an interval derivative of −7.35 × 10⁻¹² s/s, compared with 381.8589774 seconds and −7.40 × 10⁻¹² s/s from the primary brightness fit. The two interval estimates differ by less than one microsecond.

### Table C2. Comparison of eclipse timing models

|Model|Observations fitted|Interval derivative (10⁻¹² s/s)|Weighted timing RMS|Purpose|
|---|---|--:|--:|---|
|Gaia brightness fit|1,082 readings|−7.40|1.48 s|Primary estimate|
|Gaia quadratic timing fit|14 eclipse midpoints|−7.35|1.46 s|Robustness check|
|Gaia linear timing fit|14 eclipse midpoints|0 (fixed)|22.87 s|Constant-period comparison|
|Gaia + La Silla quadratic timing fit|15 epochs|−7.41|1.47 s|Updated observing predictions|

The first three RMS values are evaluated against the same 14 Gaia eclipse midpoints. The final value includes the additional La Silla epoch, assuming a 5-second absolute timing uncertainty and a 2-second extraction uncertainty for that observation. All midpoint fits retain the cycle counts assigned by the primary model. The Gaia-only fits use the same underlying observations and therefore do not constitute independent detections.

The weighted RMS timing residuals were 1.46 seconds for the quadratic midpoint fit and 1.48 seconds for the primary brightness fit, compared with 22.87 seconds for a constant-period fit. The close agreement indicates that our results are insensitive to the choice between these two fitting methods.

### Table C3. RATS twice-log predictive likelihoods

| Family | Reference | 15 s jitter |
| --- | --- | --- |
| Changing 381.86 s | 293.98 | 292.76 |
| Nearby steady | 258.81 | 262.65 |
| Changing 1,146 s | 84.22 | 84.16 |
| Steady 1,154 s | −28.12 | +3.98 |

The changing clock leads by Δ = 35.17 without jitter and Δ = 30.11 with it. La Silla difference imaging puts the missing light 0.09″ from the star. Gaia DR4 EPOCH_ASTROMETRY gives −0.56 ± 3.05 mas east and −3.21 ± 3.27 mas north, about 0.003″ in total, which leaves only blends closer than roughly 11 mas.

## Appendix D. DECam Photometry and the April 2023 Exposure

### Table D1. DECam amplitudes and scores

| Subset | Result |
| --- | --- |
| NSC 23 frames | 0.95 ± 0.19; 43/32,768 random night shifts as good |
| Without 15-frame 2018 night | 0.795 ± 0.319 (2.49σ) |
| 31 InstCal frames | 1.13 ± 0.23; without 2018, 1.25 ± 0.62 (2.00σ) |
| Raw counts | 1.05 ± 0.17 |
| Equal-footing scores | 55.68 changing vs. 51.34 steady; without 2018, 8.73 vs. 7.80 |

The calibrated-image fit includes observations on 29 April and 1 May 2026. The latter supplies a red comparison for the April 2023 observation. Frame 1194211 lasted 90 s in r band. The star gave 88% of the earlier red average, against 94% for the changing clock, 101% for the steady clock and 93% for the 1,146 s alternative. One dip of the measured shape contains 7.14 s of missing light, so it can remove at most 7.9% of a 90 s exposure. A dip plus the 4.4% offset seen across three similarly blue comparison stars can explain the apparent depth, though the reference levels differ.

## Appendix E. White Dwarf Models, Orbital Decay and X-Ray Limits

### Table E1. Illustrative double white dwarf configurations consistent with the observed photometry
The following configurations illustrate how two white dwarfs could reproduce the observed brightness, colours and eclipse depths of J0952−3827. The masses and temperatures are model-derived examples, rather than independently measured stellar properties. The observed eclipse interval derivative was excluded when fitting these configurations, allowing us to compare their predicted orbital evolution with our observations.

| Quantity                                                       | 12.73 min         | 6.36 min         |
| -------------------------------------------------------------- | ----------------- | ---------------- |
| Masses                                                         | 0.54 + 0.59 M☉    | 0.36 + 0.56 M☉   |
| Temperatures                                                   | 16,200 / 15,800 K | 16,400 / 5,400 K |
| Visible light                                                  | 54% / 46%         | 98% / 2%         |
| Peak speeds                                                    | 559 / 514 km/s    | 765 / 492 km/s   |
| Far-UV magnitude                                               | 20.06             | 20.05            |
| Predicted eclipse interval change from gravitational radiation | −0.28 ms/yr       | −1.20 ms/yr      |
| Observed eclipse interval change                               | −0.233 ms/yr      | −0.233 ms/yr     |
| Predicted / observed shrinkage                                 | 1.20×             | 5.15×            |
The illustrative 12.73-minute configuration in Table E1 predicts an eclipse interval shortening of approximately 0.28 milliseconds per year from gravitational radiation alone, about 20% faster than observed. Although this configuration reproduces the photometric observations, its component masses would therefore need refinement to reproduce the observed orbital evolution under this assumption.

### How strongly does eROSITA constrain accretion?

We estimated the disk torque needed to explain the entire timing drift as spin-up of a magnetic white dwarf. For a mass of 0.6 solar masses, a radius of 8,658 km and a moment of inertia of 0.20 MR², we assumed that the gas transfers its Keplerian angular momentum at the corotation radius. One dip per rotation requires an inflow of 1.24 × 10⁻⁹ solar masses per year. Two dips per rotation require 4.93 × 10⁻¹⁰ solar masses per year.

If 1% of the available gravitational power (GMṀ/R) reaches us in the 0.2–2.3 keV band, the archive conversion predicts 92 and 36 counts, respectively, in 111 seconds. At 0.1%, these estimates fall to 9.2 and 3.6 counts. We observed zero, giving a one-sided 99.87% upper limit of 6.65 source counts for a fixed background and a flat prior on nonnegative source intensity.

The conversion assumes a power law with photon index 2 and a hydrogen column of 3 × 10²⁰ cm⁻². For comparison, applying the mean relation of Bohlin et al. (1978) to E(B−V) = 0.15–0.21 gives roughly (9–12) × 10²⁰ cm⁻². The star may lie in front of some of this dust. Absorption can hide a substantial fraction of the soft emission, so the count limit alone cannot exclude accretion.

## Appendix F. Observing Windows and Competing Timing Predictions
We provide two sets of eclipse predictions. The original Gaia-only model was established before examining the La Silla photometry and is retained for reproducibility. The updated Gaia + La Silla model incorporates the additional 2010 observation to improve predictions for future observers.

The updated model uses a weighted quadratic fit to the 14 Gaia eclipse midpoints and the single La Silla timing epoch. We adopt a 5-second absolute timing uncertainty for La Silla, combined in quadrature with a 2-second extraction uncertainty.

### Table F1. CTIO observer windows

| Date        | Gaia-only UTC / BJD_TDB   | Gaia-only 1σ / 95% | Gaia + La Silla UTC / BJD_TDB | Gaia + La Silla 1σ / 95% | Constant-period model vs Gaia-only | Third-body model vs Gaia-only |
| ----------- | ------------------------- | ------------------ | ----------------------------- | ------------------------ | ---------------------------------- | ----------------------------- |
| 2027 Jan 15 | 05:02:01 / 2461420.712781 | ±41 / ±81 s        | 05:01:58.9 / 2461420.712750   | 12.6 s / ±25 s           | −21 s                              | +122 s                        |
| 2027 Feb 15 | 04:01:53 / 2461451.672339 | ±42 / ±82 s        | 04:01:50.6 / 2461451.672308   | 12.8 s / ±26 s           | −7 s                               | +57 s                         |
| 2027 Mar 15 | 01:58:12 / 2461479.586767 | ±42 / ±84 s        | 01:58:09.6 / 2461479.586735   | 13.0 s / ±26 s           | +6 s                               | −2 s                          |
| 2028 Feb 15 | 04:01:57 / 2461816.672376 | ±51 / ±101 s       | 04:01:54.2 / 2461816.672339   | 15.4 s / ±31 s           | +175 s                             | −33 s                         |

The joint February 2027 timing uncertainty (1σ) becomes 9.1 s with a 1 s La Silla clock allowance and 19.6 s with 15 s. January best separates the triple; the steady rival separates more clearly in 2028. Record neighbouring cycles in either case. The repository holds [prediction.json](prediction.json) for the frozen clock, [evidence.json](evidence.json) for figure data and tests, [JOURNAL.md](JOURNAL.md) for the research record, [REPRODUCE.md](REPRODUCE.md) for replay instructions and [eclipses.png](eclipses.png) for the summary figure.

## External Handoff

- The maintainer could share the timing table and finding coordinates with the Sheffield–Warwick ULTRACAM team for the NTT at La Silla.
- Ask for at least one hour of simultaneous multicolour exposures lasting 1–3 s each, with independently verified timestamps.
- Cover both January predictions and adjacent dips. Compare alternating depths, colours and arrival times.
- The MIT Burdge group could test the orbit with phase-resolved spectra covering both candidate periods.
- Share the measured velocities and times with Thomas Kupfer’s LISA verification-binary group before interpreting the drift as orbital decay.
