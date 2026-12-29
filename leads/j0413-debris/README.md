# J0413+0721 · Probable warm debris around a white dwarf

**Observing lead · Tier 2.** One more night of spectroscopy could tell us whether the calcium emission persists.

A white dwarf about **690 light-years away** has more infrared light than its hot surface can explain. [Madurga Favieres et al. (2024), Table 3](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/A%2BA/688/A168) already catalogued the WISE excess. **SPHEREx independently confirms the excess** in a roughly 1–5 µm spectrum. The glow is consistent with dust at about **1,100 K**.

**Probable (single-night) Ca II emission** is the more fragile link. Calcium absorbs blue light in the star’s atmosphere. At three redder calcium wavelengths we see extra light above the surrounding spectrum. The total line area is only 3.1 times its uncertainty. Both 15-minute Sloan exposures share one night and reduction, a suspect pixel inflates one peak, and an active-galaxy candidate on the same plate scored even higher.

**Why it matters.** If the extra light comes from orbiting gas and dust, the same planetary debris could supply the metals now visible in the dead star. [Manser et al.](https://arxiv.org/abs/2002.01936) estimated detectable gaseous disks in only about 0.067% of white dwarfs in their sample. Linking these signals here would give observers a rare system in which to test how that material reaches the star. Priority for the combination is provisional. There is no evidence of a planet breaking up in real time.

**Could the gas and dust share one disk?** A nearly face-on disk looks bright enough, but then the measured gas speeds would put its inner edge inside the star. In the 14,000 K helium example, the gas clears the star above about **16°** from face-on and reaches the dust above about **27°**. A tilt near **30°** works. At **60°** the projected dust area is too small (χ² rises from 1.06 to 31 for the three older infrared bands, where lower is better). This is a possible geometry. Optical colours allow roughly 12,000–19,500 K as interstellar reddening changes, and a hotter star can support a steeper tilt.

![Absorption near calcium K and magnesium, single-night line profiles with the suspect pixel marked, the infrared rise and registered bands, a stationary blend test and the effect of disk tilt.](debris.png)

## What the evidence supports

- **Established** · Infrared excess. SPHEREx sees more than twice as much light at 4.64 µm as at 1.77 µm. Even the three red bands with registration stars in every image reproduce the older prediction.
- **Probable (single-night)** · Ca II emission on 1 November 2024. Both exposures retain a positive signal after excluding the suspect interval. SPHEREx cannot verify these lines.
- **Probable** · Warm debris around a metal-polluted, helium-rich white dwarf (DBZ). Helium and calcium absorption are strong. A trough near magnesium is less secure, and hydrogen may affect the atmospheric fit.
- **Suggestive** · A rotating gas ring. Magnetic splitting can mimic much of the line shape.
- **Inconclusive** · Magnetic field strength, ongoing accretion, changes in the glow and the actual disk tilt.

## Prior work and physical parameters

WD J041326.55+072109.27, also indexed with a .26 ending. Gaia DR3 3297624010960666624, SDSS 76299650. ICRS at J2016.0 is 63.36047639°, +7.35240537°.

| Earlier measurement or classification | This analysis |
|---|---|
| [Gentile Fusillo et al. (2021)](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/MNRAS/508/3877) hydrogen solution, 19,510 K and 0.75 solar masses | Kept as a hot alternative. Refitting gravity and extinction at that temperature gives 0.67 solar masses. |
| [Vincent et al. (2024)](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/A%2BA/682/A5) helium classification, 12,370 K, log g 7.814, 0.483 solar masses | Multiple He I lines plus hydrogen and metals. An optical helium grid gives 14,000 K and 0.53 solar masses. A mixed-atmosphere fit is still needed. |
| [Madurga Favieres et al.](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/A%2BA/688/A168) W1/W2 16.03/15.18 mag versus predicted 18.42/18.45 | AllWISE 16.02/15.12 versus 18.37/18.39 for our helium fit. SPHEREx measures 141 ± 16 and 161 ± 24 µJy near 3.55 and 4.64 µm. The WISE reductions overlap. |
| [Gavras et al.](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/A%2BA/674/A22) constant, [SDSS-V](https://www.sdss.org/dr20/) automated CV label | No ≥0.5 mag brightening in 910 clean ZTF measurements on 499 nights. The candidate calcium emission totals 20.6 ± 6.6 Å. |
| [Gaia](https://gea.esac.esa.int/archive/) DR3 parallax 4.754 ± 0.178 mas, RUWE 1.007, multiple peaks 1%, variability `NOT_AVAILABLE` | DR4 gives 4.703 ± 0.113 mas, RUWE 1.005, multiple peaks 0%, `NON_VARIABLE`. The updated fits use DR4 parallax. Both releases share observations. The live TAP retry returned 503, so the comparison uses the archived rows. |

| Quantity | Estimate and limitation |
|---|---|
| Distance and luminosity | Inverting the DR4 parallax gives 213 pc (208–218) or 694 light-years (677–711), statistical errors only. Subtracting the tentative −0.060 mas bias gives 685 light-years. G = 18.26, absolute G = 11.62 before extinction. |
| Star | Four optical solutions span 12,370–19,510 K, 0.48–0.67 solar masses and 0.012–0.015 solar radii. This range illustrates model choice. |
| Warm component | Median colour temperatures 1,120–1,140 K. Central 90% intervals span approximately 830–1,560 K with a 20% flux floor. Equivalent emitting radius 0.36–0.37 solar radii from the older bands, about 0.41 including SPHEREx. Apparent luminosity about 1–4% of the star's, assuming isotropic radiation. |
| Possible dust location | At the fitted colour temperature, 0.21–0.33 solar radii for an opaque flat surface, 0.88–1.86 for isolated black grains. Emitting area and orbital radius are different quantities. |
| Gas if Keplerian | Projected outer and inner speeds 415 (342–488) and 750 (674–814) km/s, central 68% under the ring prior. For 0.54 solar masses, radii 0.60 and 0.18 solar radii times sin² i. Periods 105 and 18 min times sin³ i. Omitting the suspect region gives 434 and 768 km/s. Radii and periods scale with mass. No orbit was timed. |

## Methods and error budget

**Selection.** A scorer given spectra without identities searched 16,754 SDSS-V stars selected by Gaia identity, white dwarf likelihood, temperature proxy, signal-to-noise and spectral quality. Of 16,666 usable spectra, 17 triggered. J0413 ranked **13th** and [J2307−0002 (PR #22)](https://github.com/EricHe98/astronomy-research/pull/22) **6th** in that same search. J0413 stood out for unusually strong calcium absorption. Benchmark identities were known to the investigator. Recovery was 5/5 historical systems and 3/6 current systems. None of 198 usable controls triggered, but displaced wavelength searches produced up to 14 alerts. [The journal](JOURNAL.md) gives all misses and the reasons for follow-up. Scores after selection cannot be read as discovery probabilities.

**Optical spectrum.** Fit a quadratic continuum to the native BOSS spectrum. Integrate the excess within ±730 km/s of each vacuum line centre. The equivalent widths (areas divided by the nearby continuum) are 5.3 ± 1.7, 7.8 ± 1.8 and 7.5 ± 2.2 Å. The shared continuum makes the errors correlated. Propagating the measured signal, sideband scatter and a 2% allowance per line gives 3.78 Å statistical uncertainty on the sum. Add the largest change under continuum alternatives, 5.39 Å, in quadrature for **20.6 ± 6.6 Å**. The two 900 s exposures give 21.2 ± 8.5 and 19.8 ± 5.6 Å.

**How much depends on one pixel?** At 8554.60 Å (+357 km/s), the second exposure reaches 3.03 times the continuum versus 1.33 in the first. The pixel borders detector rejections. Omitting it lowers panel B’s +300 km/s bin from 1.42 to 1.25 and the fixed profile score from 6.96 to **6.53**, with all three lines still positive. The remaining area is 19.07 ± 4.09 Å (statistical only). These scores measure agreement with a chosen shape under a no-line noise model. They differ from the total-area significance. Panel B also reserves a hydrogen window when fitting the continuum.

With just the three calcium windows the score is 7.60. None of 119 usable sky fibres scored that high, but one of 355 other usable fibres did. Fibre 102, an active-galaxy candidate, scored **15.11**. Replacing the entire suspect interval with the first exposure gives 20.6 ± 6.6 Å. Nine emission-free helium-atmosphere models give less than 0.01 Å spurious area. Their coarse sampling tests only broad continuum curvature.

Local absorption widths are 3.08 ± 0.33 Å for Ca K and 1.59 ± 0.37 Å near Mg II 4482, allowing for sideband choices. A Gaussian of width σ = 2.29 Å fits Ca K better than a broadened unresolved line of σ = 1.35 Å by Δχ² = 37. This disfavors a single narrow interstellar cloud. Blends with helium and circumstellar absorption require higher resolution. [Koester's helium models, Table 6](https://arxiv.org/pdf/0903.1499#page=5) give calcium settling times of roughly 0.5–1.1 million years at 14,000–12,000 K. Metals can outlast feeding.

**Independent infrared test.** Fit [Montréal atmospheres](https://www.astro.umontreal.ca/~bergeron/CoolingModels/) to Pan-STARRS grizy and Gaia DR3 G/BP/RP with a DR4 parallax constraint (bias magnitude added in quadrature), 0.045 mag floors and E(B−V) from 0 to 0.24. At 2.2, 3.4 and 4.6 µm the reference star contributes about 29, 14 and 8 µJy. UKIDSS and AllWISE leave 60 ± 11, 107 ± 14 and 146 ± 20 µJy. Fit a single-temperature continuum to these older measurements. The forecast was qualitative before extraction. The numerical comparisons are retrospective.

Extract the star and neighbours together in all 382 [SPHEREx](https://irsa.ipac.caltech.edu/spherex-archive-documentation/spherex-data-access/) images. Of these, 369 pass coverage and mask checks. Use the largest error from formal noise, residuals, blank sky or leaving out each sky pass, then include the effect of changing the image profile or neighbours. Propagate the older temperature and emitting-area uncertainty through the five bands beyond 2.45 µm. SPHEREx measures **1.04 times the prediction** (68% range 0.90–1.20, 95% range 0.77–1.38). Allowing 20% systematic errors in the older fluxes widens the 95% range to 0.69–1.56.

**Where pointing matters.** All 61 images near 4.64 µm and 8 of 60 near 4.05 µm rely on the delivered pointing alone. Omit both bands. The remaining **65 registered images** at 2.66–3.55 µm give **1.02 ± 0.12** times the original fixed warm prediction. Across three bands χ² falls from 69.85 for the star alone to 0.44 with that prediction, or 0.40 after fitting the scale. This narrower error holds the older template fixed.

**Could the apparent excess come from comparing different dates?** We paired 64 exposures where [two SPHEREx detectors watched the same sky at once](https://irsa.ipac.caltech.edu/onlinehelp/spherex/spherex/overview.html) and both had registration stars. At 2.66 and 0.93 µm our stellar models predict about 18–20 units of infrared light per 100 units at the shorter wavelength. Allowing **40 per 100** across the paired bands still leaves **74 µJy** of extra light on average (4 µJy formal error). Lower every red measurement by 20% and raise every blue one by 20% and the excess remains **38–40 µJy in each pass**. This excludes an overall brightness fluctuation at fixed stellar colour as the explanation, while leaving the source of the extra light open.

**Location.** WISE and SPHEREx both have roughly 6″ angular resolution, so the same unresolved neighbour could affect both. Compare the moving star to one stationary source diluted by starlight in UKIDSS K, W1, W2 and SPHEREx. Include cross-band WISE scatter, separate control stars and a SPHEREx pass jackknife. The five-channel red position lies 0.02″ west and 0.05″ north of the moving star. The last pass alone lies **0.69″ north**, persisting without detector 6. Larger systematic errors weaken the case for shared motion.

**Earlier light and activity.** Gaia’s dispersed red spectra recover only 4 of 21 known systems above a local three-error threshold. A Sloan-strength feature here would be about half a noise scale given the field scatter. Gaia does not reproduce the weak 641-second ZTF signal at the same frequency. Of 582 NEOWISE images spanning 2014–24, 562 yield usable measurements. Neither infrared band shows a secure change. A short eROSITA observation in 2020 recorded zero soft X-ray counts (95% upper limit 0.032 counts/s). None of these tests excludes a quiet or intermittent interacting binary.

## What could overturn this reading?

Smaller χ² means a closer match within each row. The rows reuse observations. The two-parameter warm fit has more freedom than a typical companion at the star’s distance. The [journal](JOURNAL.md) and [evidence](evidence.json) give the model assumptions and prior sensitivity.

| Test | χ² for first explanation | χ² for alternative | What limits it |
|---|---|---|---|
| Three older bands, warm continuum vs typical L2 dwarf | 1.15 | 56.97 | With 20% flux floors the comparison becomes 0.38 vs 15.45 (typical L0). These examples omit intrinsic dwarf scatter. |
| Infrared positions, shared motion vs one fixed blend | 2.79 | 13.41 | Larger floors give 0.71 vs 6.11. More dilution as well gives 0.71 vs 4.45. |
| Three bins near methane, smooth spectrum vs 1,100 K T dwarf | 0.38 | 4.53 | Each shape gets a free scale. The depression at 3.3 µm is 15 ± 25 µJy. These data cannot cleanly distinguish methane absorption. |

**The gas interpretation is sensitive to which wavelengths are included.** Omitting the isolated hydrogen line near the calcium triplet nearly erases the ring’s advantage over hydrogen emission. Omitting the suspect interval instead strengthens the ring relative to magnetic splitting. Neither change supplies another independent spectrum.

**Geometry with SPHEREx included (panel F).** At 30° around the 14,000 K star the eight-band fit gives χ² = 3.39. The dusty inner edge at 0.127 solar radii barely overlaps the gas at 0.045–0.148. At 60° χ² rises to 51.16, but the 19,510 K alternative gives 1.51. This assumes a flat opaque disk, a dust temperature ceiling of 1,800 K and the median gas speeds. Gas and dust need not share a plane.

**What would decide it?** Take one independent spectrum covering both Ca II K (3933.7 Å in air) and the 8500–8665 Å triplet region, with enough wavelength coverage for both wings and adjacent continuum. Split the integration and move the target on the detector. A recurring broad, double-peaked triplet at the stellar wavelengths would disfavor a bad pixel. Matching magnetic splitting in absorption would weaken the gas-ring explanation. A sensitive non-detection would leave a transient or an artifact possible. A single repeat cannot prove Keplerian rotation.

[Reproduction and data credits](REPRODUCE.md) · [Selection and limitations](JOURNAL.md) · [Machine-readable measurements](evidence.json)

## External Handoff

For the maintainer only. No contact has been made.<br>
The University of Warwick white dwarf group could assess the gas profile and abundances.<br>
The Montréal White Dwarf Database team could review the helium and metal classification.<br>
Supply Gaia 3297624010960666624, Sloan field 103932 and the suspect interval in exposures 375520–21.<br>
Request a repeat spectrum covering Ca II K and the red calcium triplet on a different night and detector.
