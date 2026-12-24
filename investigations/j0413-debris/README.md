# J0413+0721 · Probable warm debris around a white dwarf

A white dwarf about **690 light-years away** offers clues to what can happen to planetary material after a star dies. Calcium absorbs blue light in the star’s spectrum. Gas adds light at three other calcium wavelengths. A space telescope also sees an extra infrared glow consistent with dust at about **1,100 K**.

The glow is the strongest evidence. The star by itself should look fainter at longer infrared wavelengths. Instead, SPHEREx measured more than twice as much light at 4.64 micrometres as at 1.77. The rise agrees with a prediction based on older measurements from other telescopes. The glow also appears to move across the sky with the star, although the last of three sky passes gave a discrepant position.

**What changed.** [Madurga Favieres et al. (2024), Table 3](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/A%2BA/688/A168) already flagged excess infrared light. The potential advance is linking that excess to calcium in emission and absorption, then testing the glow’s colour and motion independently. Priority for that combination is provisional. [Manser et al.](https://arxiv.org/abs/2002.01936) estimated detectable gaseous disks in only about 0.067% of white dwarfs in their sample. J0413 is a target for testing whether the same material supplies dust, gas and metals in a dead star.

**The gas was seen on just one night.** A suspicious pixel made one peak look taller. Both exposures still show emission when we omit the affected region. How strongly the line shapes favour orbiting gas over magnetic splitting depends on which pixels we trust. Earlier Gaia spectra were too coarse to settle it. There is no evidence here of a planet being torn apart in real time.

![Calcium and magnesium absorption, separate and stacked emission lines, the infrared prediction and measurements, a stationary blend test and the effect of disk tilt.](debris.png)

## What the evidence supports

- **Established** · Broad emission at the calcium triplet wavelengths on 1 November 2024 and an infrared excess measured with separate instruments. SPHEREx independently tests the continuum. It cannot confirm Sloan's line profile.
- **Probable** · Warm debris associated with a metal-polluted white dwarf. Strong helium and calcium absorption and a trough consistent with magnesium support this reading. The parent body's composition is unknown.
- **Suggestive** · A rotating gas ring.
- **Inconclusive** · Magnetic splitting, current accretion, changes in the infrared glow and the disk inclination.

## Prior work and physical parameters

WD J041326.55+072109.27, also indexed with a .26 ending. Gaia DR3 3297624010960666624, SDSS 76299650. ICRS at J2016.0 is 63.36047639°, +7.35240537°.

| Earlier measurement or classification | This analysis |
|---|---|
| [Gentile Fusillo et al. (2021)](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/MNRAS/508/3877) hydrogen solution, 19,510 K and 0.75 solar masses | Kept as a hot alternative. Refitting gravity and extinction at that temperature gives 0.67 solar masses. |
| [Vincent et al. (2024)](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/A%2BA/682/A5) helium classification, 12,370 K, log g 7.814, 0.483 solar masses | Multiple He I lines plus hydrogen and metals. An optical helium grid gives 14,000 K and 0.53 solar masses. A mixed-atmosphere fit is still needed. |
| [Madurga Favieres et al.](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/A%2BA/688/A168) W1/W2 16.03/15.18 mag versus predicted 18.42/18.45 | AllWISE 16.02/15.12 versus 18.37/18.39 for our helium fit. SPHEREx measures 141 ± 16 and 161 ± 24 µJy near 3.55 and 4.64 µm. The WISE reductions overlap. |
| [Gavras et al.](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/A%2BA/674/A22) constant, [SDSS-V](https://www.sdss.org/dr20/) automated CV label | No ≥0.5 mag brightening in 910 clean ZTF measurements on 499 nights. The calcium emission totals 20.6 ± 6.4 Å. |
| [Gaia](https://gea.esac.esa.int/archive/) DR3 parallax 4.754 ± 0.178 mas, implying 686 light-years | DR4 gives 4.703 ± 0.113 mas and flags the source as non-variable. The releases share observations. The DR4 parallax replaces DR3 in the updated fits. |

| Quantity | Estimate and limitation |
|---|---|
| Distance and luminosity | Inverting the DR4 parallax gives 213 pc (208–218) or 694 light-years (677–711), statistical errors only. Subtracting the tentative −0.060 mas bias gives 685 light-years. G = 18.26, absolute G = 11.62 before extinction. |
| Star | Four optical solutions span 12,370–19,510 K, 0.48–0.67 solar masses and 0.012–0.015 solar radii. This range illustrates model choice. |
| Warm component | Median colour temperatures 1,120–1,140 K. Central 90% intervals span approximately 830–1,560 K with a 20% flux floor. Equivalent emitting radius 0.36–0.37 solar radii from the older bands, about 0.41 including SPHEREx. Apparent luminosity about 1–4% of the star's, assuming isotropic radiation. |
| Possible dust location | At the fitted colour temperature, 0.21–0.33 solar radii for an opaque flat surface, 0.88–1.86 for isolated black grains. Emitting area and orbital radius are different quantities. |
| Gas if Keplerian | Projected outer and inner speeds 410 (342–480) and 760 (690–817) km/s, central 68% under the ring prior. For the original 0.54 solar mass example, radii 0.61 and 0.18 solar radii times sin² i. Periods 109 and 17 min times sin³ i. Omitting the suspect region shifts the speeds to 434 and 773 km/s. Both size and period scale with mass. No orbital period was timed. |

## Methods and error budget

**Selection.** A scorer given spectra without identities searched 16,754 SDSS-V stars selected by Gaia identity, white dwarf likelihood, temperature proxy, signal-to-noise and spectral quality. Of 16,666 usable spectra, 17 triggered. J0413 ranked 13th, with unusually strong calcium absorption. Benchmark identities were known to the investigator. Recovery was 5/5 historical systems and 3/6 current systems. None of 198 usable controls triggered, but displaced wavelength searches produced up to 14 alerts. [The journal](JOURNAL.md) gives all misses and the reasons for follow-up. Scores after selection cannot be read as discovery probabilities.

**Optical spectrum.** Fit the native daily BOSS spectrum with a quadratic continuum and integrate within ±730 km/s of three vacuum line centres. Include measured sideband scatter, correlated continuum error and a 2% allowance per line. The equivalent widths (the area of each line divided by the nearby continuum) are 5.3, 7.8 and 7.5 Å. Add the largest change from varying the continuum, 5.4 Å, in quadrature with 3.5 Å statistical error. The two 900 s integrations give 21.2 ± 8.2 and 19.8 ± 5.4 Å. They share the night and reduction. No usable blank sky fibre out of 119 scored as highly. One of 355 usable other fibres did. Its bright lines match a redshifted galaxy.

**The suspect peak in panel E.** Near 8554.6 Å the second exposure reaches 3.03 times its continuum, versus 1.33 in the first. It borders rejected detector samples. Removing 8543–8557.6 Å leaves a positive line score of 6.82 noise scales overall and 4.85 and 4.91 separately. Replacing that region with the first exposure gives 20.6 ± 6.4 Å again. The reported total is stable. Treat the detailed shape with caution.

Local absorption widths are 3.08 ± 0.33 Å for Ca K and 1.59 ± 0.37 Å near Mg II 4482, allowing for sideband choices. A Gaussian of width σ = 2.29 Å fits Ca K better than a broadened unresolved line of σ = 1.35 Å by Δχ² = 37. This disfavors a single narrow interstellar cloud. Blends with helium and circumstellar absorption require higher resolution. [Koester's helium models, Table 6](https://arxiv.org/pdf/0903.1499#page=5) give calcium settling times of roughly 0.5–1.1 million years at 14,000–12,000 K. Metals can outlast feeding.

**Independent infrared test.** Fit [Montréal atmospheres](https://www.astro.umontreal.ca/~bergeron/CoolingModels/) to Pan-STARRS grizy and Gaia DR3 G/BP/RP with a DR4 parallax constraint (bias magnitude added in quadrature), 0.045 mag floors and E(B−V) from 0 to 0.24. At 2.2, 3.4 and 4.6 µm the reference star contributes about 29, 14 and 8 µJy. UKIDSS and AllWISE leave 60 ± 11, 107 ± 14 and 146 ± 20 µJy. Fit a single-temperature continuum to these older measurements. The forecast was qualitative before extraction. The numerical comparisons are retrospective.

Extract the star and neighbours together in all 382 [SPHEREx](https://irsa.ipac.caltech.edu/spherex-archive-documentation/spherex-data-access/) images. Of these, 369 pass coverage and mask checks. Use the largest error from formal noise, residuals, blank sky or leaving out each sky pass, then include the effect of changing the image profile or neighbours. Propagate the older temperature and emitting-area uncertainty through the five bands beyond 2.45 µm. SPHEREx measures **1.04 times the prediction** (68% range 0.90–1.21, 95% range 0.77–1.38). Allowing 20% systematic errors in the older fluxes widens the 95% range to 0.69–1.56. Requiring a bright reference in every frame loses the reddest band.

**Location.** Compare the star’s motion with a fixed contaminant diluted by starlight in UKIDSS K, both WISE bands and SPHEREx. Register each instrument on field stars. Include cross-band WISE scatter, disjoint control stars and a SPHEREx pass jackknife. The combined red position lies 0.02″ west and 0.05″ north of the moving star. The last pass alone is 0.69″ north. Enlarging the assumed errors substantially weakens the comparison.

**Earlier light and activity.** Gaia’s dispersed red spectra recover only 4 of 21 known systems above a local three-error threshold. A Sloan-strength feature here would be about half a noise scale given the field scatter. Gaia does not reproduce the weak 641-second ZTF signal at the same frequency. Of 582 NEOWISE images spanning 2014–24, 562 yield usable measurements. Neither infrared band shows a secure change. A short eROSITA observation in 2020 recorded zero soft X-ray counts (95% upper limit 0.032 counts/s). None of these tests excludes a quiet or intermittent interacting binary.

## What could overturn this reading?

Each percentage compares only the models in its row. The first column of weights uses the stated prior for the first model. The skeptical column gives it 1%. Alternatives share the balance equally. These tests overlap and cannot be multiplied into a probability of debris.

| Comparison | Reference prior → weight | Skeptical weight | Weak point |
|---|---|---|---|
| Warm continuum vs ordinary M5–T2 companion | 50% → >99.9% | 99.9% | With 20% errors instead of 10%, 98.7% and 44%. Deep molecular bands could change the interpretation. |
| Shared motion vs best stationary blend | 50% → 99.5% | 67% | Profile likelihoods. Larger positional errors give 94% and 13%. Allowing more dilution as well gives 87% and 6%. A resolved offset would decide this. |
| Ring vs six alternatives including magnetic calcium | 20% → 78% | 12% | Omitting the suspect region gives 95% and 46%. A single uniform field struggles to explain the absorption and emission together. |
| Quiet vs yearly ten-day eruptions | 50% → 98% | 30% | A toy recurrence model. Once per decade gives 59% and 1%. Low-state mass transfer remains viable. |

**Can dust and gas fit in the same plane?** At 30° from face-on around the 14,000 K star, a flat opaque disk fits all eight infrared measurements (χ² = 3.4). Its hot edge at 0.127 solar radii just overlaps the inferred gas at 0.044–0.151. This example uses median projected speeds. The tilt is unknown. At 60° the fit deteriorates to χ² = 51. The hotter stellar alternative fits at 60° (χ² = 1.5). The star’s atmosphere and the assumed 1,800 K dust ceiling matter.

**What would decide it?** Obtain another resolved calcium spectrum and simultaneous polarization or field-sensitive absorption lines. Matching magnetic components or coherent binary velocity changes would challenge rotation. Sharp infrared imaging could separate a background source. Molecular bands typical of a cool companion would challenge the dust interpretation.

[Reproduction and data credits](REPRODUCE.md) · [Selection and limitations](JOURNAL.md) · [Machine-readable measurements](evidence.json)

## External Handoff

For the maintainer only. No contact has been made.<br>
The University of Warwick white dwarf group could assess the gas profile and abundances.<br>
The Montréal White Dwarf Database team could review the helium and metal classification.<br>
Supply Gaia 3297624010960666624, Sloan field 103932 and the suspect interval in exposures 375520–21.<br>
Request repeat calcium spectroscopy, spectropolarimetry, radial velocities and sharper infrared imaging.
