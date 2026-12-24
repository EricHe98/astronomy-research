# J0413+0721 · Probable warm debris around a white dwarf

A dead star about **686 light-years away** shows calcium twice over. At blue wavelengths calcium absorbs some of the starlight. In the infrared, gas adds light at three wavelengths characteristic of calcium. A separate space telescope, SPHEREx, sees the glow expected from material at roughly **1,100 K**, hot enough to glow dull red.

The strongest clue is how the glow changes with wavelength. Beyond 2 micrometres the star should get fainter. Instead the measured light more than doubles from 1.77 to 4.64 micrometres. A typical brown dwarf bright enough to match the shorter wavelengths falls far short at the longer ones. The infrared position also shifts in roughly the right direction as the star moves across the sky.

**What changed.** [Madurga Favieres et al. (2024), Table 3](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/A%2BA/688/A168) already flagged excess infrared light. The contribution here is the calcium emission, the absorption spectrum and an independent measurement of the infrared rise and its location. Priority for that combination is provisional. [Manser et al.](https://arxiv.org/abs/2002.01936) estimated detectable gaseous disks in only about 0.067% of white dwarfs in their sample. This gives observers a specific target for testing whether solids, gas and metals in the star are connected.

**The main doubt is the gas.** Both Sloan exposures are from one night. A magnetic splitting pattern competes with an orbiting ring, and Sloan's software flagged a possible mass-transferring binary. A faint background source remains possible. A specialist could reasonably accept the extra light and insist on another spectrum before identifying the gas. There is no measurement of a planet breaking up now.

![Calcium and magnesium absorption, the three calcium lines compared with competing profiles, the infrared spectrum and a two-epoch position test against a fixed contaminant.](debris.png)

## What the evidence supports

- **Established** · Broad emission at the calcium triplet wavelengths on 1 November 2024 and an infrared excess measured with separate instruments. SPHEREx independently tests the continuum. It cannot confirm Sloan's line profile.
- **Probable** · Warm debris associated with a metal-polluted white dwarf. Strong helium and calcium absorption and a trough consistent with magnesium support this reading. The parent body's composition is unknown.
- **Suggestive** · A rotating gas ring. **Inconclusive** · Current accretion, active disruption and the disk inclination.

## Prior work and physical parameters

WD J041326.55+072109.27, also indexed with a .26 ending. Gaia DR3 3297624010960666624, SDSS 76299650. ICRS at J2016.0 is 63.36047639°, +7.35240537°.

| Earlier measurement or classification | This analysis |
|---|---|
| [Gentile Fusillo et al. (2021)](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/MNRAS/508/3877) hydrogen solution, 19,510 K and 0.75 solar masses | Kept as a hot alternative. Refitting gravity and extinction at that temperature gives 0.68 solar masses. |
| [Vincent et al. (2024)](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/A%2BA/682/A5) helium classification, 12,370 K, log g 7.814, 0.483 solar masses | Multiple He I lines plus hydrogen and metals. An optical helium grid gives 14,000 K and 0.54 solar masses. A mixed-atmosphere fit is still needed. |
| [Madurga Favieres et al.](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/A%2BA/688/A168) W1/W2 16.03/15.18 mag versus predicted 18.42/18.45 | AllWISE 16.02/15.12 versus 18.37/18.39 for our helium fit. SPHEREx measures 141 ± 16 and 161 ± 24 µJy near 3.55 and 4.64 µm. The WISE reductions overlap. |
| [Gavras et al.](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/A%2BA/674/A22) constant, [SDSS-V](https://www.sdss.org/dr20/) automated CV label | No ≥0.5 mag brightening in 910 clean ZTF measurements on 499 nights. The calcium emission totals 20.6 ± 6.4 Å. |

| Quantity | Estimate and limitation |
|---|---|
| Distance and luminosity | Gaia parallax 4.754 ± 0.178 mas gives 210 pc (203–218), or 686 light-years (661–713). G = 18.23, absolute G = 11.62 before extinction. Inverse parallax, statistical errors only. |
| Star | Four optical solutions span 12,370–19,510 K, 0.49–0.68 solar masses and 0.012–0.015 solar radii. This range illustrates model choice. |
| Warm component | Median colour temperatures 1,120–1,140 K. Central 90% intervals span approximately 840–1,560 K with a 20% flux floor. Equivalent emitting radius about 0.36 solar radii. Apparent luminosity about 1–4% of the star's, assuming isotropic radiation. |
| Possible dust location | At the fitted colour temperature, 0.21–0.33 solar radii for an opaque flat surface, 0.88–1.81 for isolated black grains. Emitting area and orbital radius are different quantities. |
| Gas if Keplerian | Projected outer and inner speeds 410 (342–480) and 760 (690–817) km/s, central 68% under the ring prior. For 0.54 solar masses, radii 0.61 and 0.18 solar radii times sin² i. Periods 109 and 17 min times sin³ i. Both scales vary linearly with mass. No orbital period was timed. |

## Methods and error budget

**Selection.** A blind scorer searched 16,754 SDSS-V stars selected by Gaia identity, white dwarf likelihood, temperature proxy, signal-to-noise and spectral quality. Of 16,666 usable spectra, 17 triggered. J0413 ranked 13th, with unusually strong calcium absorption. Recovery was 5/5 historical systems and 3/6 current systems. None of 198 usable controls triggered, but displaced wavelength searches produced up to 14 alerts. [The journal](JOURNAL.md) gives all misses and the reasons for follow-up. Scores after selection cannot be read as discovery probabilities.

**Optical spectrum.** Fit the native daily BOSS spectrum with a quadratic continuum and integrate within ±730 km/s of three vacuum line centres. Include measured sideband scatter, correlated continuum error and a 2% allowance per line. The emission widths are 5.3, 7.8 and 7.5 Å. Add the largest change from varying the continuum, 5.4 Å, in quadrature with 3.5 Å statistical error. The two 900 s integrations give 21.2 ± 8.2 and 19.8 ± 5.4 Å. They share the night and reduction. No usable blank sky fibre out of 119 scored as highly. One of 355 usable other fibres, an active-galaxy target, did.

Local absorption widths are 3.08 ± 0.33 Å for Ca K and 1.59 ± 0.37 Å near Mg II 4482, allowing for sideband choices. A Gaussian of width σ = 2.29 Å fits Ca K better than a broadened unresolved line of σ = 1.35 Å by Δχ² = 37. This disfavors a single narrow interstellar cloud. Blends with helium and circumstellar absorption require higher resolution. [Koester's helium models, Table 6](https://arxiv.org/pdf/0903.1499#page=5) give calcium settling times of roughly 0.5–1.1 million years at 14,000–12,000 K. Metals can outlast feeding.

**Independent infrared test.** Fit [Montréal atmospheres](https://www.astro.umontreal.ca/~bergeron/CoolingModels/) to Pan-STARRS grizy and Gaia G/BP/RP with the parallax constraint, 0.045 mag floors and E(B−V) from 0 to 0.24. At 2.2, 3.4 and 4.6 µm the reference star contributes about 29, 14 and 8 µJy. UKIDSS and AllWISE leave 60 ± 11, 107 ± 14 and 146 ± 20 µJy. Fit a single-temperature continuum to these older measurements. The exact model comparison is retrospective.

Extract the star and neighbours together in all 382 [SPHEREx](https://irsa.ipac.caltech.edu/spherex-archive-documentation/spherex-data-access/) images. Of these, 369 pass coverage and mask checks. Use the largest error from formal noise, residuals, blank sky or leaving out each sky pass, then include the effect of changing the image profile or neighbours. The five bands beyond 2.45 µm give **1.04 ± 0.12 times** the older-data prediction after subtracting the helium star. Requiring a bright reference in each image gives 1.03 ± 0.12, losing the reddest band. The third pass alone has a 0.69″ northward offset. The pass scatter matters.

## What could overturn this reading?

Each row compares specific models. The percentages are conditional weights for the first model only. They cannot be combined into a probability of debris. The skeptical column gives that model 1% prior weight. The other models share the remainder.

| Comparison | Reference prior → weight | Skeptical weight | Weak point |
|---|---|---|---|
| Warm continuum vs ordinary M5–T2 companion | 50% → >99.9% | 99.9% | With 20% errors instead of 10%, 98.7% and 43%. Deep molecular bands could change the interpretation. |
| Shared motion vs optimally placed stationary blend | 50% → 99.7% | 79% | Profile scores. Larger astrometric floors give 93% and 12%. A resolved offset would decide this. |
| Ring vs five line shapes | 20% → 82% | 15% | A symmetric three-component shape trails by only 1.31 log units. Test magnetic splitting and hydrogen with a second spectrum. |
| Quiet vs yearly ten-day eruptions | 50% → 98% | 30% | A toy recurrence model. Once per decade gives 59% and 1%. Low-state mass transfer remains viable. |

The strongest physical objection is geometry. A flat opaque disk with a 1,800 K inner limit around the 14,000 K star fits nearly face-on, but at 60° its best χ² is 31 for three fluxes. The hotter stellar alternative fits at 60°. A secure temperature and inclination could rule out a simple common plane. Hα and Hβ are in absorption and He II 4687 has no clear emission. Repeated large velocity shifts or accretion outbursts would favor an interacting binary.

[Reproduction and data credits](REPRODUCE.md) · [Selection and limitations](JOURNAL.md) · [Machine-readable measurements](evidence.json)

## External Handoff

For the maintainer only. No contact has been made.<br>
The University of Warwick white dwarf group could assess the gas profile and abundances.<br>
The Montréal White Dwarf Database team could review the helium and metal classification.<br>
Supply Gaia DR3 3297624010960666624, the Sloan field and the three SPHEREx passes.<br>
Request a second calcium spectrum, radial velocities and high-resolution infrared localization.
