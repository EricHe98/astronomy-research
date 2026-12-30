# The Egg Nebula · Established outward motion of a dying star’s rings

A dying star has shed a series of dusty shells. Light escaping in two beams makes the shells look like rings. Do they travel as a slow procession, or are the outer rings racing ahead? The distinction matters. At the measured speed the outer rings could be nearly 3,000 years old. An earlier model put them all at about 740 years.

**Established in the images.** Rings 8–16 arcseconds from the center moved outward by **83 ± 9 milliarcseconds in 14 years**. That predicted 61 milliarcseconds for a separate pair of Hubble observing seasons. We measured **57 ± 14**. The faster published ring speed would give 108 there. One milliarcsecond (mas) is a thousandth of an arcsecond. The second shift is barely more than one camera pixel.

**Probable** motion of a slowly expanding shell pattern, about 5–6 mas per year. **Inconclusive** whether the rings move faster at the star’s waist. The waist is faint. At the larger of the two matched radii only two adjacent directions survive in the second comparison. A fast, narrow stream could go unseen. Both pairs share a camera and the light illuminating the shells can change.

![The 2014 Hubble field and its gap, measured outward displacements with slower and faster forecasts, angular coverage and inconclusive waist differences](rings.png)

*A. Contrast-enhanced 2014 ACS/WFC image, north up and east left. Dashed circles mark the measured zone. The dark diagonal is missing coverage. B. Each small point averages opposite sectors (circles 8–12″, squares 12–16″). Large points weight the two bands equally. The vertical line is no motion. Open symbols project published models onto these baselines. C. The heat map includes the poorly covered 16–20″ band. The single dark blue cell at 145° in 2014–24 is inward at −2.56 mas/yr, below the scale. D. The orange area begins at our chosen threshold for a strong difference. Bars throughout are working error scales, without a Gaussian confidence interpretation.*

## What changes

The ring motion was already known. The result here is a quantitative prediction across disjoint images and a comparison of the same directions at different radii. The lower published rate measured in the beams also works for the broader set of measurable arcs. **Using one gas velocity to turn an optical shift into a distance is risky.** The gas would have to trace the same moving structures and have the same characteristic speed along and across our line of sight.

| Prior work | Earlier result | This comparison |
|---|---|---|
| [Ueta, Murakawa & Meixner 2006](https://arxiv.org/abs/astro-ph/0512601) | Lobe-based distance 420 ± 60 pc. Bulk motion (+13.7, +10.2) mas/yr east, north. | Assumed scale only. Using that motion gives 5.95 and 5.67 mas/yr for the rings. |
| [Balick et al. 2012](https://arxiv.org/abs/1110.5678), §§3.3, 5.3 | Inner-field image ratios fit a 70 ± 10 mas shift in 6.65 yr or 0.9 ± 0.2% growth. With 18 ± 2 km/s CO, they infer 340 ± 60 pc. | At 12″ the same growth law projects to 227 and 167 mas. Even their constant shift projects to 147 and 108 mas. Neither describes the measured 8–16″ ensemble. |
| [Ueta, Tomasino & Ferguson 2013](https://arxiv.org/abs/1306.1843), §§3–4 | 17 features in the beams give 5.28 ± 0.17 mas/yr. Small segments of 12 arcs suggest **localized** fast edges near the waist. | Beams give 5.81 ± 0.69 and 5.49 ± 1.88. Ten-degree sectors dilute a narrow edge. The 2002 observations overlap prior work. |
| [HST programme 13441](https://www.stsci.edu/hst/phase2-public/13441.pro) | Already proposed testing the expansion with another epoch. | Its 2014 image starts the reserved pair, ending with [2024 calibration data](https://www.stsci.edu/hst/phase2-public/17880.pro). Priority unresolved. |

## Physical scale

| Quantity | 2002–16 | 2014–24 |
|---|---:|---:|
| Common pattern rate (mas/yr) | 5.91 ± 0.63 | 5.54 ± 1.40 |
| Near the waist (mas/yr) | 6.06 ± 1.25 | 6.56 ± 2.09 |
| Waist minus beams (mas/yr) | +0.25 ± 1.59 | +1.06 ± 2.32 |
| Across the sky at 420 pc (~1,370 light-years) | 11.8 km/s | 11.0 km/s |
| Travel time to 8″ and 16″ at each constant rate | 1,350 and 2,710 yr | 1,440 and 2,890 yr |
| Distance **if** 18 km/s is also the transverse speed | 642 pc | 685 pc |

At 420 pc the measured radii span 3,360–6,720 Earth–Sun distances. Speed in km/s is 4.74047 times the rate in arcsec/yr times distance in pc. The last three rows are illustrations at central inputs. Distance alone contributes 14% uncertainty to speed. A brightness wave, differently inclined flow or multiple gas components would invalidate the simple clock or distance. Even the alternative 15 km/s gas speed in Balick et al. would lower the last row by one sixth. See also the distance and outflow compilation in [Qiu et al. 2022](https://arxiv.org/abs/2204.02796).

## Methods and evidence

We aligned ten public Hubble ACS/WFC F606W products to moving Gaia DR3 stars and reserved every third catalogue entry for a blind motion check. The [design](https://github.com/EricHe98/astronomy-research/commit/c7e42c6eaaca90096d5d38db4168ccb2bde7bbd6) and [training forecast](https://github.com/EricHe98/astronomy-research/commit/3cca3cb976a2088a6e15e2379f0b5342a865c401) precede their respective measurements in our recorded commit sequence. The two pairs share no exposures or observing years. They do share the field, Gaia references, Hubble optics and an early-to-late change in charge-transfer processing.

In each 10° sector take the median of 40 radial cuts. Remove the smooth background and cross-correlate both ways in displacement over ±400 mas. Average opposite sides so a positioning error that pushes one side out pulls the other in. Require both sides to be ≥80% covered with early structure at least three times the split-ray noise proxy. Apply no cut on speed, sign or correlation. Use sector-pair medians within each band, then average matched bands. The beam and waist groups lie within 20° of the axis and 30° of its perpendicular, respectively. The axis is 15° east of north.

| Annulus | Passing opposed pairs of 18, first / second | Median motion in mas/yr, first / second | Waist pairs of 7 |
|---|---:|---:|---:|
| 6–8″, lobe contamination check | 18 / 18 | 6.06 / 6.28 | 7 / 7 |
| 8–12″ | 18 / 17 | 5.82 / 5.61 | 7 / 6 |
| 12–16″ | 14 / 10 | 6.01 / 5.48 | 3 / 2 |
| 16–20″, unmatched | 5 / 6 | 6.14 / 5.95 | 0 / 0 |

All 32 and 27 accepted opposed pairs at 8–16″ move outward. Neighboring angles share arcs. These counts do not represent independent trials. The matched outer-minus-inner change is +0.26 ± 1.59 and −0.50 ± 1.98 mas/yr. A **retrospective** single-age model tuned to 6 mas/yr at 12″ produced about +2.1 in simulated profiles. The radial contrast alone is too uncertain to exclude every slower single-age model.

**Error budget.** We take the largest scale from deleting 30° angular blocks or radial bands, stellar residuals, analyzer choices, same-epoch controls, filtering, center and mask shifts, illumination tests and injections. No averaging down common errors. Registration sets the common error. The median two-dimensional error for 8 and 9 held stars was 8.8 and 10.7 mas. Three large residuals in the second check raise its pooled one-axis RMS to 14.4 mas. Using the full two-axis RMS of 20.3 mas as a one-axis penalty would put that pair just below the three-error screen. Removing the locally fitted distortion changes its common shift by only 0.35 mas. Polarizer differences dominate the waist test. A strong gradient of +4 mas/yr clears neither detection nor exclusion rules across both pairs.

## What could overturn this?

1. **Camera distortion.** Both primary comparisons cross the same processing boundary. Pairing only like-processed images gives 5.77 mas/yr in 2002–14 and 5.55 in 2016–24. These are shared-data checks. A repeat with calibrated individual detector images showing a coherent radial stretch of order 57 mas would overturn the second measurement.
2. **Variable illumination.** We can move a ridge by changing which side shines brightest. Smooth 20% illumination changes in stationary injections gave at most 0.74 mas/yr of apparent common expansion. Sharply moving shadows remain untested. The smaller 2002–09 fields give similar inner shifts with different cameras, but cannot meet the field-star or two-band criteria. The bright lobes also fail as precision scale calibrators.
3. **Selection at the waist.** Both surviving outer waist pairs in the reserved sample sit at 75° and 85°. Delete their block and the comparison can disappear. Test individual arc ends with deeper views before inferring the geometry of the wind.

[All sectors](sectors.csv) · [Analysis record and alternatives](JOURNAL.md) · [Replay and archive instructions](REPRODUCE.md)

## External Handoff

1. Rachael Tomasino, Toshiya Ueta and the HST GO 13441 team could compare the 12 original arcs with the surviving sectors.
2. Dean Hines and the STScI ACS polarimetry team could test local distortion using CAL 17880 detector frames.
3. Bruce Balick and collaborators could compare the older polar ratio maps on the same radial mask.
4. Dinh-V-Trung, Jeremy Lim and collaborators could check whether CO traces these particular optical arcs.
5. An image in the same filter spanning the missing waist would distinguish a broad speed rise from isolated moving edges.
