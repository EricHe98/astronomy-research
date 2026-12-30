# Makemake’s moon · A probable eclipse season around 2013

**An eight-hour run in Georgia may have caught a moon casting its shadow on a dwarf planet.** Look for the original images from Abastumani on 26–27 February 2015. The predicted shadow came closest around 23:10 UTC, near the middle of that run. A moon 170 km across could have dimmed Makemake by about 1.4% for part of a three-hour passage. The shadow could also have missed. The published log gives no individual brightness readings for that night. **Whether a dip occurred is inconclusive.**

**Established** — The moon MK2 follows the branch of its orbit that predicted all four later Hubble positions within 8 milliarcseconds (mas) in the circular fit. The mirror solution missed one by 110 mas. **Probable** — The best years for mutual events were in the early 2010s. **Inconclusive** — A star passing behind Makemake in 2011 does little to decide whether it spins once in 11 or 23 hours. That uncertainty matters for the dwarf planet's density.

Earlier work already found the moon and the orbit. The contribution here is a reconstruction of past passages from **two viewpoints**, checked against actual observing times, and a test of which shapes of Makemake fit that geometry. Priority remains unresolved.

![Hubble finds the moon near prediction A. Webb shows a peak at that angle. The calculated Earth and Sun crossings diverge. The February 2015 shadow prediction spans both a hit and a miss.](shadows.png)

*A shows the filtered Hubble image. The equal rings mark the two forecasts, not uncertainty contours. B compares two nearby radii on a single Webb image. The points mark where the rival orbits put the moon. The broad peak overlaps both. C connects successive closest approaches about nine days apart. D enlarges one passage. All times include the journey of the reflected light to Earth.*

## Where the shadow went

From Earth the moon can cross the face of Makemake or slip behind it. From the Sun it can cast a shadow or enter Makemake’s shadow. Earth moves enough in a year to shift our view of the moon by hundreds of kilometres against the dwarf planet. The two effects need not coincide. The Sun crossed the orbital plane near April 2013 in the fixed circular fit. Allowing for measurement errors puts that date roughly between early 2012 and mid-2014. Allowing the plane to turn extends the tested range back to 2011.

| Viewpoint | First to last overlap in the nominal orbit | Conjunctions inside 800 km | Closest approach in 2023–27 |
|---|---|---:|---:|
| Earth | Nov 2009 to Aug 2016, with seasonal gaps | 196 | 2,942 km |
| Sun | Nov 2010 to Aug 2015 | 194 | 3,219 km |

These are geometrical opportunities, including the far side, without night, weather or observability cuts. They can describe the same passage. Do not add the rows. The threshold assumes radii of 715 and 85 km. Sums of 755–845 km give 183–205 solar opportunities. The first and last dates can move by a year or more.

### The night worth recovering

Only **one** of the 76 filter entries in [Hromakina et al. Table A.1](https://arxiv.org/pdf/1904.03679#page=10) overlaps a nominal solar event. The Abastumani 0.7 m telescope took clear-filter data over 8.0 h centered at 22:48 UTC, with 180 s exposures and a quoted 0.019 mag differential error. The published 8.2 h and 7.7 h runs on adjacent nights offer controls for rotation, clouds and changing air mass. Mean time and span do not guarantee continuous sampling. The comparison below uses the arrival time of light on Earth.

| 26–27 February 2015 | Circular | Eccentric allowed | Central 95% in eccentric orbit draws |
|---|---:|---:|---:|
| Moon closest in Earth's view | 22:40, 840 km | 22:51, 835 km | 20:37–01:09, 454–1,214 km |
| Shadow closest | 23:07, 629 km | 23:18, 622 km | 21:04–01:36, 240–1,004 km |

The timing is a better prediction than the depth. In 512 draws from each fixed-plane fit, 401 circular and 410 eccentric solutions put the shadow inside 800 km, versus just 195 and 213 for the moon in our view. These are **sensitivity counts**, with correlated parameters and assumed errors. Physically plausible changes of orbital tilt admit solar misses up to 970 km even at the best fit for each tilt. If both effects occur the dark areas can overlap.

A uniform bright disk gives a nominal peak loss of 0.31%, 1.41% or 2.91% for moon radii 40, 85 or 130 km. The middle case is about 0.015 mag, below one quoted photometric error. These scales ignore limb scattering, surface markings and the few-km penumbra. At fixed orbit, **a detected event would constrain the moon's size and hence its reflectivity**. A flat night by itself could mean a smaller moon, a grazing path, a miss or inadequate precision.

## What was known

| Work | Prior measurement or prediction | This analysis |
|---|---|---|
| [Parker et al. 2016](https://arxiv.org/abs/1604.07461) | Discovered MK2, ~7.8 mag fainter, ~0.58″ away | Found at (+128,+560) mas east and north in the discovery images |
| [Bamberger, March 2026 revision](https://arxiv.org/abs/2509.05880) | 18.023 ± 0.017 d, 22,250 ± 780 km. Events possible roughly seven years before or after 2018 | Four later Hubble dates select the earlier season |
| [Proudfoot et al., DPS 2026](https://baas.aas.org/pub/2026n7i403p08), [Li, December 2026](https://skydex.org/makemake-mk2-orbit) | Orbit work announced. Li already predicted the later images, found 18.04318 ± 0.00025 d and 23,084 ± 88 km, disfavored crossings in 2023–27 | Independent reconstruction from overlapping images, then separate Earth and Sun calculations back to 2004 |
| [Aryg, preprint](https://doi.org/10.5281/zenodo.25647333) | Hubble and Gaia, system mass (3.017 ± 0.038) × 10²¹ kg, spherical density 1.97 ± 0.13 g/cm³ | (2.98 ± 0.05) × 10²¹ kg, density sensitive to shape |
| [Jimenez Alba, preprint](https://doi.org/10.5281/zenodo.25726824) | Reported enhanced moon contrast in two 2026 Webb spectra | Independent 2023 data show a contrast peak at the forecast angle too. No absolute spectrum claimed |
| [Ortiz et al. 2012](https://www.eso.org/public/archives/releases/sciencepapers/eso1246/eso1246a.pdf), [Brown 2013](https://arxiv.org/abs/1304.1041) | Brown found a circular diameter near 1,430 km and weak shape constraints | 1,429 ± 11 km if circular. Spin remains ambiguous even if its pole follows the moon's orbit |

## Methods and error budget

**Hubble.** We inspected 260 public WFC3 frames in 17 visits. The uniform search uses the 192 F350LP exposures of at least 40 s. It fits the primary on the detector, suppresses glare with other visits, and searches for the strongest compact peak without giving it an orbit. Require a repeated peak in both interleaved halves. Nine of 13 earlier visits passed, including eight of Bamberger's eleven 2018–19 detections. Injections into the real glare recover 0/204, 80/204 and 199/204 at 3–7, 7–10 and 10–17 pixels. No second peak passed among 791 correlated local maxima. These checks quantify the difficulty of finding a close moon. They cannot establish a rare-event probability.

We fitted the sky positions with changing range, light time and viewing direction, allowing a new period and phase for each pole. We gave each visit 10 mas per coordinate. The 95th percentile radial injection error at 10–17 pixels was 11.6 mas. A simple mirror subtraction misidentified the discovery peak. A separate median reference and omission of any one Hubble program gave shadow distances of 589–702 km. The [journal](JOURNAL.md) includes the failed reductions, the timing records and the forecast sequence.

| Fit | Earlier χ², A / B | Joint χ², A / B | Smallest gap after dropping one new visit |
|---|---:|---:|---:|
| Circular | 2.12 / 12.39 | 2.94 / 147.17 (21 dof) | 64.17 |
| Eccentric | 1.56 / 10.26 | 2.25 / 143.83 (19 dof) | 61.56 |

**Webb.** We compared the 3.18–3.58 µm methane absorption region with 3.65–4.05 µm, normalizing each image to the primary and subtracting the opposite side of the image at the same radius. In 2023 the predicted direction ranks first of 180 closely spaced angles. Even the mirror ranks tenth. The 100 mas pixels, correlated diffraction structure, mixed results in other bands and retrospectively chosen processing limit this to a consistency check. No Webb positions enter the orbit fit.

**Physical scale.** The circular orbit has a relative radius of 23,038 ± 127 km and a period of 18.04318 ± 0.00038 d. Kepler's law gives GM ≈ 198.6 km³/s². The February passage speed is about 334 km/h. We project the relative orbit at emission time perpendicular to the direction from each observer, minimize both separations independently, then add light travel time. The [replay](REPRODUCE.md) can export every near and far conjunction in the archival search interval with uncertainties.

**Can the orbit settle the spin?** We fitted all 16 endpoints from five sites in the 2011 stellar occultation, with shared 5 km errors at the same limb and site. [Hromakina et al.](https://arxiv.org/abs/1904.03679) favor a double wave, while [Kiss et al.](https://arxiv.org/abs/2410.22544) recover the 11.4-hour modulation. If the moon follows the equator, the projected pole was near position angle 101° east of north. A homogeneous fluid body spinning faster needs a larger equator to fit the same chords.

| Assumed figure | Equatorial / polar radius (km) | Density (g/cm³) | χ² |
|---|---:|---:|---:|
| Sphere | 715 / 715 | 1.95 | 7.63 |
| 22.8266 h | 724 / 714 | 1.90 | 7.84 |
| 11.4133 h | 760 / 713 | 1.72 | 8.86 |

These are conditional examples, assigning the system mass to Makemake. The proposed moon mass would change them by about 0.2%. In 256 simulated occultations at the actual sites, **none** separated the spin choices in the right direction by the required nine χ² units. The silhouette is much better at measuring the polar extent than the equator. A centrally concentrated interior or different spin axis adds freedom.

## What could overturn the interpretation?

The strongest challenge to the **orbit** is a rapidly changing plane. A freely turning mirror can fit, but needs ~1.8° per year, about ten times our generous quadrupole test. The largest risk to the **February event** is much smaller tilt drift or ordinary uncertainty in a grazing path. The strongest rival to a **photometric dip** is rotational variation combined with changing sky conditions. Even a dip at the expected time would need neighboring stars, adjacent nights and the raw time stamps checked before interpretation.

## External Handoff

1. T. A. Hromakina and the Abastumani team could check whether the original 25–27 February 2015 frames and comparison stars survive.
2. Use the clear-filter sequences to measure a common rotational waveform and sky trends outside the predicted interval.
3. Keep 26 February separate until testing shadow templates near 23:10 UTC with the full timing and miss range.
4. Parker and Proudfoot’s Hubble teams could test the pole drift and refine the projected track with independent astrometry.
5. The Ortiz and Sicardy occultation teams could target new chords near both projected equatorial limbs to separate the spin models.
