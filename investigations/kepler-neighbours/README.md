# Inconclusive — which star dims in these Kepler systems?

[Plain-language brief](BRIEF.md) · [Frozen design](SELECTION.md) · [Reproduction guide](REPRODUCE.md) · [Journal](JOURNAL.md)

**We cannot justify moving a transit to a different star or changing a planet radius.** After Wilson Ching Wai Fung reported six new neighbours in Roman imagery, we found matching light near Kepler-827, Kepler-1906 and Kepler-1254 in independent UKIRT images from July 2009. These three are useful targets for resolved observations. The other three lack a qualifying J-band peak. The original Roman calibration and confusion tests failed. Our most useful warning is that repeated measurements can agree closely and still land on the wrong part of a star.

If a faint star is the one eclipsed, a small drop in the combined light can hide a deep eclipse. [Fung’s unreviewed analysis](https://skydex.org/roman-1087-kepler-companions) estimates an optical radius change below 1% for planets on the bright stars, versus factors of 4.5–12.7 on hypothetical main-sequence neighbours. Those are model alternatives. The archive already favoured the bright stars conditional on the sources it considered. The change here is a set of earlier image checks, signed positions and explicit failures for the newly proposed alternatives.

![The six fields in two Roman observations and the independent UKIRT image, before and after removal of the primary](fields.png)

The first and last usable Roman views with the primary on the detector are shown, including two nearly identical orientations when that is all we have. The analysis also uses the middle frames at Kepler-1134 and Kepler-620. Each column uses one stretch. Grey in Roman masks bad or saturated pixels. The ring is a locator, not an uncertainty region. The final panel clips the residual at ±7 outer-field robust scatters. Central red and blue structure shows imperfect subtraction. The J-band test uses the local scatter at the neighbour's radius.

## Prior work and new measurements

[Fung, 17 December 2026](https://github.com/macrogrants/skydex/blob/48e8060/findings/code/roman-1087-kepler-companions/summary.json) reports 65 known pairs in 62 benchmark hosts and six new ones across 1,265 Kepler hosts. His quoted repeatability is 3–8 milliarcseconds. Our span is the largest separation of any two fitted positions. Neither measures absolute accuracy. We knew the reported radii. The search over position angle preceded inspection of the earlier J images. We did not remeasure the reported F146 contrasts.

| Kepler system | Fung separation, ΔF146 (″, mag) | Our F146 east, north (″) | Radius (″), PA (°) | Frames, span (mas) | 2009 J east, north (″) | J offset from Roman (″) |
|---|---|---|---|---|---|---|
| 827 | 1.225, 3.14 | +1.168, +0.257 | 1.196, 77.6 | 2, 6 | +1.124, +0.406 | 0.154 |
| 1906 | 1.726, 5.13 | −1.703, +0.047 | 1.703, 271.6 | 2, 11 | −1.628, +0.077 | 0.080 |
| 1254 | 2.280, 4.42 | +0.332, −2.238 | 2.262, 171.6 | 2, 7 | +0.408, −2.261 | 0.080 |
| 1752 | 2.191, 5.56 | −2.203, +0.244 | 2.217, 276.3 | 2, 8 | no match | — |
| 620 | 2.382, 5.77 | −0.068, −2.400 | 2.401, 181.6 | 3, 25 | no match | — |
| 1134 | 2.250, 6.75 | +2.075, +0.876 | 2.252, 67.1 | 3, 14 | no match | — |

The zero point is Gaia DR3 propagated to 2026.8 for Roman and the fitted bright star for UKIRT. Position angles run from north through east. Digits are provided for comparison. Adopt empirical radial allowances **0.224″ for Roman and 0.10″ for UKIRT**, with a 0.174″ empirical check for the alternative J reduction. These dominate much of the apparent motion. Even the 827 offset does not establish a relative proper motion. [All repeats, both extra peaks and variants](six.csv) · [Independent peak list and sensitivity](j_tests.csv).

### Did NASA already account for these stars?

[Kepler DR25](https://exoplanetarchive.ipac.caltech.edu/docs/API_kepcandidate_columns.html) published two positions of the missing light. Both are **difference image minus reference**. OOT uses the blend outside transit. KIC uses the input catalogue. Below, both are signed east and north in arcseconds with the published component uncertainties. The final column is our minimum distance from the missing light to the neighbouring-source prediction in each frame, using Roman and the two motion models. We withhold this test without corroborating J light.

| Signal | DR25 OOT (″) | DR25 KIC (″) | NASA target weight ± printed error | Our OOT / KIC distances (″) |
|---|---|---|---|---|
| 827 b | −0.065±0.078, −0.054±0.077 | −0.094±0.077, −0.072±0.083 | 1±0.0072 | 0.65–0.67 / 1.11–1.16 |
| 1906 b | +0.14±0.22, +0.12±0.41 | +0.21±0.22, +0.11±0.40 | 0.9999±0.043 | 1.00 / 1.95–1.97 |
| 1254 b | −0.20±0.55, −0.40±1.10 | −0.27±0.66, −0.60±1.10 | 0.9998±0.034 | 0.81–0.82 / 1.82–1.84 |
| 1254 c | −0.43±0.24, +0.36±0.22 | −0.47±0.24, +0.23±0.22 | 1±0.048 | 1.59–1.60 / 2.67–2.69 |
| 1254 d | +0.71±0.41, +0.12±0.62 | +0.67±0.55, +0.01±0.86 | 0.9999±0.045 | 1.35–1.37 / 2.38–2.40 |
| 1752 b | +0.23±0.10, +0.13±0.11 | +0.17±0.10, +0.01±0.11 | 1±0.023 | withheld |
| 620 b | +0.12±0.19, 0.00±0.20 | +0.07±0.20, −0.07±0.20 | 1±0.016 | withheld |
| 1134 b | +0.32±0.14, +0.18±0.17 | +0.09±0.18, −0.50±0.19 | 0.9998±0.078 | withheld |

We checked [NASA's positional reports](https://exoplanetarchive.ipac.caltech.edu/data/KeplerData/docs/appPdfReports_20170420.tar), Table 1 and the target panels for these eight. A printed 1 is rounded and conditional on the input list. None of the eight lists a high-resolution KIC alternative. At 1906, Figure 2 places UKIRT 44117920049469 roughly 6″ west and 1.5″ south, consistent with the [6.117″ entry at PA −104°](j_nearest.csv). The new spot is only 1.7″ west. None of the six [ExoFOP](https://exofop.ipac.caltech.edu/tess/Introduction_to_ExoFOP_php_functions.php) J lists has a separate second source within 5″. This is an image-level comparison with public records, not a claim that nobody previously saw the stars. Of 268 archive signals 258 have reports, including 161 of the 169 in the main sample. [All entries](app_prior.csv) · [Missing files and checksums](app_files.csv).

![Two reference frames for the missing light, primary and alternative in each of the five signals with matching older light](offsets.png)

Each cross marks Kepler's estimate. The grey disk is our screening allowance. The green and orange positions show where the cross could fall for the bright and faint stars, respectively. In the top row a blend can move the reference point along the line between the stars. The lower row uses catalogue coordinates. Kepler-1254 c is the only one of five geometrically discordant with the neighbour across both motion models, references and imaging epochs. The **combined test failed**. The off-target controls do not calibrate such small separations. At 827 the old J position alone clears the geometric screen while the Roman OOT allowance of 0.71″ reaches the alternative. At 1906 the OOT interval also overlaps. At 1254 b both alternatives fit and at d a reference or motion choice alone cannot resolve the ambiguity. [All signed predictions and residuals](geometry.csv).

## Physical parameters

These are catalogue properties of the presumed primary and published planet solutions. Distances are parsecs, temperatures kelvin, and stellar masses and radii in solar units. The projected size assumes a common distance and uses separation in arcseconds times distance in parsecs. Its range combines the two quoted distance endpoints with ±0.224″, without assigning a confidence level. At 1254 the projected scale would be about 47 times Neptune's orbital radius. There is no mass, temperature, measured distance or orbital period for the faint source from this test.

| Kepler | Kp | Distance (pc) | Temperature (K) | Mass / radius | Conditional projected separation (au) |
|---|---:|---:|---:|---:|---:|
| 827 | 15.90 | 2047 +169/−145 | 5602 +179/−142 | 0.93 / 0.91 | 2448 (1849–3145) |
| 1906 | 14.94 | 1361 +52/−48 | 5868 +140/−175 | 0.99 / 0.89 | 2318 (1942–2722) |
| 1254 | 15.31 | 623 ±9 | 4985 +53/−45 | 0.78 / 0.75 | 1409 (1252–1570) |
| 1752 | 15.79 | 963 +30/−28 | 5446 ±162 | 0.82 / 0.82 | 2134 (1863–2423) |
| 620 | 14.65 | 1355 +46/−43 | 6155 +121/−148 | 1.15 / 1.22 | 3255 (2851–3679) |
| 1134 | 15.84 | 944 +32/−30 | 5281 +170/−135 | 0.84 / 0.81 | 2127 (1855–2417) |

| Signal | Period (days) | DR25 depth (ppm) | DR25 → NASA composite radius (Earths) | Faintest possible ΔKp (mag) | F146 radius increase if on primary |
|---|---:|---:|---|---:|---:|
| 827 b | 51.929 | 3426 | 8.49 → 5.63 +0.70/−0.46 | 6.16 | 2.74% |
| 1906 b | 7.363 | 429 | 1.86 → 2.78 | 8.42 | 0.44% |
| 1254 b | 9.991 | 392 | 1.68 → 1.55 +0.09/−0.12 | 8.52 | 0.85% |
| 1254 c | 3.601 | 296 | 1.36 → 1.30 +0.07/−0.12 | 8.82 | 0.85% |
| 1254 d | 5.727 | 311 | 1.40 → 1.31 +0.09/−0.11 | 8.77 | 0.85% |
| 1752 b | 56.359 | 2560 | 5.04 → 4.54 | 6.48 | 0.30% |
| 620 b | 12.914 | 488 | 2.49 → 3.32 +1.22/−0.70 | 8.28 | 0.25% |
| 1134 b | 17.133 | 850 | 2.31 → 2.64 +0.21/−0.26 | 7.68 | 0.10% |

Both sets of radii are prior work. [NASA composite values, all quoted errors and source links](physical.csv) are sometimes based on a different stellar solution. Two lack quoted radius errors. With fractional depth *d* in total light and equal aperture throughput, even a total disappearance requires ΔKp ≤ 2.5 log₁₀[(1−d)/d]. This is a two-source scale using catalogue depths, not a measured optical contrast. Aperture losses and dilution corrections matter. For a primary transit the illustrative F146 multiplier is √(1 + 10^(−0.4 ΔF146)). [Derived values](scales.csv) use Fung's contrast without an independently measured uncertainty. Kepler used another passband. We apply no correction.

## Methods

### Sample and independent evidence

We froze [the initial selection](SELECTION.md) before our new Roman photometry, [the second-epoch test](SECOND_EPOCH.md) after seeing Roman but before opening UKIRT images or lists, and [the mask check](MASK_TEST.md) after the main calibration failed but before measuring its new fields. Prior screening included the published transit offsets. This is a directed test with a known answer in some systems.

- We joined 8,054 Q1–Q17 DR25 objects of interest to 2,297 entries from [Furlan et al. 2017, Table 8](https://arxiv.org/abs/1612.02392). Their average model radius multipliers were 1.06 and 3.09 for the two host assumptions. We took all 577 entries at 1–2.5″ inclusive plus Fung’s six. The [census](census.json) and [population table](population.csv) preserve all dispositions, including rejected cases. We did not include the later long-period [Kepler-1752 candidate](https://doi.org/10.3847/1538-3881/ae8c32).
- The historical CONFIRMED flag gives 268 signals in 176 systems, 187 pairs and 285 signal–pair combinations. Of 17,784 program 1087 detector footprints, at least one covers each of 162 systems with 251 signals. Requiring two footprints more than 5″ inside gives **108 systems, 169 signals, 116 pairs and 181 combinations**. We directed no cuts at a desired transit angle.
- **Historical labels matter.** We matched 261 names directly to NASA composite rows and [five more by position and period](aliases.csv) within 3″ and 0.3%. [KOI-205 b](https://arxiv.org/abs/1302.2628) is a brown dwarf and [Kepler-854 b](https://arxiv.org/abs/2203.07312) lost its planetary interpretation. Both remain in the frozen denominator. Removing these two gives 167 signals on 106 hosts and 179 combinations. The sample does not measure the prevalence of companions among all planets.
- We checked coordinates against [Gaia DR3](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=I/355/gaiadr3). Select the nearest star propagated to 2000, then advance it to the image epoch using the east and north proper motions. For a missing motion we use zero only for image placement and flag the missing astrometry. There are 419 Gaia rows in 176 cones of 8″, widened to 32″ for high-motion Kepler-444. Repeat the footprint search at 2026.8 and take the union with nominal positions including the 10″ edge buffer.
- We retrieved **all 336 requested target cutouts in 331 detector files**, including 256 in the main sample and 80 outside it. Of 31 centres beyond the detector, a neighbour can still be inside. Two buffered Kepler-1752 frames miss the entire relevant ring. A Kepler-620 frame with the primary 3.1 pixels outside includes the neighbour. All 16 hits for the six fields were processed, 14 contributed a peak. The other 68 systems comprise 54 with less secure coverage and 14 outside. Of 71 comparison pairs outside the main sample, 26 have at least one matching position, including two repeats. They stay descriptive.
- Roman L2 F146 observations are from 9–10 October and 3 November 2026. These are Fung’s photons. Separate exposures and detectors change sampling. Only 620 and 1752 among the six have a substantial orientation change, about 18–19°. UKIRT J images change the photons, epoch, optics, band and calibration. Neither this nor Kepler photometry by itself identifies a bound binary.

### Measuring and challenging the light

**Roman.** We decoded 113 × 113 science, uncertainty and [quality](https://roman-pipeline.readthedocs.io/en/latest/roman/references_general/references_general.html) cutouts with the local WCS Jacobian. All primary cores sampled within two pixels at the six targets were saturated. Use Gaia and the image WCS as the origin. Search every direction from 0.65 to 3.3″. Use a ring within two pixels of each radius, omitting the nearest three pixels, and the greater of 1.4826 times the median absolute deviation and the median error. Retain peaks at five scatters for audit. Fit a circular Gaussian plus plane on 7 × 7 pixels, masking DQ bits of value 1 or 2. Require a clean centre, eight scatters, fitted width 0.8–2.5 pixels and two exposures with all positions within 0.12″. These contrasts are empirical peak measures. Calling them Gaussian detection significances would ignore correlated glare.

There were 1,326 [screened peaks](peaks.csv), 440 accepted and 114 [repeat groups](sources.csv) around 81 stars. Each reported radius had one repeat within 0.18″ on distinct detectors. Extra repeats at 1.882″ near 827 and 2.565″ near 1906 have no J match. A 0.65–3 pixel width range retains all six. Requiring the whole 3 × 3 patch free of bits 1 and 2 and the central flag exactly zero leaves 827, 1906, 620 and 1134. This also rejects jump-flagged centres. It is a stricter condition than the mask experiment below.

**Calibration failed.** For Gaia pairs with both motions, 40 of 57 predictions had a repeated peak within a generous 0.5″ search radius, in 39 systems. Ten of the 40 had competing matches inside that radius. Taking the largest matched residual per system, the median was 0.012″ and the 95th percentile **0.224″**, above the predeclared 0.18″ maximum. [All Gaia residuals](gaia_check.csv) include misses. [Furlan comparisons](furlan_check.csv) gave 41 of 110 repeat matches within 0.18″ of the published signed vector, zero at its negative and 55 allowing a single exposure. An older vector can move.

Eleven wrong directions spaced by 30° at each reported radius gave [0/66](angle_null.csv) for Roman and 0/66 for J. Six independent fields give limited information about rare false matches. The bootstrap of all zeros is uninformative. At the six radii in the 20 closest Kp comparison systems per target, [25/120](radius_null.csv) had a repeat, from 15 of 48 distinct controls. The empirical 95% range was 12–30% resampling hosts and 12–30% resampling detector combinations. This fails the 5% criterion. [21 of the 25](confusion.csv) were within 0.18″ of a Gaia or Furlan vector. This is confusion with other sources, often real ones, and cannot be interpreted as a pure artefact rate.

**Earlier images.** We retrieved 108 [UKIRT images and 108 source lists](ukirt_files.csv) via ExoFOP. [The survey](https://keplergo.github.io/KeplerScienceWebsite/community-products.html) has typical 0.8–0.9″ seeing. Fit an elliptical Moffat profile to the central star within 13 pixels and independently repeat the subtraction using a 180° rotation of that same image. Following the crowded-field principle of [Stetson 1987](https://doi.org/10.1086/131977), search the residuals without a preferred angle. Use a Gaussian plus local plane and retain fits from 0.5–1.5″ wide at five local robust scatters. Combine fits converging within one 0.20″ pixel and keep the strongest. Require a unique position within 0.30″ of either motion model under both treatments. [All fits down to three scatters](j_peaks.csv) and [frame diagnostics](j_fields.csv) include failed cases. The nearest unmerged fit in the preliminary comparison can differ slightly from the adopted one.

Kepler-444 lacked a usable central fit. The six targeted images span 0.63–0.94″ seeing. At 827, 1906 and 1254 the primary-subtracted peaks reach 18.3, 7.4 and 8.4 local scatters, respectively. Rotation gives 8.7, 5.8 and 6.4. The Gaia check recovered 56/59 predictions within 0.5″ in 56 hosts with 95th-percentile error 0.094″. The rotation check recovered 55/59 at 0.174″. In 109 usable prior pairs, 67 match the J vector within 0.30″ and 3/1,199 wrong directions match. Of 35 with published J contrast, 9/10 at ≤2 mag, 17/17 at 2–4 and 8/8 beyond 4 were recovered. Furlan used these same UKIRT data in part. This selected group cannot establish completeness for unknown red sources. No useful exclusion follows from a blank ring. In particular 1134 could move by 0.79″ relative to a stationary source between the images and is the faintest reported contrast.

### Transit model and error budget

[Difference imaging](https://arxiv.org/abs/1303.0052) localizes the lost light. For an east–north vector **s** from primary to neighbour, the two predicted positions relative to the blend are −f s and (1−f) s, allowing every secondary light fraction *f* between zero and one half. We minimize distance to each segment. Relative to the catalogue, use the Gaia primary displacement from the KIC at 2011.35 and that displacement plus **s**. For a co-moving source keep **s** fixed. For a stationary background source add the primary motion multiplied by image year minus 2011.35. The J epoch comes from the original exposure names. The method ignores orbital curvature and cannot represent every aperture or third star.

| Uncertainty or alternative | Treatment and consequence |
|---|---|
| Kepler centroid errors | Three times the largest reported radial, east or north uncertainty in each frame. OOT and KIC reuse the same transits. |
| Kepler reference systematics | Add 0.10″ OOT and 0.133″ KIC, taking the larger of 0.10″ and the 95th percentile of the worst per-star excess above the formal allowance in disjoint velocity controls. |
| Image positions | Add the full 0.224″ Roman or 0.10″ J allowance. The 0.5″ association window censors larger discrepancies. Keep the unmatched denominator. |
| Unknown motion | Add 10 mas/yr times the epoch gap, about 0.155″ for Roman and 0.018″ for July 2009. This sensitivity band does not bound every field star. Primary motion errors at the six are below 0.05 mas/yr. |
| Model failure | Distances to a segment and summed allowances are screening quantities. The much larger observed off-source tails preclude a confidence level or a host assignment. |

We required the primary to fit while the alternative failed in both frames and both motion cases. Keep Kp <12 or three times the largest centroid error at least as large as the separation as diagnostics. The nominal target sample includes 12 bright signals. Kepler-1254 b and d are diagnostics. We did not treat repeated reductions, the two DR25 frames or the historical probability calculation as independent votes. See also [Wang et al. on KOI-1623](https://arxiv.org/abs/2609.16201) and [Mills and Fabrycky on Kepler-108](https://arxiv.org/abs/1606.04485).

**Controls.** We matched 44 NASA default solutions with an RV detection flag and semi-amplitude greater than five times each quoted uncertainty. The eligible disjoint subset gave 37 signals on 36 stars. All fit OOT and 35 fit KIC. Kepler-45 b and 94 b exceed the KIC rule. These are calibration data, not a blind success rate. [All velocity tests](rv_controls.csv).

We used [Coughlin's ephemeris matches](https://github.com/JeffLCoughlin/EphemMatch/tree/9178ff30c5916d3459c63a222abf6f6f42cd713b) and their published input positions, following [Coughlin et al.](https://doi.org/10.1088/0004-6256/147/5/119) and [Thompson et al.](https://arxiv.org/abs/1710.06758). The direct PRF, flag zero, depth ratio >3, separation ≤12″ screen gives 290 cases. Of 206 linked to a DR25 object, 176 have both offsets. Nineteen linked periods differ by more than 0.1%, including aliases. The closest separation is 3.9″. Only 100/176 fit the nominated source in both frames, 99 also miss the listed target in both. Among 166 with Kp ≥12 those counts are 94 and 93. These [wider controls](off_controls.csv) fail to demonstrate subpixel reliability.

**The labels themselves can fail.** Three cases apparently pick the listed target over the nominated source. All three are published eclipsing systems. At [KIC 5193386](https://doi.org/10.3847/1538-3881/aab618) and [9592855](https://arxiv.org/abs/1704.03789), the nominal depth is 8.7 and 6.8 times the nominated star's entire two-source light fraction. [6543674](https://arxiv.org/abs/1506.01891) is a studied triple. All three period matches agree within 0.1%. Equal throughput cannot be assumed for separate apertures. This [audit](eclipse_audit.csv) makes the putative error rate uninterpretable. We cannot turn the control mismatches into evidence for a particular planet host.

### What happened across the population?

Of 173 earlier signal–pair combinations, 105 lacked a qualifying repeat at the published vector. Of the 68 remaining, 11 are diagnostics and Kepler-1711 b lacks primary motion. Among 56 fully tested combinations, 35 were ambiguous, one also failed the primary test (Kepler-731 b) and 20 showed geometric tension with the neighbour. All 20 already carried NASA target weights of at least 0.9339. One is the refuted Kepler-854 b. Including the eight new combinations gives [181 auditable outcomes](outcomes.csv), with no calibrated reassignment. The primary sample has been selected for known neighbours and cannot supply a planet occurrence rate.

### Probable diagnostic — the pixel beside the peak matters

In the development sample, the central pixel passed the quality cut but some of its neighbours were masked. We asked whether the same pattern would repeat on new stars. [The frozen follow-up](MASK_TEST.md) used **all 190 other** repeat-coverage Furlan fields with no historically confirmed signal in our census. We required a primary within 1″ of the older coordinates and measured Gaia motions for both stars, with 1–2.5″ propagated separation. That left 146 pairs on 141 stars. The 49 other fields lack an eligible Gaia pair. All 332 buffered cutouts were measured. No Gaia identifier overlaps the development cones. Nine detector files also contain a development target elsewhere, and the optics and calibration are shared.

![Held-out positional discrepancies and the worst displaced match in two detectors with the Gaia position and repeat peak marked](mask_check.png)

The cyan cross in the example falls inside the masked area. A fit can lock onto the edge of the light distribution. At KIC 12255382 two different detectors, 24 days apart, agree within 70 milliarcseconds (mas) but the mean misses the propagated Gaia position by 470 mas. That is over four Roman pixels and one fifth of the 2.24″ pair separation. A wrong match could also produce a large displacement.

| Sample | Gaia pairs recovered within 0.5″ | Clear 3 × 3, pairs / hosts | Masked 3 × 3, pairs / hosts | Median errors, clear / masked (mas) | 95th percentiles (mas) |
|---|---:|---:|---:|---:|---:|
| Development | 40/57 | 23 / 22 | 17 / 17 | 9 / 168 | 37 / 266 |
| Held out | 122/146 | 70 / 68 | 52 / 52 | 8 / 180 | 40 / 365 |

A group is masked if any contributing peak has an unusable, saturated or nonfinite pixel in the surrounding 3 × 3 patch. Use the largest matched error per host per class. One host can enter both classes. The held-out median difference was **172 mas** (95% interval 158–199 resampling hosts, 158–200 resampling detector combinations, 4,000 draws). It clears the 60 mas criterion and both sample sizes exceed 15. Dropping one detector at a time gives 164–187 mas. A 0.3″ association radius leaves 114 matches and a 163 mas gap. Of 21 nonunique matches, all were in the masked group. Omitting them gives pair medians 8 and 167 mas. Even among repeats agreeing to 30 mas the medians were 7 and 149 mas (61 and 14 pairs). [Every predicted pair](masks.csv) · [All resampling and sensitivity results](masks.json).

**The cost of the cut.** Applying the full-core veto before regrouping, an exploratory implementation, reduced recovery from 122 to 72 of 146 pairs. It removed all 41 matches with errors above 100 mas and also lost nine of 81 within 100 mas. Two groups reformed from clean exposures. The largest remaining error was 60 mas. This is a way to select a smaller sample for this particular fit. It cannot restore the rejected stars. [Pair-by-pair veto audit](veto.csv).

**Strongest objection.** Masked stars are brighter and more likely to saturate. Their median Gaia G is 16.37 versus 18.93. Of 43 matches touching saturation, 40 exceed 100 mas. Only one of nine other masked matches does. In the 17–18 mag bin, ten hosts on each side still differ by 129 mas. The three fainter overlapping bins differ by only 3–12 mas with two or three masked hosts per bin. Masking alone has no demonstrated causal effect. The nine-pixel check flags a risk in this estimator. It does not measure mission-wide astrometric performance, repair the original rejection, or establish the accuracy of a different PSF fit. See [STScI’s commissioning cautions](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/commissioning-data-considerations).

## Adversarial assessment and next decision

A specialist could reasonably ask why a convincing older match should imply a planet belongs to either star. It need not. A fixed background star can remain in the same place within these errors, and both stars can be innocent if a third object is responsible. Two of the three J matches survive the strictest Roman quality variant. The 1254 match does not. Several other hypotheses fail the full set of controls. We retain the **inconclusive** host result, and treat the observed mask association as a **probable diagnostic** for this reduction only.

For a verification programme, obtain resolved optical fluxes and time-series photometry in and out of each transit, starting with the three independently matched positions. Kepler-1254 is especially useful because the b and c signals have very different localization power. Reopen the astrometry question with different roll angles, unsaturated exposures and an independent PSF model on a second field. The plausible venue for the present record is a public repository methods note for Roman image users and Kepler follow-up observers. The missing evidence for a planet interpretation is direct localization of the dip. There is no revised catalogue, orbit, mass or planet discovery here.

Credit goes to Fung for the six reports, the Roman and Kepler teams, the UKIRT survey led for this field by Phil Lucas and the ExoFOP contributors, Gaia and VizieR, the NASA Exoplanet Archive, Furlan and collaborators, and the authors of the positional and eclipse catalogues. Codex performed the automated archive queries, reductions, checks and writing. This record has not undergone independent human review.
