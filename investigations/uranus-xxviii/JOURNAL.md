# Uranus XXVIII · Can we count the turns of Uranus's smallest known moon?

## 2026-12-29 UTC · Design before science images

The question is whether a faint source among the rings returns where a simple orbit predicts, even after more than a thousand turns. An independent longitude years away can distinguish orbits indistinguishable on discovery night and keep future observations from searching the entire ring. The discovery and the two targeted observations are other people's work. The proposed contribution is a reproducible time bridge using observations made for other purposes. No new-moon claim.

### Why this question

We checked the MAST observation index by planet/asteroid name and public literature, before downloading science products. Calendar times, proposal descriptions and file sizes are metadata. The alternatives were:

- **Uranus XXVIII.** Can an approximately 10 km moon be tracked for years? [El Moutamid's team](https://science.nasa.gov/blogs/webb/2025/08/19/new-moon-discovered-orbiting-uranus-using-nasas-webb-telescope/) discovered S/2025 U 1. [MPEC 2026-F170](https://minorplanetcenter.net/mpec/K26/K26FH0.html) assigned a number. [JWST 9482](https://www.stsci.edu/jwst-program-info/download/jwst/pdf/9482/) gives 56,250 ± 250 km and 896 ± 1°/day. Ten February and six October 2025 F150W2 exposures exist. [The JPL team](https://baas.aas.org/pub/2026n7i105p01) has already modeled the inner moons. Use named controls below and test the resulting orbit against previously reserved 2026 calibration images and 2023–24 precovery opportunities.
- **Neptune's arcs.** Is the new rear arc growing at the expense of its neighbors? Detect Fraternité and Égalité first, then measure the brightness ratio with the trailing 20° sector (~1″ of arc length vs ~0.07″ resolution). The [October 2026 announcement](https://lte.observatoiredeparis.psl.eu/Discovery-of-a-new-arc-in-one-of-Neptune-s-rings) already uses Keck and Webb July 2022. The index returned only one dated Neptune NIRCam epoch under the planet name. A few tens of percent of real change could be mimicked by PSF wings and Keck/Webb cross calibration. Need a second comparable epoch or independent occultations.
- **DART ejecta.** Did individual meter-sized rocks remain near Didymos? Recover [Jewitt et al.'s 37 objects](https://arxiv.org/abs/2307.12506) in December 2022, then predict positions in archival 2023 Hubble data through GO 17330. A 0.3 m/s fragment travels 2,300 km in 90 days. Even 0.02 m/s uncertainty gives ~0.4″ at 0.5 au, many resolution elements, before solar perturbations. The late images also lose several magnitudes of flux. Independent [LICIACube](https://arxiv.org/abs/2506.16694) velocities are for faster ejecta. Identity and completeness are the limiting problems.

### Frozen measurement

At 19 au, 56,250 km subtends ~4.1″. The moon moves ~0.73 mas/s, about 5 short-wave pixels per 204 s integration. A 10 km dark object should be of order a few tenths of a microjansky around 1.5 µm (about 5% of Ophelia's flux if equally reflective). Structured ring light and detector persistence, not just counting noise, set the limit. A single missed turn in the 247 d gap shifts the mean angular rate by ~1.46°/day, corresponding to ~61 km or 4 mas in radius. We do not expect that to be securely measurable in radius alone. It shifts the October 2026 longitude by nearly half a circle. A stable prediction to 1° means ~70 mas. Even a few tenths of a pixel of centering error matter for a precision ephemeris.

1. **Fit sample.** Use all short-wave F150W2 integrations of 6379 observation 1 and 9482 observation 1. Retain separate exposure times, DQ and trail smearing. Fit the planet center from bright rings / bright established moons, never from the test moon. Use the planet pole, the observer on JWST, and light time to the planet. Calibrate geometric distortion and pixel scale. Search blind in longitude at the expected radius. Recover Ophelia and Bianca (and Cordelia where feasible) without supplying their longitudes to the search, checking identifications against Horizons afterwards. Bright moons used as anchors cannot count as controls. Require the correct direction, recovery within 1° of the known tracks and a coherent positive image in disjoint exposure halves. Inject moving point sources spanning 2–10% of Ophelia in real backgrounds. Test displaced phases and wrong rates, including structured background at the same radius.
2. **Clock.** Detect Uranus XXVIII in both targeted runs at ≥5 empirical local noise scales in each stack, positive in both halves, with a radially plausible path between Ophelia and Bianca. Check competing peaks over the whole annulus, diffraction spikes, ring edges, persistence, and a static sky source. Fit an equatorial circular orbit and compare low-eccentricity and inclined alternatives. Keep all turn counts in 891–901°/day and report the degeneracy. Estimate uncertainty from independent exposure and visit blocks, including the larger of formal and reference residual floors. No unique orbit from two phase measurements alone.
3. **Reserve.** Record predicted positions and the phase search width before opening any validation images. First use [linearity program 8975](https://www.stsci.edu/jwst-program-info/download/jwst/pdf/8975/), observations 5–8 in October 2026 (F140M, two detector modules). Auxiliary epochs are 2739 F140M/F210M 2023, 2768 F182M/F210M 2024, 6379 observation 2 shorter bands, and 8975 observations 1–4 near the October 2025 run. Assess coverage, usable depths and trails. Long-wave frames are excluded from the primary test because of larger PSF and a different unknown reflectance. Do not use a failed sensitivity control as evidence of disappearance. A repeated position at ≥4 local noise scales, positive in independent halves, family tail <0.01 under same-radius translations of the **whole forecast grid**, and track preference over static and artifact rivals is required. For a unique cycle count require Δχ² > 16 against every other retained solution with realistic center, timing and orbital-model errors. Multiple epochs on one telescope vary time, wavelength and detector, not all systematics. Check independent archival astrometry if available.
4. Report every attempted epoch. Apply a full priority audit before describing an advance. A discovery-run remeasurement alone is not the result. If a defensible new prediction or extension cannot be made, log the limit and move on.

## 2026-12-29 UTC · Control search before scoring the 56,250 km annulus

URA184 positions of seven bright moons give offsets differing by many pixels across the same image, so we used the allowed ring centering alone. The dense inner bands and the alpha/beta blend independently trace the first azimuthal harmonic of the center error. They agree within about 0.25 pixel. No benchmark moon participates. Search radial offsets −800 to +800 km in 200 km steps and every 0.2° for each of three control radii. Gaussian smoothing along the expected trail, direction from the negative IAU pole, Uranus light-time-corrected TDB, longitude zero on the ICRF ascending node. Group means are emission MJD 60708.06806215 and 60955.26506197.

| Nominal radius (km) | February peak (halves, degrees) | October peak (halves, degrees) |
| --- | --- | --- |
| 49,751.7 | 352.0 (352.2, 352.0) | 291.0 (291.0, 291.0) |
| 53,763 | 293.2 (292.4, 293.8) | 196.2 (195.8, 196.8) |
| 59,166 | 266.6 (266.6, 266.6) | 201.4 (201.4, 201.4) |

The peak longitudes above come from the images. No Horizons tracks for these three bodies entered this search. These are initial peaks, not precision centroids. Next compare with Horizons and test the injection response before opening the target search. The Horizons kernels already include JWST measurements. This is a blind recovery test of our measurement process, not independent discovery evidence.

### Calibration before the target scan

The blind recoveries are not all successes against the chosen reference. The median signed URA184-minus-peak phase differences for Cordelia, Ophelia and Bianca were −176.8°, +153.5°, −0.16° and −179.9°, +169.7°, −0.27°. Only Bianca passes both times against Horizons. The disagreement is not a common rotation. As an alternative check after this failure, use [French et al. 2024, Tables 18–19](https://arxiv.org/abs/2401.04634) at the same node and epoch 1986 Jan 19.5 TDB. The tabulated HST-based rate of 956.418293°/d with 298.08° initial longitude gives Ophelia 293.41°, 197.14°, within 1° of both peaks even ignoring its eccentricity. Their own ring-mode rate gives 294.99°, 198.75°, outside the tolerance. For Cordelia, 70° and 1074.522858°/d predict 347.31°, 286.13°, missing by nearly 5° but matching the change to 0.2°. Report this as a failed absolute calibration for Cordelia and a reference-dependent pass for Ophelia. No rotation correction, no assertion that the Horizons gate passed. Continuing is a documented relaxation of the reference check. The planet center comes independently from the rings, and the non-discovery data still have to recover the moon unaided.

We inserted 36 artificial trails spaced 10° apart at 56,250 km at each level before forming the temporal medians. Effective Gaussian core/halo σ = 0.78/1.8 pixels, 80/20 flux, 15 points with quadratic ramp weighting, actual geometry. The reference 26 DN/s is the approximate five-pixel-radius residual sum around Ophelia in the rate products, not absolute flux. Jump rejection and saturation act upstream. At 2/5/10% of that scale the true-coordinate ≥5-scale and two-positive-half counts were 5/36, 36/36, 36/36 in February and 2/36, 35/36, 36/36 in October. Unmodified backgrounds pass at 0/36 and 1/36. The latter may include the real moon. These are sensitivity checks, not a blind-search error rate. Search 56,150 ± 1,200 km by 150 km, 891–901°/d by 1°/d, 0.2° longitude. Report all competing peaks and the wrong directions. No validation images have been opened.

## 2026-12-29 UTC · Lock before any reserve image

The 2025 peaks clear the discovery thresholds in both halves of both visits. At the strongest grid settings February gives 33.8 scales at 57.4° (half scores 27.1 and 18.9), October 29.0 at 71.8° (19.2 and 19.4). All 16 exposure sums are positive. Next isolated maxima at the same rates are 4.9 and 3.7. A stationary position in the Uranus frame scores at most 6.6 and 4.1, the reversed track 3.9 and 4.2. These local standardized scores are not Gaussian discovery significances.

Two-dimensional peak fits per ten-integration exposure give central longitudes 57.37° and 71.73°. They imply seven possible whole-turn counts over 247.197 days. The within-visit slopes (~894 and ~895°/day) and radii near 56,200 km favor the middle of the range but are insufficient for a unique count. No solution removed. The design comparison against an orbit with a small eccentricity comes after the independent test.

| Extra whole turns | Rate (°/day) | Circular radius (km) | 2026 longitude (°) | East, north (arcsec) |
| ---: | ---: | ---: | ---: | --- |
| 612 | 891.33104 | 56,347 | 264.00 | −0.155, −4.119 |
| 613 | 892.78737 | 56,286 | 76.63 | +0.668, +4.072 |
| 614 | 894.24370 | 56,225 | 249.26 | −1.169, −3.958 |
| 615 | 895.70003 | 56,164 | 61.89 | +1.650, +3.779 |
| 616 | 897.15636 | 56,103 | 234.53 | −2.102, −3.537 |
| 617 | 898.61269 | 56,042 | 47.16 | +2.518, +3.238 |
| 618 | 900.06901 | 55,982 | 219.79 | −2.893, −2.887 |

Reception MJD 61321.11000 TDB. Use forecast.py for each integration, including the older visits. Compare the signed, local-noise-standardized moving stack at each predicted center. Fit a peak within ±3° and ±500 km for position only. For example e=0.003 would give a 0.34° equation of center and up to ~1.7° drift from a two-epoch extrapolation. Repeat at ±7° as a stress check only. Compute the tail by rotating all seven central tracks together in 0.1° steps, including coincidences with genuine sources. Report the effect of allowing a phase search separately. If the best position misses the central test, an off-center recovery is only a lead unless a different epoch independently tests a revised prediction. Split October 2026 by modules A/B. For the other epochs split by time. No pooling away a failure. For the 900-group linearity subarrays use time slices of the ramps to avoid the full ~23-pixel trail and to remove the fixed rings. Compare with standard whole-integration rates. Neither processing is an independent confirmation of the other.

### Secondary dynamical prediction · before inspecting any reserve track score

The calibration read blocks and ancillary exposures are being retrieved. We inspected registration, noise and coverage only. Add a secondary check motivated by the exposure-to-exposure trend of radius and longitude in February. Fit an equatorial circular orbit, then a first-order epicycle with apsidal precession, then also the vertical oscillation with nodal regression. For prediction allow 110 km per coordinate per exposure and 90 km common per visit (near 0.25 and 0.20 detector pixel respectively, to be checked against actual residuals). The full fit gives nearly equal costs at 614 and 615 turns (10.09 and 9.53 for 26 residual degrees of freedom), so keep every solution. Relative to the circular predictions at MJD 61321.11, offsets in ascending turn-count order are +0.27°, +0.18°, +0.66°, +0.31°, +1.13°, +0.43° and +1.64°. Test these forecasts as well as the primary table. A disagreement with the circular forecast must remain visible. This is a model sensitivity, not another independent experiment.

The priority search turned up [Jiménez Alba (22 Dec 2026)](https://doi.org/10.5281/zenodo.25512386). His report and scripts credit Perelman on URA184 and already recover the moon in October 2025. His 14 possible counts include ours. His astrometry of other moons uses the same calibration program. The test here is the **specific** track of Uranus XXVIII in those data and in earlier images. Horizons calls the moon 75052, not 728.

## 2026-12-29 UTC · Unsealing and sensitivity

**What the log establishes.** In our recorded commit sequence, design f6e8563 preceded image work, 261efbc held the control peaks, 0763898 recorded failed references and injections, bcce978 fixed the seven forecasts and 6bacedb added the dynamical forecast. This records our sequence, without an independent timestamp audit of access. The earlier estimate for brightness was high. CBET gives 0.070 ± 0.010 µJy. The relevant [French et al. tables](https://arxiv.org/abs/2401.04634) are **19–20**. The reference change for Ophelia is retrospective. No claim that the original calibration gate passed.

The compact search replay standardizes each radius separately. At the best rate outside ±5° from the winner, the strongest other peaks are 4.88 and 3.70. Searching all 11 rates there gives 6.10 and 3.77. In the final per-radius replay, reversed motion has maxima 3.92 and **3.45**, superseding the preliminary October 4.2 above. A nearby 920°/day trial still reaches 10.98 and 14.47. A short arc can detect motion much better than it measures a period. Fitted in-visit rates for February and October 2025 and October 2026 are 893.66, 894.98 and 894.82°/day. The 2026 centroids already use motion compensation.

### Every later test, including older light

| UTC date / observations | Filter(s) | Used / detector products | 614 score | First / second | Seven-track rotations ≥ best / 3,600 |
|---|---|---:|---:|---:|---:|
| 6 Feb 2023, 2739/3 | F140M | 4/16 | 0.65 | 1.11 / 0.02 | 1,644 |
| 4–5 Sep 2023, 2739/11 | F140M, F210M | 20/80 | 1.50 | 1.25 / 1.27 | 2,438 |
| 6 Feb 2024, 2768/1 | F182M, F210M | 5/40 | 1.33 | 1.41 / insufficient coverage | 1,938 |
| 7 Feb 2024, 2768/2 | F182M, F210M | 5/40 | 1.60 | 0.98 / 1.45 | 750 |
| 7 Feb 2024, 2768/3 | F182M, F210M | 6/40 | 1.65 | 0.19 / 1.68 | 1,289 |
| 2 Feb 2025, 6379/2 | F070W, F115W, F150W | 6/6 | 6.56 | 6.31 / 3.08 | 10 |
| 6 Oct 2025, 8975/1–4 | F162M | 10/40 | 4.40 | 3.48 / 3.22 | 8 |
| **8 Oct 2026, 8975/5–8** | **F140M** | **10/40** | **11.59** | **9.16 / 7.31** | **3** |

The last column ranks the best **central** prediction even when 614 loses. A product is one detector and exposure. Halves are chronological by product, except the last row uses modules. Multiple 2025 tracks overlap in the short auxiliary arcs. They support the signal but do not uniquely count turns. None of the 2023–24 results warrants a precovery or disappearance claim. The 2024 registration cut (absolute first-harmonic residual components below 150 km in both inner bands) is post hoc. Restoring the eight excluded entries gives insufficient coverage for 614 on the first two subsets and 1.91 on the third.

Of [318 products](products.csv), 182 miss the region by the pointing test. A further 40 leave less than 100 pixels along an axis in the cutout and six fail ring centering. There are 16 discovery/follow-up, ten reserve and 56 retained auxiliary products. This is the specified short-wave sample. No completeness claim for other targets, bands or serendipitous fields.

### Can the result be an artifact?

- At the predicted coordinate, 7, 10, 0, 0, 10, 1, 10, 10, 0 and 10 slices contribute. The one-slice edge exposure contributes only to the score. Each panel B strip uses three independent exposures. A second reduction differences the first and last fifths of each read block, then uses a 2.2-pixel aperture with local background. Scores 5.52, 5.76 and 2.70 (all, A and B). These are shared photons. Whole-integration RATEINTS with spatial filtering and trail averaging yields −0.39, −0.69 and −0.09. Temporal background subtraction as well as smear changes, so the comparison cannot isolate which improvement matters most.
- For each trial rate, allowing any longitude at the same radius gives peak scores 3.46, 2.88, 2.80, 2.99, 11.85, 3.56, 3.72 at 0, −896, 810, 860, 894.244, 930 and 1,000°/day. This diagnostic uses a different angular grid origin. The observed endpoints after including planetary motion are 8.56″ apart on the sky. A fixed field star cannot produce the complete track. A ring-fixed knot also fails. A compact concentration orbiting with the moon could follow it.
- We used the frozen ±3°/±500 km neighborhood for a positional check. The subsequent per-exposure centroid estimator is more local (bounded within about ±1.4° and ±1,200 km in radius in 2026). It cannot find an alternative on the far side of the planet. The whole-circle score must therefore come first. The additional counts 606–611 and 619 give central scores +0.30, +1.13, +0.03, +0.29, −0.68, +0.33 and −0.40. Added after learning of the wider grid, they do not enter the original seven-track rank.
- CBET lists ten positions from the same February images. Reading the RA column as sky-plane east gives 139 mas median discrepancy, multiplying it by cos δ gives 50 mas, or 20 mas after fitting a constant translation. These are convention checks, with no change made to the fitted positions. Independent absolute pointing is still desirable.

### Motion and model limits

The geometry uses km, TDB days, ICRF east and north, and angular momentum toward RA 77.311°, Dec +15.175°. Longitude starts at the ascending node on the ICRF equator. For each exposure fit a Gaussian plus plane in a patch moving at the search rate. The 2025 alternative smoothing changes the six-parameter period from 34,782.4576 to 34,782.4590 s. A common ±10.74 s read-timing shift in 2026, as large as a full-frame read, moves it by ±0.0069 s. We did not correct individual row readout phase.

Use GM = 5,793,950.61 km³/s², equatorial radius 25,559 km, J₂ = 0.003341 and J₄ = −0.0000304 in the joint fit. The prespecified circular grid used J₂ = 0.00334 alone. The six free parameters are reference longitude, accumulated phase correction, and two components each of eccentricity and tilt. Linearized epicycles give radial and vertical motion. The period is the inverse **mean longitude** rate, not the radial oscillation period. Trial fits for competing counts allow ±5° in phase, ±8° in differential phase, ±0.02 per eccentricity component and ±0.035 radians per tilt component. Even without bounds on the nearest same-side rivals, 612 and 616 cost 180.91 and 171.80 under 500 km errors. That extrapolation tests flexibility, not the validity of the linearization at large eccentricity.

Treating the 22 exposures as independent except for a common shift on each date gives nominal period error 0.0047 s. Doubling the two terms gives 0.0095 s, using 500 km for each gives 0.0216 s. The adopted ~0.03 s scale covers the shifts from dropping any **whole date** under the three orbit models. With only three campaigns we cannot calibrate long-term coverage. No change of period or interaction with a particular moon is measured.

### A falsifiable prediction

Use λ = 57.36753° + 894.24388394° × (t − 60708.06806214727), reduced modulo 360°, for mean longitude. Here t is **emission MJD TDB at Uranus**. Digits preserve the numerical fit over thousands of turns. Convert from observation time using observer-specific light time before using this relation. Project through the viewing geometry and include the periodic terms in [orbits.py](orbits.py) for comparison with a detector.

| Emission MJD TDB | Low-e, tilted mean longitude | Doubled-error scale | Circular fit |
|---:|---:|---:|---:|
| 61500 | 117.659° | 0.146° | 117.722° |
| 61600 | 262.048° | 0.169° | 262.123° |
| 61700 | 46.436° | 0.192° | 46.524° |

These scales propagate fitted phase and rate covariance only. Search several degrees either side to allow for periodic terms, absolute orientation and mutual perturbations. Repeated displacement on a new well-centered arc would falsify this extrapolation. A specialist should test a full interacting fit against the discovery team's positions before adopting an operational ephemeris.

### Priority and scope · 29 December 2026

We checked S/2025 U 1, S/2025 U1, Uranus XXVIII, 75052, associated programs and inner moons. The arXiv search included Uranus and Uranian submissions from 29 November through 29 December, and [Xavier et al. v2](https://arxiv.org/html/2608.16078v2) including Table 4 and §5. [CBET 5593](https://www.cbat.eps.harvard.edu/iau/cbet/005500/CBET005593.txt), the numbering circular and 9482 establish prior discovery and follow-up. The December Zenodo search identified the [earlier ephemeris critique](https://doi.org/10.5281/zenodo.24730281) and [Jiménez Alba's archive](https://doi.org/10.5281/zenodo.25512386). We checked the latter's bundled REPORT.md and turn-count table. Its 2026 astrometry of other satellites uses 8975. We do not claim first use of that program.

OpenAlex API calls hit a shared quota, supplementary web searches did not resolve priority. Direct Strasbourg name endpoints were unavailable. The SIMBAD mirror returned no object in a 10″ cone near 50.55534°, +18.26437°. We also checked VizieR via Harvard and VSX by name and field. A fixed sky cone can flag a contaminant but cannot establish priority for a moving satellite. In particular, the [JPL meeting contribution](https://baas.aas.org/pub/2026n7i105p01) could preempt this result. **Priority unresolved.** A short orbital-measurement note would require an independent ramp reduction, comparison with that solution and perturbation modeling. No submission or outreach.
