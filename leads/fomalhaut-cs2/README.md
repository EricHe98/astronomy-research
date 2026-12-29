# Fomalhaut cs2 · Suggestive Webb counterpart, motion inconclusive

A faint spot appeared near Fomalhaut in 2023. Two years later, **both Webb views peak where the spot was expected to move**, but the signal depends on how we subtract the glare. In the strongest reduction, each view helps clean the other. Split the exposures into two groups that share no images and neither group recovers a standout spot. This is a lead for another observation.

[Kalas et al.](https://doi.org/10.1126/science.adu6266) discovered the spot, **cs2**, with Hubble and reported a tentative second position in 2024. It could be debris from a collision. How long such debris stays visible matters for estimating how often collisions happen. **If Webb saw the same object**, it moved about 1.5 ± 0.3 Earth–Sun distances north in projection. That error assumes a real compact source and omits the possibility that glare produced the peak.

**What was independent?** The trajectory follows the published positions. Our branch recorded the search area before this reduction. The [earlier study in #65](https://github.com/EricHe98/astronomy-research/pull/65) had already examined the same 2025 observations. Its fixed Hubble and Webb mosaic tests failed. Our Hubble test also fell short (11/654 comparison searches as high) and extra Webb programs did not confirm the source. The strongest Webb statistic came after inspecting the images. The orbit and the collision interpretation remain **inconclusive**. The observing teams planned this follow-up and priority for a later position remains unresolved.

![Hubble shows the original spot below the predicted circle. Both Webb views peak at the prediction and the weaker Hubble follow-up peaks nearby. The motion plot compares a circular orbit, the published trend and no motion. A large spurious signal stands out at only one Webb angle.](cloud.png)

*The same patch of sky at the same scale in A–D. Color measures local contrast, not brightness or Gaussian significance. In E, the square is the published tentative position. The open circle is our weak Hubble result. Only the 2023 discovery and tentative Webb diamond set the conditional velocity. The shaded band propagates the published errors. In F each grey point maximizes the weaker angle in a different comparison region. The orange cross maximizes the sum. The triangles and square show the same predicted position after changing the subtraction.*

## What changed

Offsets are east and north of the star in milliarcseconds (mas). One mas is 0.007704 astronomical units (au) here. Errors include working allowances for registration.

| Measurement | Prior work or prediction | This reduction |
|---|---|---|
| September 2023, Hubble | [Kalas et al., Tables S2–S4](https://arxiv.org/abs/2512.15861) give (−9588 ± 25, +8415 ± 21) including systematics | (−9603 ± 25, +8422 ± 25), strongest of 2,964 local maxima in the search annulus, same photons |
| September 2024, Hubble | (−9600 ± 26, +8525 ± 22), one telescope angle, tentative | No secure recovery. All five combined images flag the central pixel |
| 12–13 July 2025, Webb | Straight extrapolation (−9610, +8619), about 47 mas north uncertainty | **(−9595 ± 30, +8616 ± 30)** interpolated from the combined peak |
| 7 August 2025, Hubble | (−9611, +8627) | (−9655, +8598), illustrative ±42 per axis, **suggestive** |
| 14 July 2026, Webb | (−9623, +8732) | One public F090W angle, −0.08 ± 0.26 µJy at the prediction, inconclusive |
| Relative motion | Published positions imply (−12, +112) mas/yr over 357.7 days | **(+4 ± 22, +107 ± 22) mas/yr** over 663 days without using the tentative 2024 point in the fit |

| Physical quantity | Value and interpretation |
|---|---|
| Stellar distance, age, mass | 7.704 pc (25.1 light-years), about 440 million years, 1.92 solar masses, following Kalas et al. |
| Projected distance from star | 98.4 au in 2023, or about 135 au if in the plane of the main belt |
| Displacement | (+8, +194) ± 39 mas per axis. Projected speed **3.9 ± 0.8 km/s** conditional on association |
| Speed comparison | A circular orbit at 98.4 au would have speed 4.16 km/s. This compares projected quantities with a reference orbit. Depth and radial velocity are missing |
| Eccentricity | Kalas et al. reported a median 0.66 with 95% range 0.16–0.91. Our short arc does not require a high eccentricity |
| Nature of the source | The photometry measures a compact scattering candidate. It does not give a dust temperature, impactor mass or expansion rate |

## How the check works

**Hubble.** We registered the hidden star by its diffraction spikes, subtracted other orientations of the telescope to suppress starlight and searched 10–15″ from the star. With identities known but positions withheld from peak ranking, the original [Fomalhaut b](https://doi.org/10.1126/science.1166609) (cs1) ranked second in 2012 and cs2 ranked first in 2023. We then locked the reduction. In six new visits the score was 2.47 at the predicted location and 3.36 at the local peak. Repeating the entire position search elsewhere gives (11 + 1)/655 = 1.83%, above our 1% cutoff. A different reference library helps, stricter pixel masking hurts. At the discovery flux, recovery in these visits fell from 72/114 compact artificial sources to 21/105 broader ones.

**Webb.** The telescope rotated about 6°, moving the expected spot by about 44 detector pixels. For each filter and angle we fit a small source in five slightly offset images, using the other angle to estimate the stellar background at the same detector locations. This correlates the two scores. We excluded detector strips from their own noise training. We searched 143 positions from the old location to the forecast with a 150 mas margin. Off-source trials repeat this whole search on the same sky maps.

| July 2025 score | At forecast | Comparison regions at least as high as our best position |
|---|---:|---:|
| F090W alone, original filter | 3.98 | 9/179 |
| All four filters, both angles, uncapped | 6.48 | 8/167 |
| Same sum, each channel limited to ±4 | 6.48 | 1/167 |
| Weaker of the two capped angle scores (5.03 and 4.14) | 4.14 | 0/167 |

The uncapped search is vulnerable to single bad samples. Capping changes no channel at the prediction. One strong diffraction feature still beats the sum. No other position among 67,097 fully covered cells beats the weaker-angle score, but neighboring cells are correlated. The finite comparison floor is 1/168. **This retrospective ranking cannot supply a false-alarm probability** for the several reductions tried. Simple image differences were much less convincing. The additional F200W forecasts [all failed](JOURNAL.md#independent-f200w-checks).

### Does the signal survive without shared exposures?

We repeated the four-filter search three ways. First we fit each camera angle without using the other to subtract glare. Then we restored that subtraction but used only exposures 1, 3, 5 or only 2, 4 at both angles. These small telescope offsets are called dithers. The groups fit separate science exposures but share the field-star registration, instrument and sky.

| Retrospective reduction | Weaker angle at forecast | Best nearby | Comparisons as high as best | Median injected flux recovered across channels |
|---|---:|---:|---:|---:|
| All five, opposite angle as reference | 4.14 | 4.14 | 0/64 | 68–80% |
| All five, no opposite reference | 0.26 | 1.25 | 43/64 | 60–80% |
| Dithers 1, 3, 5 | 1.24 | 1.41 | 30/64 | 61–80% |
| Dithers 2, 4 | 1.07 | 1.24 | 44/64 | 65–81% |

All four rows use the same 135 covered cells and 64 complete comparison regions. Fewer images mean lower sensitivity. To check how much that matters, we inserted a measured star at 125 other positions before subtraction. Of 113 sites with all four measurements, 76 had a full-data score at least as high as the candidate. **None of those 76 fell as low as the candidate in all three checks.** This makes a compact-source explanation less secure. It is a retrospective stress test of one brightness and profile, without a calibrated probability for a real extended cloud.

Every 0.90 µm sample in the fit has a saturation flag. [Earlier unsaturated reads can still yield a rate](https://jwst-pipeline.readthedocs.io/en/latest/jwst/ramp_fitting/description.html). Dropping that filter entirely gives a weaker-angle score of 2.93 at the forecast and 3.31 nearby, still above all 168 eligible searches. The shortest band alone cannot account for the full result.

### Conditional flux estimates

| July 2025 filter | Angle 1 / 2 at the forecast (µJy) | Mean ± working error (µJy) | Uncapped comparison count |
|---|---:|---:|---:|
| F090W | 0.272 / 0.354 | 0.313 ± 0.096 | 9/179 |
| F140M | 0.079 / 0.161 | 0.120 ± 0.046 | 6/177 |
| F182M | 0.101 / 0.014 | 0.058 ± 0.045 | 102/174 |
| F210M | 0.129 / 0.042 | 0.085 ± 0.046 | 27/169 |

These forced estimates use the response to an actual field star inserted at 125 other locations. The error takes the larger of propagated local noise and half the angle difference, then adds throughput scatter and a 15% profile allowance in quadrature. Fully correlated noise would raise the first two errors to 0.124 and 0.052 µJy. The 2023 optical measurement was 24.67 ± 0.15 Vega mag (about 0.39 µJy). The bandpasses and dates differ. A fading rate or a dust color would be premature.

## What could overturn this

1. **A residual from the star.** The strongest objection is the freedom to choose the Webb subtraction after inspection. The published trajectory predicted the peak and changing the camera angle moved it on the detector. Still, both angles share background information. The split tests above are why we lowered the identification from probable to suggestive.
2. **A registration error.** We allow 25 mas per Hubble coordinate and 30 mas for Webb, including a single field reference and the extrapolated position of Fomalhaut outside the Webb chip. With 50 mas per epoch a fixed source would be only 2.75 combined errors away. The error budget is conditional on measuring the same knot of light in both bands.
3. **A different trajectory.** Re-anchoring each path to our 2023 position gives the following geometric distances from Webb in units of 39 mas. A distant stationary background source misses by 18.7, a source fixed relative to the star by 5.0, the best outward straight radial track by 3.9 and the opposite circular direction by 8.6. The published slope misses by 0.81 and a northward circular belt orbit by **1.46**. These are distances, without orbital prior weights or a penalty for uncertain model parameters. The belt itself is [mildly eccentric](https://arxiv.org/abs/2509.02884). We cannot reject belt-like motion.

A deeper image could decide this. Light farther north in separately reduced visits would support motion. A spot at the original position alone would challenge it. A blank field could reflect fading or glare, so recovery tests at the relevant flux are essential. At MJD 61242 (21 July 2026), straight continuation predicts (−9591, +8726) ± 49 mas per axis versus (−9618, +8641) for the circular comparison. The 85 mas north difference alone would still fall short of a decisive orbital test. [Hubble 17766](https://www.stsci.edu/hst-program-info/download/hst/pdf/17766/) covered this period and was exclusive at the archive check. We have not inspected those images. Keep the [earlier optical forecast](https://github.com/EricHe98/astronomy-research/blob/e0cd5025032cbb89f8dcd72013d183376de6e765/leads/fomalhaut-cloud/JOURNAL.md#prospective-check-for-go-17766) at (−9652, +8678) mas for MJD 61244.28 as a separate test. Score both forecasts before searching nearby.

[Research record and priority checks](JOURNAL.md) · [Offline replay and archive provenance](REPRODUCE.md)

## External Handoff

1. Paul Kalas and the UC Berkeley Fomalhaut team could compare with STIS 17766 at the forecast position.
2. The JWST 9079 and 12578 teams could check the two detector locations with independent stellar subtraction.
3. The NIRCam instrument team at STScI could assess differential distortion between the source and reference star.
4. Charles Beichman’s and Markus Janson’s teams could test their F200W data with dedicated reference stars.
5. Arin Avsar’s group at Arizona could use the longer visibility interval in collision models if the association holds.
