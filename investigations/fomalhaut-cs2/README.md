# Fomalhaut’s second dust cloud probably moved north

**Probable counterpart and motion.** A faint spot first seen beside Fomalhaut in 2023 appears in Webb images nearly two years later, about **1.5 ± 0.3 Earth–Sun distances** farther north on the sky. The light may be debris from a collision between bodies too small to see individually. How long such debris stays visible matters for turning two sightings into a collision rate. We can test the path much better than the cause.

[Kalas et al.](https://doi.org/10.1126/science.adu6266) discovered the second source, **cs2**, with Hubble and reported a tentative second position in 2024. From those positions we wrote down where to look **before** opening the 2025 images. Webb took two views at different angles. Combining four colors, the brightest spot in the search lands on the predicted grid cell in both. A detector blemish would have to follow the rotating sky. We can also recover a fainter spot nearby in later Hubble data.

**The original Hubble test fell short.** Eleven of 654 comparison regions did as well. Webb’s most persuasive check, requiring the spot to stand out at *both* angles, was devised after inspection. The angles share a subtraction method and neither extra Webb program confirmed the source. These limitations keep the identification at **probable**. The orbit and the collision interpretation are **inconclusive**. The observing teams had explicitly planned this follow-up. Priority for a published later position remains unresolved.

![Hubble shows the original spot below the predicted circle. Both Webb views peak at the prediction and the weaker Hubble follow-up peaks nearby. The motion plot compares a circular orbit, the published trend and no motion. A large spurious signal stands out at only one Webb angle.](cloud.png)

*The same patch of sky at the same scale in A–D. Color measures local contrast, not brightness or Gaussian significance. In E, the square is the published tentative position. The open circle is our weak Hubble result. Only the filled points set our velocity. The shaded band propagates the published errors. In F each grey point maximizes the weaker angle in a different comparison region. The orange cross instead maximizes the sum.*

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

| July 2025 filter | Angle 1 / 2 at the forecast (µJy) | Mean ± working error (µJy) | Uncapped comparison count |
|---|---:|---:|---:|
| F090W | 0.272 / 0.354 | 0.313 ± 0.096 | 9/179 |
| F140M | 0.079 / 0.161 | 0.120 ± 0.046 | 6/177 |
| F182M | 0.101 / 0.014 | 0.058 ± 0.045 | 102/174 |
| F210M | 0.129 / 0.042 | 0.085 ± 0.046 | 27/169 |

These forced estimates use the response to an actual field star inserted at 125 other locations. The error takes the larger of propagated local noise and half the angle difference, then adds throughput scatter and a 15% profile allowance in quadrature. Fully correlated noise would raise the first two errors to 0.124 and 0.052 µJy. The 2023 optical measurement was 24.67 ± 0.15 Vega mag (about 0.39 µJy). The bandpasses and dates differ. A fading rate or a dust color would be premature.

## What could overturn this

1. **A residual from the star.** The strongest objection is the freedom to choose the Webb subtraction after inspection. The published trajectory predicted the peak and changing the camera angle moved it on the detector. Still, both angles share background information. An independent extraction that loses the peak or finds repeated two-angle artifacts would demote the identification.
2. **A registration error.** We allow 25 mas per Hubble coordinate and 30 mas for Webb, including a single field reference and the extrapolated position of Fomalhaut outside the Webb chip. With 50 mas per epoch a fixed source would be only 2.75 combined errors away. The error budget is conditional on measuring the same knot of light in both bands.
3. **A different trajectory.** Re-anchoring each path to our 2023 position gives the following geometric distances from Webb in units of 39 mas. A distant stationary background source misses by 18.7, a source fixed relative to the star by 5.0, the best outward straight radial track by 3.9 and the opposite circular direction by 8.6. The published slope misses by 0.81 and a northward circular belt orbit by **1.46**. These are distances, without orbital prior weights or a penalty for uncertain model parameters. The belt itself is [mildly eccentric](https://arxiv.org/abs/2509.02884). We cannot reject belt-like motion.

A later position matters more than a more elaborate fit to this arc. At MJD 61242 (21 July 2026), straight continuation predicts (−9591, +8726) ± 49 mas per axis versus (−9618, +8641) for the circular comparison. The 85 mas north difference alone would still fall short of a decisive orbital test. [Hubble 17766](https://www.stsci.edu/hst-program-info/download/hst/pdf/17766/) covered this period and was exclusive at the archive check. We have not inspected its images.

[Research record and priority checks](JOURNAL.md) · [Offline replay and archive provenance](REPRODUCE.md)

## External Handoff

1. Paul Kalas and the UC Berkeley Fomalhaut team could compare with STIS 17766 at the forecast position.
2. The JWST 9079 and 12578 teams could check the two detector locations with independent stellar subtraction.
3. The NIRCam instrument team at STScI could assess differential distortion between the source and reference star.
4. Charles Beichman’s and Markus Janson’s teams could test their F200W data with dedicated reference stars.
5. Arin Avsar’s group at Arizona could use the longer visibility interval in collision models if the association holds.
