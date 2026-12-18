# Suggestive — A faint moving source may still be visible at the detector edge

**Maintainer’s brief · Suggestive · Research record · 18 December 2026**

A dot previously seen in two infrared filters may still be visible in a third as it leaves the camera. Following the predicted motion brings out a faint signal in both six-image halves. If it belongs to the same object, it lengthens the observed track from 6.59 to 9.72 hours.

**Why stay cautious?** A stationary blemish near the detector edge is the biggest concern. Following the moving path beats holding still by only 2.24 times the scatter seen in nearby comparisons. Next, two plausible paths differ by barely a pixel. A specialist would want a new observation away from that edge before using this as another position or measuring the object’s colour.

![Two six-exposure detector images and a stack aligned with the predicted motion of NMSR08](evidence/nmsr08_f158_motion.png)

At the filter change NMSR08 was predicted to be about 12 pixels from the edge of WFI09. The first two panels show the same small patch of the detector, with the left edge at column zero. The circles mark where the moving source was expected in each half. Red means more light than in a later reference image. The third panel follows the predicted motion across all twelve exposures. The brightest region is slightly left of center. Individual images are noisy, so the quantitative checks below matter more than the visual impression.

## What was known

David Jiménez Alba’s [Roman commissioning analysis](https://skydex.org/roman-1083-13-ultrafaint-tnos) identified NMSR08 in the ecliptic field. The [original table](https://github.com/Belzedar94/roman-day1-13-ultrafaint-tnos/blob/c43dc3a92f723a60b6e118a5328cca742ecb4a58/data/ROMAN_ALL18_NOVEL_CATALOG.csv) lists it as a two-band candidate with an F158 score of 0.0. The [astrometry table](https://github.com/Belzedar94/roman-day1-13-ultrafaint-tnos/blob/c43dc3a92f723a60b6e118a5328cca742ecb4a58/data/roman_13_novel_astrometry.csv) gives two F146 and two F106 positions. A zero in the catalog cannot tell us whether the source emitted light in F158.

We used those four positions to calculate two [example trajectories](README.md) before extracting F158 pixels. The outer orbit fits the earlier positions better, so we chose its path for the primary test. On that path the source moves from x = 11.55 to x = −16.15 pixels across the visit. Its predicted center is on the detector in 20 of 48 images. The inner example gives 22. Only the first 12 keep both centers at least five pixels inside the detector. Applying the same margin to both paths avoids selecting images according to their brightness.

## Prior work and new measurements

The first column of numbers comes from the [published NMSR08 row](https://github.com/Belzedar94/roman-day1-13-ultrafaint-tnos/blob/c43dc3a92f723a60b6e118a5328cca742ecb4a58/data/ROMAN_ALL18_NOVEL_CATALOG.csv). The new scores compare the moving track with 92 nearby tracks. The two scoring systems have different denominators. Their numerical difference cannot measure an increase in significance.

| Quantity | Earlier analysis | This extraction |
|---|---:|---:|
| F146 score | 19.6 | 23.90 from 24 exposures |
| F106 score | 8.0 | 19.98 from 48 exposures |
| F158 score | 0.0 | 7.59 from 12 of 48 exposures |
| Time spanned | 6.59 h from four astrometric positions | 9.72 h to the mean time of the candidate F158 signal |

The extension is conditional on association. It does not turn the F158 stack into a fifth position with the precision of the four published measurements.

## Physical parameters

| Quantity | Value | Basis |
|---|---:|---|
| F146 apparent magnitude | 27.89 AB | Published catalogue |
| Example heliocentric distances | 13.02 / 50.12 au | [Inside / outside solutions](evidence/orbit_compatibility.json) |
| Example eccentricities | 0.395 / 0.250 | Same two solutions, neither unique |
| F158 fitted excess | 0.048 µJy | Outer path, control scatter 0.0063 µJy |
| F158 centroid offset from outer path | (−0.72, −0.12) pixels | Late-reference stack, pair-deletion scatter (0.29, 0.17) pixels |

## Methods

We adapted the principle of [digital tracking](https://arxiv.org/abs/1508.01599) to two paths fixed from earlier filters. We measured brightness along each path, without searching the new frames for the best trajectory.

We projected both orbit examples onto each WFI09 frame and required both centres to clear the detector edge by five pixels. After quality masking and subtraction of frame and temporal medians, we fitted a Gaussian with width 1.2 pixels and constant background in an 11 × 11 pixel window. The [planned comparison](EDGE_TEST.md) repeated this measurement in two six-frame halves and along parallel control tracks. A second extraction used the last 16 images as a stationary reference, then compared the actual, fixed and reversed tracks using apertures. All checks reuse this one night.

## Error budget and review status

The measured 0.048 µJy excess has a local scatter of 0.0063 µJy on one fit scale. No parallel comparison matched the main score in 92 trials. The finest rank available is 1/93, with overlapping noise sources. The trajectory choice changes the score from 7.59 to 5.02. Neither the track error nor persistent edge structure is covered by the local scatter.

A recovery note for *Research Notes of the AAS* would need independent astrometry and an edge-calibrated flux scale. A larger test should start with every predicted edge crossing, including known objects and blank tracks. This one selected crossing gives no recovery fraction.

This review applies the later reporting standard retrospectively. No pre-observation science or story score is claimed.

## What the detector recorded

We subtracted the light that stayed at each detector position and measured the remaining brightness along each path. We repeated the measurement at 92 nearby positions shifted parallel to the detector edge. The score below expresses the excess over the typical comparison path in units of their robust scatter. The comparison paths are correlated, so **7.59 is a contrast score**, with no conversion to a Gaussian detection significance.

| Filter | Exposures used | Outer-path score | First half | Second half | Controls as high |
| --- | ---: | ---: | ---: | ---: | ---: |
| [F146](evidence/nmsr08_f146_photometry.json) | 24 | 23.90 | 17.66 | 13.12 | 0 of 92 |
| [F106](evidence/nmsr08_f106_photometry.json) | 48 | 19.98 | 11.06 | 11.03 | 0 of 92 |
| [F158](evidence/nmsr08_f158_photometry.json) | 12 | 7.59 | 5.36 | 4.49 | 0 of 92 |

The F158 exposure midpoints run from 02:06:22 to 03:03:09 UTC on 1 October 2026. Their mean is MJD 61314.107473 UTC. The outer path predicts a displacement of about seven pixels in that interval. The measured F158 excess was 0.048 µJy on the Gaussian fit scale, against a control scatter of 0.0063 µJy. The inner path also passes the [fixed screen](EDGE_TEST.md), with a score of 5.02. The two paths overlap within roughly a pixel over these frames and sample the same photons.

## Could a stationary feature have fooled us?

We changed both the background image and the measurement method. The last 16 frames, when both predictions were more than five pixels outside the active detector, supplied the reference. A circular aperture gave a score of **4.97 following the motion**, 1.90 at the stationary midpoint and 0.38 following the reversed path. The moving-minus-stationary contrast was more modest, 2.24 units of control scatter. Removing one exposure at a time left scores of at least 3.96.

We also changed the order of adjacent exposure pairs. A detector mask in the second image blocked some displaced test positions. Excluding the first pair from this diagnostic gave every ordering the same ten usable images. The actual ordering ranked first out of 120. These extra checks were designed after reading the primary result. They reuse the same images and do not supply independent probabilities. [Secondary measurements](evidence/nmsr08_secondary.json)

The fitted center in the late-reference stack lies 0.72 pixel left and 0.12 pixel below the outer prediction. The scatter estimated by leaving out successive pairs is 0.29 and 0.17 pixel, respectively. With the original reference the horizontal offsets are +0.06, −0.18 and −0.60 pixel in successive filters. This drift could reflect trajectory error, calibration near the edge or noisy centering. It limits the use of the stack as precise astrometry.

## Did the whole field shift?

We matched [24 compact sources](evidence/nmsr08_field_registration.json) across all three filters and compared them with the positions predicted by each image’s coordinate system. Between F146 and F158 their typical horizontal shift was **−0.02 pixel** with a scatter of 0.04 pixel. The moving source’s offset from its prediction changed by **−0.65 pixel**. The nearer half and the brighter half of the comparison sources each had shifts smaller than 0.03 pixel in magnitude.

An overall shift in the images therefore explains very little of the difference. The closest usable comparison source was 56 pixels from the predicted position. An effect confined to the last few detector columns, differences in how well we can locate a faint moving source, and errors in the predicted path remain plausible. These same images cannot establish which explanation is correct.

## Why the extra time matters

Motion across the sky changes slightly as Roman moves around the Sun. An observation several hours later can help distinguish trajectories that overlap earlier. Here the two predictions still overlap enough that a positive flux on one path cannot determine the orbit. A second night or an independent calibration of the detector edge would be more informative. Treat the F158 excess as **evidence for continued motion of the reported source**, with the association and absolute position still open to independent checks.

The flux scale is affected by the assumed image profile, reference subtraction, different filters and commissioning calibration. We have not measured a reliable color or established a unique distance. This work makes no claim to the original discovery, a new designation or a second-night recovery.

On 18 December a [MAST search around the original field](evidence/archive_screen.json) found no second Roman sequence in a 0.20° radius. All 56 records from another program were calibration data. A 0.15° search found no Hubble or Webb observations. The object moves, so images at other sky positions could still provide another date.

## Check the result

From the repository root, run `python investigations/ecliptic/check_edge.py`. Standard Python suffices. This recomputes the full and half-sequence contrasts for both predictions from the [per-frame measurements](evidence/nmsr08_samples_uJy.csv). The [full instructions](REPRODUCE.md#measure-nmsr08-in-three-filters) start from the archive pixels. [Predicted positions and cutout hashes](evidence/nmsr08_f158_positions.csv) · [Analysis log](JOURNAL.md)

This analysis used NASA Roman WFI commissioning data from MAST, program 1083, dataset K. OpenAI Codex ran the analysis and drafted the report under human direction. The test was fixed locally without public preregistration. No outside team has verified the additional measurement for this project. [Credits](../../CREDITS.md)
