# Are the shocks in a newborn star’s jet closing the gap?

## Choice before opening observations · 2026-12-28 UTC

Literature, MAST coverage, access status and product-size headers only. I considered three questions with very different motion and resolution limits.

1. **HH 211.** Is one bow wave from a baby star gaining on the brighter wave ahead? Fit all eleven published sites using both Webb visits, calibrating on molecular knots 2–5. [Ray et al. 2023](https://doi.org/10.1038/s41586-023-06551-1) and [Caratti o Garatti et al. 2024](https://arxiv.org/abs/2409.16061) imply the projected gap between BS4 and BS3 could shrink by 0.128″ in 2.41 yr. Compare that with ~0.02–0.05″ from evolving structure and a 0.031″ sampling grid. Check against a separate H₂ transition and the earlier VLT–Webb baseline.
2. **HH 1019.** Do six dark clumps stay together as a dusty jet crosses the glare of Carina? [Reiter et al., Table 1](https://arxiv.org/abs/1702.03893) give ~0.04–0.10″ per decade for A–F. Recover A/F in the 2005–15 Hubble ACS Hα frames, predict 2025 positions in GO 17419 and check against [Fe II] in Webb 5408. A 20% change would be 0.008–0.02″, comparable to one-fifth pixel registration and to changes in bright ionized rims. Bright iron may not follow dark cores.
3. **Pa 30.** Are the tendrils of the 1181 supernova made of even smaller beads? Calibrate on [Cunningham et al.’s Gemini knots](https://arxiv.org/abs/2610.06424), compare all four public northern F673N Hubble visits with [Fesen et al.](https://arxiv.org/abs/2611.26494), including their 32 unresolved infrared knots where covered. A 0.154″ core beats a ~0.08″ optical PSF, but line-dependent structure and selection near the resolution limit complicate the comparison. The near-IR sample has already resolved much of the ambiguity.

HH 211 wins on a same-line test with a fixed independent prediction, a displacement several pixels across, and two wavelengths. Ray’s [program 4531](https://www.stsci.edu/jwst-program-info/program/?program=4531) was explicitly designed for kinematics. No priority claim for measuring proper motions. The specific test is persistence of **differential pattern motion** at the brightest molecular shock, where chemistry and temperatures differ strongly from its neighbor. A broad velocity gradient does not establish that two features on the same side actually approach one another.

## Frozen comparison

Use public NIRCam i2d visits 1257 o003 t005 (MJD 59819.5) and 4531 o001 t001 (60699.0). Start with F212N H₂ 1–0 S(1). Reserve both F470N H₂ 0–0 S(9) products until F212N predictions are on record. They change photons, detectors, PSF and line excitation, sharing dates and most instrumental systematics. A third filter F466N can test a confusing continuum or line blend if needed. No assumption that the filters map identical gas. Use the earlier VLT–Webb measurements as an external historical comparison with one common epoch. [Jhan & Lee 2016](https://arxiv.org/abs/1511.07973) measured 0.07–0.10″/yr in the inner SiO jet. Those are different tracers and positions.

Fix sky centers at the 11 entries of Caratti o Garatti Table 1. All dispositions retained. Compare with their Table C.7 transverse speeds below. The two bow shocks of interest are separated by about 10″, which should make the differential test insensitive to a common registration error. Use east and north positive, project on PA 116.1° east of north for the southeast jet and reverse for red knots. Report transverse motions too. At 321 pc, 0.1″ in this baseline is 63 km/s.

| Region | Prior tangential km/s | Role |
|---|---:|---|
| 2R, 1R, 1 | No direct value | Coverage and confusion |
| 2, 3, 4, 5 | 79 ± 9, 81 ± 10, 77 ± 10, 83 ± 9 | Positive controls |
| BS4 | 115 ± 9 | Primary, inner front |
| BS3 | 34 ± 13 | Primary, bright outer front |
| BS2, BS1 | 82 ± 8, 83 ± 8 | Comparison bows |

**Calibration.** Register the fields on compact sources outside the jet, using robust translation and testing low-order residuals, or retain an explicit absolute zero-point uncertainty if too few sources qualify. The primary statistic is relative. Before inspecting the two primary vectors, recover at least three of the four knot benchmarks moving southeast with median axial motion 0.07–0.20″. Names and historical speeds known. Fit blind to speed and direction inside a common ±0.35″ box. Inject known full shifts into the first-epoch textures, including altered seeing, brightness gradients and noise. Include a zero differential shift, a shift like the forecast and empirical stationary controls. A calibration failure requires diagnosis before inference. Preserve failed results.

**Measurement.** Compare background-subtracted cutouts with free intensity normalization using subpixel cross-correlation. Use a tapered radius 1.3″ around each bow, 0.75″ for knots. Vary radius by ±25%, spatial smoothing, local background and which parts of each feature are retained. No recentering on favorable peaks. Flag low structure, masks, edge solutions, multimodal matches, unresolved stars and severe shape changes. Include all flags. Estimate a working uncertainty from the largest of recovery scatter, registration residuals on relevant scales, and scatter between regions of the feature and analysis variants. Do not count pixels as independent trials.

**One primary contrast.** Axial motion of BS4 minus BS3. Older speeds predict +0.128 ± 0.025″ if both move along the adopted axis. Compare zero and reversed ordering. Require a positive difference over three working errors and stability across feature subdivisions in F212N, then agreement of the reserved measurement in sign at over two errors and within two combined errors in size. Test the actual change of separation as well. If the contrast fails, do not promote another pair on this selection. Individual motions or a constrained rejection of the old differential speed may still be informative. Distinguish movement of an emitting pattern from a material speed. Local brightening, changing bow curvature and a second flow near BS3 could all shift the brightness peak. No collision time or single-stream inference from a projected approach alone.
