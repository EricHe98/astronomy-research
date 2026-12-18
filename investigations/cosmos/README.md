# Probable — Two lensed images stayed comparably bright on three Webb dates

**Maintainer’s brief · Probable · Research record · 18 December 2026**

A galaxy acts like a lens, giving us four views of a more distant source. Two views were comparably bright on three Webb dates. In the same infrared filter, the local light at C was roughly 1.1–1.2 times the light at B. The original search found no convincing change. Only the later, coarser stability test succeeded. Roman’s combined two-filter check failed.

**The largest uncertainty is what the camera blends together.** Light from the arc around the source could hide a change in the small central object. The next problem is sparse sampling. A flare between dates would escape us. A lens specialist would want a model separating the arc from the centre and more visits in the same filter.

![Webb and Roman cutouts with the four images labelled alongside measured brightness ratios and extraction ranges](lens.png)

The cutouts show the foreground galaxy as well as the lensed images. North is up and east is left. The Roman panel is a display stack of five December exposures. All photometry uses the original pixels. The pale bars show how the result shifts when measurement choices change. They exclude the later experiments with neighbouring ring sectors.

## Why the time baseline matters

[Anguita et al. (2009), Tables 5 and 9](https://arxiv.org/pdf/0907.4145) measured C/B of 1.06 ± 0.04 in Hubble F814W in 2004 and 0.79 ± 0.05 in F606W in 2008. Both exceeded their smooth model's 0.46. Those observations changed filter **and** date. A persistent colour difference could therefore look like a change over time.

Repeating one filter removes that ambiguity for the new comparison. In particular, the near-unity ratio did not revert to anything close to 0.46 on these three dates. This gives a benchmark for models attempting to explain the long-lived discrepancy and for new monitoring. An isolated brightness excursion in one historical exposure cannot by itself explain the more recent measurements.

There are important limits. The measured light includes some of the extended ring. The 0.46 prediction is for a point source and depends on the mass model. The comparison cannot isolate the nucleus, prove microlensing, measure dark matter substructure or rule out a change between visits. An intrinsic fluctuation seen with different light travel times is also possible. The lens and the original anomaly were already known. A [search by name and coordinates](PLAN.md) found no earlier account of this particular three-epoch test.

## Prior work and new measurements

The earlier values come from [Anguita et al., Tables 5 and 9](https://arxiv.org/pdf/0907.4145). All ratios below divide the light at C by the light at B. The comparison separates a model prediction, measurements at different wavelengths and repeated observations in the same filter.

| Comparison | Earlier value | New measurement |
|---|---|---|
| Optical C/B | Hubble F606W, 2008, 0.79 ± 0.05 | Roman F062, Oct–Nov 2026, 0.923 ± 0.125 and Dec, 0.894 ± 0.075 |
| Red optical and near-infrared C/B | Hubble F814W, 2004, 1.06 ± 0.04 | Webb F115W, 2023 / 2025 / 2026, 1.139 ± 0.047 / 1.096 ± 0.033 / 1.191 ± 0.042 |
| Infrared C/B at one wavelength | Webb F200W, 2025, 0.947 ± 0.027 in this reduction | Reserved F200W, 2026, 0.953 ± 0.026 |
| Point-source model | C/B = 0.46 | December Roman F158 local excess ratio 0.841 ± 0.151. The three-error contrast test failed. |

The first two rows compare different passbands and extraction methods. Only the repeated observations through a single filter test changes at fixed wavelength.

## Physical parameters

| Quantity | Value | Basis |
|---|---:|---|
| Foreground redshift | 0.551 ± 0.001 | [Spectroscopy](https://arxiv.org/abs/0907.4145) |
| Background redshift | 3.14 ± 0.05 | Tentative identification in the same study |
| Foreground effective radius | 0.45 ± 0.01″ | Hubble F814W fit, Table 3 |
| B and C relative to lens, east / north | (+0.617, +0.382)″ and (−0.067, +0.727)″ | Hubble astrometry, Table 6 |
| B–C separation | 0.766″ | Length of their difference vector |
| F115W baseline | 1,142 days | Observer frame, three dates |

## Methods

The [archive selection](inventory.json) yielded six Webb mosaics and 30 Roman frames. Ten F062 and twelve F158 exposures enter the Roman comparisons. Eight frames in other bands supply context. We centred the sky coordinates on the foreground nucleus. Webb photometry subtracts a local plane estimated in a 0.126–0.180″ annulus. The Roman fit estimates four compact components and a smooth foreground simultaneously. We compared ratios within each filter, using the [predefined tests](VALIDATION.md), alternative backgrounds, artificial sources and control positions. The [complete outputs](all.json) separate the primary test from the two-epoch F200W comparison.

## Error budget and review status

For the three Webb pairs the largest tested change factor, including statistical and extraction allowances, is 1.318. This is a sensitivity calculation conditional on the local-light estimator. Only one date was reserved for that test. The common ring contamination is unbounded for the nucleus. The Roman infrared contrast reached 2.972 against a threshold of 3.0, so the joint result stays negative.

A monitoring study in *Astronomy & Astrophysics* would need repeated same-band measurements with a fitted ring and point sources, plus enough systems with comparable coverage to quantify sensitivity. Three dates cannot measure a flare rate.

This review applies the later reporting standard retrospectively. No pre-observation science or story score is claimed.

## What the data say

The primary measurements use Webb F115W at a wavelength near 1.15 μm. The first and last exposures are separated by 1,142 calendar days. Errors in this table are propagated statistical estimates, with a correction for noise measured away from the galaxy. All fluxes are local excesses within a 0.09 arcsec radius.

| Date | B (nJy) | C (nJy) | C/B | Range across eight extractions |
|---|---:|---:|---:|---:|
| 9 Apr 2023 | 294.1 | 335.0 | 1.139 ± 0.047 | 1.094–1.164 |
| 26 Apr 2025 | 301.6 | 330.5 | 1.096 ± 0.033 | 1.055–1.180 |
| 25 May 2026, reserved | 278.7 | 332.1 | 1.191 ± 0.042 | 1.165–1.245 |

**The initial variability hypothesis failed.** The first two visits differed by only 0.76 estimated standard errors, with the sign changing under a different background fit. Before opening the final visit we recorded a separate, coarser stability test. Only May 2026 was new evidence for that prediction. The largest nominal pair difference was 1.66 errors, between 2025 and 2026.

For each pair we took the absolute change in log C/B, added 2.40 times its estimated error and added the largest shift in that change under any alternate extraction. Exponentiating gives a conservative factor under the tested assumptions. The factors were **1.318** for 2023–25, **1.295** for 2023–26 and **1.264** for 2025–26. All cleared the advance threshold of 1.5. The 2.40 multiplier allows for three comparisons under a Gaussian approximation. Shared dates, a small sample and unknown systematics limit the interpretation. This is a conditional sensitivity estimate for these apertures.

### What Roman adds

Roman's pixels sample the ring more coarsely. We fitted all four image positions together with a smooth foreground, then compared early visits with December. The formal estimates below include a floor from the scatter across frames. The exposures in one visit can share errors.

| Band | October–November C/B | December C/B | December test of C − 0.46 B |
|---|---:|---:|---:|
| F062, visible | 0.923 ± 0.125 (5 frames) | 0.894 ± 0.075 (5) | 6.10 estimated errors |
| F158, infrared | 1.024 ± 0.191 (5) | 0.841 ± 0.151 (7) | 2.972 estimated errors |

The signed excess was positive on every December date in both bands. The infrared value missed the required 3.0, so **the combined Roman test failed**. The last column uses the uncertainty of a linear contrast, which differs from dividing the ratio discrepancy by its uncertainty. In the timing test, changes in (C−B)/(C+B) were −0.016 ± 0.080 in F062 and −0.099 ± 0.129 in F158. Neither reached the five-error threshold. Roman and Webb used different filters and dates. Their measurements cannot be combined as one light curve.

## What could fool us?

- **Light from the ring and foreground.** We centred each frame on the foreground nucleus using a compact radial fit. Webb measurements used the [published Hubble positions](https://arxiv.org/pdf/0907.4145) and a plane fitted in an annulus. We varied radius, registration and curvature. A later check used two flanking areas along the ring. Across 24 settings the largest ratio between any two F115W epochs within one setting was 1.107. The settings reuse data and are correlated.
- **A tempting colour signal.** In 2025 and 2026, B appeared redder than C by 0.159 ± 0.045 and 0.243 ± 0.048 mag in F115W minus F200W using the standard extraction. In 2025, three of the 24 flanking-area tests reversed that sign. The 2026 sign survived. This was an exploratory check, and we cannot attribute the colour to the nucleus. [Full sensitivity grid](colour.json).
- **Noise and partial recovery.** The standardized changes at 19 overlapping control positions around the ring had RMS 0.95–1.10. None exceeded 3.33 errors in magnitude. Added compact profiles at C recovered 68–95% of the input flux. A changing unresolved component could be diluted by the aperture, its surroundings or both.
- **Roman resolution.** The fit includes a radial foreground, angular harmonics and four pixel-integrated profiles. With injected C/B of 0.46 the December fits returned 0.424–0.491 across both bands. A separate [forward experiment](forward.json) blurred the actual Webb F150W scene and integrated it onto each of 12 F158 grids. The input ratio of 1.009 gave pooled ratios of 1.011–1.050. Artificially reducing the Webb aperture ratio to 0.46 gave 0.500–0.543. This shows a bias toward higher ratios in that scene. The filters differ and the blurs approximate the optics, so these values are diagnostics only.

## Reproduce the investigation

Use Python 3.12 with the repository's [locked environment](../../requirements.lock). From the repository root run

```sh
python -m pip install -r requirements.lock
python investigations/cosmos/verify.py --fetch
```

The second command downloads missing stamps, verifies plane hashes, reruns both splits, checks the pass and fail decisions and compares five products against the checked-in bytes. Omit `--fetch` for an offline replay once the stamps exist. Graphics and floating-point output can vary across platforms. Inspect any change before accepting a replacement.

- [Selection](inventory.py) and [frozen inventory](inventory.json) record the archive queries. Run `python investigations/cosmos/inventory.py` separately to refresh metadata. A refresh can change the input list.
- [Image retrieval](images.py) uses public byte ranges. The manifests for [early Webb](webb1.json), [reserved Webb](webb2.json), [early Roman](roman1.json) and [reserved Roman](roman2.json) include dataset IDs, times, URLs, versions, sky transformations and hashes. Programs 1091 and 1095 were served directly by MAST because the AWS mirror lacked those objects. All 36 products are covered. Only F062 and F158 enter the Roman tests.
- [Measurements](measure.py), [comparison](compare.py), [colour checks](colour.py), [forward test](forward.py), [figure](figure.py) and [verification](verify.py) reproduce the [initial](early.json) and [complete](all.json) evidence. Full-resolution inputs remain at the archives. About 483 MB of range reads were needed for this run. Only small stamps, query results and verbose fits are cached locally in the ignored `data/cache/cosmos/` folder.
- [Original plan](PLAN.md) · [Frozen validation rules](VALIDATION.md) · [Journal and next targets](JOURNAL.md).

Data from NASA's Nancy Grace Roman Space Telescope WFI programs 1049, 1091 and 1095 and NASA/ESA/CSA JWST NIRCam programs 1727 and 5893, accessed through [MAST](https://mast.stsci.edu/) and STScI's public cloud holdings. See the [Roman commissioning overview](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/image-mosaics-datasets) for early data limitations. The measurements and interpretation here are independent.
