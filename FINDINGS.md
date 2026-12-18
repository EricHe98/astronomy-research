# Probable — The pulsar companion’s infrared rhythm repeats a month later

**Maintainer’s brief · Research record · 18 December 2026**

**Probable.** A spinning neutron star has a small companion that circles it in just under three hours. The companion appears to brighten once each time around, as we would expect if one side faces a powerful heater. We recovered this rhythm in a second month with another Roman detector.

**What changed when we used the rest of October?** The first comparison used just 90 exposures. We have now fitted **719 of 722** on the same detector. The 629 usable images outside the original fit give much the same result on their own. That addresses a weakness in our first report. More exposures sharpen the estimate of the rhythm. They do not add a third observing date.

**Why believe it?** The orbital period comes from independent radio measurements. Both months show the strongest recurring change near the radio position. The green curve follows the rise and fall much better than the orange alternative, which predicts two equal peaks in an orbit.

![Full October and November measurements with block-based uncertainty bars, one- and two-peak alternatives, a flexible waveform and maps of the changing light on common scales](evidence/m13_full_comparison.png)

**What an expert would challenge first.** In this crowded field a nearby star can leak light into the measurement. A November extraction on the original pixels, with Hubble star positions, found the same rhythm. The next concern is the exact shape of the rise and fall. One simple model puts the November peak about three minutes earlier. Adding another wave puts it about seven minutes later. **We cannot tell whether the peak shifted.** Observing more orbits through several filters with independent calibration would test both the source identification and which side is hotter.

## Prior work and new measurements

[Stefano Ivan Stinga’s archived README and light curves](https://doi.org/10.5281/zenodo.25110624) report the October discovery. [AstroNote 2026-373](https://www.wis-tns.org/astronotes/astronote/2026-373) discusses the November stacks. [Yin et al.](https://arxiv.org/html/2508.05998v1) provided the radio clock. All phases are fractions of one orbit from the ascending node. Semi-amplitude is half the fitted bright-to-faint swing of the fundamental sinusoid.

| Measurement | Earlier result | This analysis |
|---|---|---|
| October sampling | 118 coadds in the aperture analysis, 116 in the PSF check | Pilot 90 of 722 WFI02 frames, expanded to 719 |
| October F146 semi-amplitude | 0.059 ± 0.005 µJy in a one-FWHM aperture, estimated total 0.08–0.09 µJy | 0.0621 µJy on the five-pixel PSF scale, sensitivity about ±0.017 µJy |
| October phase | 0.732 ± 0.013 | 0.730 for the fundamental, 0.710 for the flexible peak |
| November sampling | Eight long stacks, inconclusive | 721 of 728 long-visit exposures fitted |
| November F146 semi-amplitude and phase | No secure measurement from those stacks | 0.0591 µJy with sensitivity about ±0.018 µJy, phase 0.713 or 0.750 depending on waveform |

The contrast between the October amplitude scales is relevant to heating models. Aperture light, total flux and a normalized stellar profile are different estimators. They cannot by themselves establish physical fading. The two October analyses also share observations.

## Physical parameters

| Parameter | Value | Origin or assumption |
|---|---:|---|
| Pulsar spin | About 4.32 milliseconds | [FAST timing](https://arxiv.org/abs/2508.05998) |
| Orbital period | 0.1205237188 day = 2.89257 h | Fixed from the radio data |
| Phase origin | MJD 60256.359652 | [Radio inputs](seeds/m13.csv), circular orbit convention |
| Minimum companion mass | 0.0086 solar masses, about 9 Jupiter masses | Assuming a 1.35-solar-mass pulsar seen edge-on |
| Companion mass at 60° inclination | 0.0099 solar masses | Same radio mass function |
| Orbital separation | About 790,000 km, a little over twice the Earth–Moon distance | Kepler’s third law with the minimum companion mass |
| One-wave peak-to-trough flux | About 0.12 µJy in either month | Twice the measured semi-amplitude, with scale sensitivity around 0.03–0.04 µJy |

A nearby comparison in the same cluster is [M13E](https://arxiv.org/abs/2002.05938). It orbits in about 2.70 hours with a companion estimated near 0.02 solar masses. These short-period systems help test how heating works at different companion masses. M13G’s true mass, temperature and mass-loss rate are unknown.

## Methods

This is a fixed-period test of the position predicted by radio timing. We propagated that position using the cluster proper motion, corrected mid-exposure times to the Solar System barycentre, aligned stars in each 97 × 97 pixel cutout and fitted a local stellar profile to the light left after subtracting the reference image. Nearby stars and background gradients were fitted simultaneously. The approach draws on [crowded-field PSF photometry](https://doi.org/10.1086/131977) and [difference imaging](https://arxiv.org/abs/astro-ph/9712287). The scripts use their own registered median reference and empirical profiles.

We fitted the sine and cosine at the radio period jointly with image trends and subpixel position terms. We integrated the model over each exposure. The November model also allows a separate baseline for each visit. The [October extension](evidence/M13_OCTOBER_EXTENSION.md) repeats the original method twice, first on all WFI02 inputs and then after removing every frame in the original fit. The second pass rebuilds the reference image, star profile and nuisance trends. The two passes share 629 exposures.

### Why only 90 of 722 the first time?

The October run was a pilot for the independent November test. Selecting every eighth exposure in time order reduced the pixel retrieval and processing for that pilot. We carried the pilot forward without performing a full October refit. **The thinning was an analysis choice.** No quality requirement justified excluding the other 631 unsampled WFI02 frames. The full fit reduces the original time-block phase error from 0.0175 to 0.0064 cycles.

| October F146 ledger | Count | Treatment |
|---|---:|---|
| Archive rows covering the target | 726 | 722 on WFI02, 4 on WFI03 |
| Pilot stride selection | 91 | All WFI02. One failed field-star registration, leaving 90 |
| All WFI02 | 722 | One antenna move and two registration failures leave 719 |
| Outside the 90-frame fit | 632 | The same three exclusions leave 629 |
| WFI03 | 4 | Two centres within 2 pixels of the edge. The other two span only 0.008 of an orbit and cannot constrain a separate detector baseline and modulation |

All 726 records were checked against the archive and [selection ledger](evidence/m13_october_selection.csv). The WFI03 frames supply no useful independent phase comparison. The November inventory has 740 rows. The fixed test excluded 12 acquisition exposures in observation 007, six WFI11, three WFI14 and three WFI15. This costs 1.6% of the November rows and avoids assigning baselines to very short detector sequences. The 728 exposures in eight long WFI14 visits were the frozen sample.

## Measurements at the two epochs

| Sample | Fitted | Semi-amplitude (µJy) | Phase of fundamental | Statistical errors only |
|---|---:|---:|---:|---|
| [Original October pilot](evidence/m13_G_10_lightcurve.csv) | 90 | 0.06572 | 0.72550 | 0.00770 µJy, 0.01746 cycle |
| [Full October](evidence/m13_october_all.csv) | 719 | 0.06211 | 0.72977 | 0.00256 µJy, 0.00638 cycle |
| [Outside the pilot](evidence/m13_october_complement.csv) | 629 | 0.06160 | 0.72942 | 0.00305 µJy, 0.00805 cycle |
| [November](evidence/m13_G_11_lightcurve.csv) | 721 | 0.05906 | 0.71343 | 0.00257 µJy, 0.00481 cycle |

The 719 October points occupy all ten phase bins with 68–77 per bin. None of 234 eligible comparison positions reached the signed target statistic. That gives a finite-control rank floor of 1/235. Nearby positions share trends. The [full fit](evidence/m13_october_full.json) is a retrospective precision check. It leaves the original November decision untouched.

## Error budget and strongest objection

The strongest objection to a precise peak shift is that a sinusoid may misrepresent the brightness distribution. The fitted shift changes sign under a plausible alternative waveform. Our conclusion therefore concerns **recurrence**, with no claim about the direction of a shift.

| Error source | October | November |
|---|---:|---:|
| Whole observing blocks | 10, with the two opening frames assigned to the first | 8 long visits |
| Larger statistical amplitude scale, including block deletion | 0.00279 µJy | 0.00257 µJy |
| Header flux calibration | 5.59% | 5.26% |
| RMS of ten binned residual means about one wave | 0.00954 µJy | 0.00801 µJy |
| Amplitude sensitivity including tested systematics | ±0.0170 µJy | ±0.0178 µJy |
| Fundamental phase sensitivity | ±0.0348 cycle | ±0.0315 cycle |
| Flexible peak range omitting one block at a time | 0.697–0.719 | 0.709–0.767 |

[The error calculation](scripts/m13_error_budget.py) takes the larger of the original error, the observing-block fit and the delete-one-block jackknife. The robust control scatter relative to nominal errors is 0.99 and 0.91, so we do not shrink the errors. We also allow a coherent perturbation of amplitude √2 times the measured binned residual RMS. Its equivalent small phase rotation is that amplitude divided by 2π times the fitted semi-amplitude. We take the larger of this and the statistical estimate, then add the header calibration for flux and the largest tested model shift for each quantity. The two phase allowances together correspond to about 12 minutes. These are deliberately conservative sensitivity ranges, without a confidence-level interpretation. Common errors in the stellar profile, ephemeris or unresolved blending could remain. Artificial stars diagnose incomplete recovery on this scale. They cannot independently calibrate the sky.

The figure uses the same flux and image scales in both rows. The binned points remove trends fitted jointly with the fundamental. The lines show orbital components from separate fits to the raw series with their own trend coefficients. The dotted curve allows both terms. Bars include block deletion, the residual floor, calibration and model sensitivity. The maps show the signed signal peaking at phase 0.75. White gaps can indicate insufficient usable pixels. The original October pilot map and its centroid refer only to the 90-frame reduction.

## Independent epoch test

Two questions guided the tests. Could other locations in the image produce a signal this strong? Could random changes from visit to visit produce this much agreement? Both checks use the same target exposures.

The [test definition](evidence/M13_NOVEMBER_TEST.md) fixes one sky position, filter, radio period and terminal analysis. October used every eighth available F146 exposure followed by the WFI02 restriction. November used all eight long WFI14 visits. All 728 file versions and cutout hashes passed verification. Six exposures coincided with high-gain antenna motion. One failed field-star registration. The 721 accepted exposures cover all ten phase bins. JPL Horizons independently reproduces the Roman-header light-time corrections within 0.00020 s at six timestamps. [Selection ledger](evidence/m13_nov_selection.csv) · [Timing audit](evidence/m13_horizons_check.json)

- **False-alarm checks.** None of 268 eligible spatial controls reached the target’s signed statistic. The smallest rank fraction this comparison can resolve is 1/269, or 0.00372. The actual tail probability could be smaller. The one-sided visit-block sign test gave 1/256, or 0.00391. Both passed the preassigned 0.01 threshold. They use the same target data and should not be multiplied. The rank comparison relies on representative control sites. The sign test relies on approximate symmetry and independence across the eight visit scores. Each visit separately gave a positive heating coefficient. [Frozen decision](evidence/m13_nov_decision.json) · [Control fits](evidence/m13_G_11_controls.csv)
- **Blending and motion.** The major radius of the November 95% localization ellipse was 0.64 pixel, approximately 0.07 arcsec. The closest Hubble catalog star is 0.31 arcsec from the measured variable-light centroid. Fitting Hubble neighbor positions on the original detector pixels, with stricter masks and formal pixel-error weights, gave 0.0625 ± 0.0033 µJy at phase 0.7139 ± 0.0071. Changing the image-quality model also preserved the signal. [Native-pixel check](evidence/m13_nov_native_fit.json) · [Hubble registration](evidence/m13_hugs.json) · [Instrument checks](evidence/m13_G_11_systematics.json)
- **Recovery.** Native-grid artificial stars used an empirical PSF from a separate sky patch. The photometric criteria recovered 51/72 trials at 0.020 µJy and 72/72 at 0.040 µJy across 24 matched neighborhoods and three phases. All eight additional spatial trials at 0.070 µJy passed the photometric, localization, aperture and harmonic checks, as did all eight at 0.100 µJy. Repeated trials at one site share noise. The injections replay the measured registration and comparison trends. [Photometric trials](evidence/m13_nov_native_injections.csv) · [Spatial trials](evidence/m13_nov_spatial_injections.csv)
- **Exposure averaging.** Collapsing the same accepted exposures to eight visit means retained 34.3% of the orbital response. In a common-offset comparison, fitting a sinusoid at the visit midpoints gave 0.0195 µJy. Integrating the model over the contributing timestamps gave 0.0568 µJy, compared with 0.0589 µJy before averaging. This explains why the short exposures offer a stronger test. [Temporal-resolution comparison](evidence/m13_G_11_review.json)

## Physical interpretation and limits

The phase of maximum in the table describes the best-fitting sinusoid at the orbital period. Its November value of 0.713 might suggest that the hottest region faces us before phase 0.75. Adding a second harmonic shifts the fitted light maximum to 0.750, with values from 0.709 to 0.767 when each visit is omitted in turn. The inferred location of the hottest region therefore depends on the waveform model. Absolute phase also assumes the radio timing solution remains accurate through commissioning. [Waveform comparison](evidence/m13_epoch_prediction.json) · [Shape check](evidence/m13_waveform_shape.json)

F087 supplied the best phase contrast between runs among their common additional filters. The cross-epoch comparison-field scatter was 0.268 µJy, too large for a useful color at the measured F146 amplitude. The 2006 Hubble stacks give conditional optical bounds of F606W > 25.98 and F814W > 24.61 Vega magnitudes at their respective epochs. Measuring how the companion’s color changes over an orbit could help distinguish a small, hot emitting area from a larger, cooler one. The current data leave the companion’s true mass, heating efficiency and rate of mass loss undetermined. [F087 controls](evidence/m13_f087_control.json) · [Hubble aperture measurements](evidence/m13_hst_optical.json)

## Review status and reuse

**Probable recurrence, research record.** This single-object check could support a short Research Note of the AAS after independent photometry, an updated timing solution and another well-calibrated epoch. A specialist could use the amplitudes to test irradiated-companion models if aperture throughput were calibrated. A survey extension would start with radio-timed short-period binaries having adequate repeat phase coverage. We have not established a denominator of 20 comparable systems or a survey selection function. No population rate follows. Selection scores were not recorded prospectively under the later project standard.

## Reproduction and provenance

The expanded analysis uses [the October audit](scripts/m13_october.py) and [error-budget products](evidence/m13_error_budget.json). Run both scripts with the locked environment. [Detailed commands](REPRODUCE.md#full-october-and-systematic-error-audit) cover the archive replay and offline verification. The following commands and pilot phases describe the original frozen comparison.

Run `python scripts/reproduce_m13g.py` with Python 3.12 to check the six original method files and refit the corrected light curves offline. Expect fitted maxima at phases 0.72550 and 0.71343. The [pixel-level run](REPRODUCE.md#2-rebuild-the-main-result-from-roman-exposures) re-estimates the corrections, fits and uncertainties using the public Roman images.

The [reproduction guide](REPRODUCE.md) gives acquisition and reduction commands. The package includes the [per-product archive manifest](evidence/m13_products.csv), [spacecraft timing and quality ledger](evidence/m13_headers.csv), [cutout checksums](evidence/m13_nov_stamps.csv), [October light curve](evidence/m13_G_10_lightcurve.csv) and [November light curve](evidence/m13_G_11_lightcurve.csv). The [method checksums](evidence/m13_method_sha256.json) identify six files fixed before measuring the November target. This freeze was local, without public preregistration. The October report and its November coadd discussion were known in advance.

These measurements use public Roman WFI commissioning data from MAST, program 1055, dataset L, processed with romancal 1.2.0 and CRDS context `roman_0104.pmap`. The astrometric and optical checks use Gaia DR3 and the HST UV Globular Cluster Survey. [Roman commissioning data](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets) · [Gaia DR3](https://www.cosmos.esa.int/web/gaia/dr3) · [HUGS](https://archive.stsci.edu/prepds/hugs/)

OpenAI Codex designed and ran the analysis, wrote the software and drafted this note under human direction. The second epoch supplies separate observations. The alternative extractions share the same pixels, and there has been no external validation of this reanalysis. See [credits and data sources](CREDITS.md).
