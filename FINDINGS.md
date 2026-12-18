# M13G’s infrared orbital modulation repeats on a second Roman detector

**Public analysis note · No peer review · 18 December 2026**

Every 2 hours and 54 minutes, a faint companion circles the pulsar PSR J1641+3627G (M13G) in the globular cluster M13. If the pulsar heats one side of the companion, the system should brighten once per orbit as that side turns toward us.

**What did the short exposures reveal?** Stefano Ivan Stinga had already reported that pattern in October. The November comparison was inconclusive. Each combined image averaged over much of an orbit, weakening the signal. We went back to the individual 66-second exposures. The same rhythm appears again, 33 days later on a different detector, near the sky position predicted by radio observations.

The November peak came about two minutes earlier in the orbit than the October peak. The uncertainty on that difference is about three minutes, so the two measurements are consistent with the same timing. This supports heating of the companion. The data leave open how much energy the companion absorbs and how fast it may be losing mass.

[See the light curves](#measurements-at-the-two-epochs) · [Read the limits](#physical-interpretation-and-limits) · [Reproduce the result](REPRODUCE.md)

## Why M13G matters

**How does a companion survive so close to a pulsar?** In black-widow binaries, radiation from a rapidly spinning neutron star can heat its companion’s atmosphere and drive gas away. Models of how these binaries evolve depend on how much energy the companion absorbs and how it cools as it loses mass. M13G offers a way to test those models at the low end of the companion mass range. [Ginzburg & Quataert on black-widow evolution](https://arxiv.org/abs/2008.06506)

Radio timing gives a minimum companion mass of about nine Jupiter masses, assuming a pulsar mass of 1.35 times the Sun’s. The true mass depends on the tilt of the orbit. The discovery team saw no radio eclipses and found no significant optical, ultraviolet or X-ray counterpart in archival Hubble and Chandra observations. Roman can now measure how much the infrared light changes as we see different sides of this faint companion. [Yin et al., §§3–4 and Table 1](https://arxiv.org/html/2508.05998v1)

**The second epoch tests the association.** Stinga reported the October signal on 12 December. Eight November images, each combining roughly two hours of data, gave an inconclusive result. We fixed the test before measuring the individual November exposures. About 276 orbits after October, the signal returned at the predicted sky position on a different detector, with a phase difference of −0.012 ± 0.018 cycles. That agreement makes an artifact confined to the October detector or a fluctuation in a nearby star less plausible. The two observing runs leave the intervening behavior unconstrained. [Stinga, AstroNote 2026-373](https://www.wis-tns.org/astronotes/astronote/2026-373) · [Prior data record](https://doi.org/10.5281/zenodo.25110624) · [Phase comparison](evidence/m13_epoch_prediction.json)

**The light curve tests what powers the variation.** A heated hemisphere should produce one broad brightness peak per orbit as it turns toward us. A tidally stretched companion of uniform surface brightness should appear brightest twice per orbit, each time we see it broadside. We used seven November visits to predict the eighth, taking each visit in turn. The once-per-orbit model improved on a constant in all eight tests. A model with only two cycles per orbit performed worse than a constant overall. This favors heating as the dominant source of the variation. Models must reproduce the observed brightness swing through some combination of orbital tilt, emitting area and temperature contrast between the two sides. [Prediction tests](evidence/m13_epoch_prediction.json) · [Li et al. on heating and tidal distortion](https://arxiv.org/abs/1409.3877) · [Draghis et al. on multiband modeling](https://arxiv.org/abs/1908.00992)

## Measurements at the two epochs

Phase measures progress through the 2.89257-hour orbit. Simple, symmetric heating predicts a maximum near phase 0.75. The semi-amplitude is half the fitted difference between brightest and faintest light. A microjansky (µJy) measures flux density. The last row gives the separation on the sky between the varying light and the predicted radio position in milliarcseconds (mas).

| F146 measurement | October 2 · WFI02 | November 4–5 · WFI14 |
| --- | ---: | ---: |
| Individual 66.4 s exposures fitted | 90 | 721 |
| Fitted fundamental semi-amplitude, µJy | 0.0657 ± 0.0077 | 0.0591 ± 0.0026 |
| Phase of fundamental maximum | 0.7255 ± 0.0175 | 0.7134 ± 0.0048 |
| Gaia-corrected centroid distance from radio position | 8.8 mas | 17.0 mas |

Errors in the table describe time-block statistical scatter. Fluxes use an empirical point-spread function normalized within five detector pixels. The November header calibration uncertainty is 5.3%. Local artificial stars with 0.070 µJy input semi-amplitude were recovered at a median 0.0619 µJy. The table preserves the measured scale. The amplitudes and their ratio inherit these photometric systematics.

![Orbital light curves and in-phase flux maps](evidence/m13_two_epoch_orbit.png)

Individual exposures appear in light blue. Black points show ten phase-bin means. The red curves are fits at the radio period. The dashed line marks phase 0.75, when a directly heated companion presents its illuminated face. The maps show the coefficient of the component peaking at phase 0.75. Open circles mark optically resolved Hubble stars. The two detectors have different sky orientations.

## Independent epoch test

Two questions guided the tests. Could other locations in the image produce a signal this strong? Could random changes from visit to visit produce this much agreement? Both checks use the same target exposures.

The [test definition](evidence/M13_NOVEMBER_TEST.md) fixes one sky position, filter, radio period and terminal analysis. October used every eighth available F146 exposure followed by the WFI02 restriction. November used all eight long WFI14 visits. All 728 file versions and cutout hashes passed verification. Six exposures coincided with high-gain antenna motion. One failed field-star registration. The 721 accepted exposures cover all ten phase bins. JPL Horizons independently reproduces the Roman-header light-time corrections within 0.00020 s at six timestamps. [Selection ledger](evidence/m13_nov_selection.csv) · [Timing audit](evidence/m13_horizons_check.json)

- **False alarms.** None of 268 eligible spatial controls reached the target’s signed statistic. The finite-sample rank probability was 1/269, or 0.00372. The one-sided visit-block sign test gave 1/256, or 0.00391. Both passed the preassigned 0.01 threshold. They use the same target data and should not be multiplied. The rank comparison relies on representative control sites. The sign test relies on approximate symmetry and independence across the eight visit scores. Each visit separately gave a positive heating coefficient. [Frozen decision](evidence/m13_nov_decision.json) · [Control fits](evidence/m13_G_11_controls.csv)
- **Blending and motion.** The major radius of the November 95% localization ellipse was 0.64 pixel, approximately 0.07 arcsec. The closest Hubble catalog star is 0.31 arcsec from the measured variable-light centroid. Fitting Hubble neighbor positions on the original detector pixels, with stricter masks and formal pixel-error weights, gave 0.0625 ± 0.0033 µJy at phase 0.7139 ± 0.0071. Changing the image-quality model also preserved the signal. [Native-pixel check](evidence/m13_nov_native_fit.json) · [Hubble registration](evidence/m13_hugs.json) · [Instrument checks](evidence/m13_G_11_systematics.json)
- **Recovery.** Native-grid artificial stars used an empirical PSF from a separate sky patch. The photometric criteria recovered 51/72 trials at 0.020 µJy and 72/72 at 0.040 µJy across 24 matched neighborhoods and three phases. All eight additional spatial trials at 0.070 µJy passed the photometric, localization, aperture and harmonic checks, as did all eight at 0.100 µJy. Repeated trials at one site share noise. The injections replay the measured registration and comparison trends. [Photometric trials](evidence/m13_nov_native_injections.csv) · [Spatial trials](evidence/m13_nov_spatial_injections.csv)
- **Exposure averaging.** Collapsing the same accepted exposures to eight visit means retained 34.3% of the orbital response. In a common-offset comparison, fitting a sinusoid at the visit midpoints gave 0.0195 µJy. Integrating the model over the contributing timestamps gave 0.0568 µJy, compared with 0.0589 µJy before averaging. This explains why the short exposures offer a stronger test. [Temporal-resolution comparison](evidence/m13_G_11_review.json)

## Physical interpretation and limits

The phase of maximum in the table describes the best-fitting sinusoid at the orbital period. Its November value of 0.713 might suggest that the hottest region faces us before phase 0.75. Adding a second harmonic shifts the fitted light maximum to 0.750, with values from 0.709 to 0.767 when each visit is omitted in turn. The inferred location of the hottest region therefore depends on the waveform model. Absolute phase also assumes the radio timing solution remains accurate through commissioning. [Waveform comparison](evidence/m13_epoch_prediction.json) · [Shape check](evidence/m13_waveform_shape.json)

F087 supplied the best phase contrast between runs among their common additional filters. The cross-epoch comparison-field scatter was 0.268 µJy, too large for a useful color at the measured F146 amplitude. The 2006 Hubble stacks give conditional optical bounds of F606W > 25.98 and F814W > 24.61 Vega magnitudes at their respective epochs. Measuring how the companion’s color changes over an orbit could help distinguish a small, hot emitting area from a larger, cooler one. The current data leave the companion’s true mass, heating efficiency and rate of mass loss undetermined. [F087 controls](evidence/m13_f087_control.json) · [Hubble aperture measurements](evidence/m13_hst_optical.json)

## Reproduction and provenance

Run `python scripts/reproduce_m13g.py` with Python 3.12 to check the six original method files and refit the corrected light curves offline. Expect fitted maxima at phases 0.72550 and 0.71343. The [pixel-level run](REPRODUCE.md#2-rebuild-the-main-result-from-roman-exposures) re-estimates the corrections, fits and uncertainties using the public Roman images.

The [reproduction guide](REPRODUCE.md) gives acquisition and reduction commands. The package includes the [per-product archive manifest](evidence/m13_products.csv), [spacecraft timing and quality ledger](evidence/m13_headers.csv), [cutout checksums](evidence/m13_nov_stamps.csv), [October light curve](evidence/m13_G_10_lightcurve.csv) and [November light curve](evidence/m13_G_11_lightcurve.csv). The [method checksums](evidence/m13_method_sha256.json) identify six files fixed before measuring the November target. This freeze was local, without public preregistration. The October report and its November coadd discussion were known in advance.

These measurements use public Roman WFI commissioning data from MAST, program 1055, dataset L, processed with romancal 1.2.0 and CRDS context `roman_0104.pmap`. The astrometric and optical checks use Gaia DR3 and the HST UV Globular Cluster Survey. [Roman commissioning data](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets) · [Gaia DR3](https://www.cosmos.esa.int/web/gaia/dr3) · [HUGS](https://archive.stsci.edu/prepds/hugs/)

OpenAI Codex designed and ran the analysis, wrote the software and drafted this note under human direction. The second epoch supplies separate observations. The alternative extractions share the same pixels, and there has been no external validation of this reanalysis. See [credits and data sources](CREDITS.md).
