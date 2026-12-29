# AE Aquarii · Decision record

## What was specified when

The links give the order in our recorded commit sequence, not an independent timestamp on every local file access. Each snapshot contains the exact question, cuts and status at that stage. Nothing in this note turns the original red-light test into a success.

| Design in the recorded sequence | Decision |
|---|---|
| [Initial sizing and TESS tests](https://github.com/EricHe98/astronomy-research/blob/dc51de652b4d67078822fcab0c90268040832e5e/investigations/ae-aqr-pulses/JOURNAL.md) | We compared AE Aqr, HZ Her and PSR J1023+0038 using literature and archive coverage. AE Aqr offered an identifiable orbital delay and simultaneous two-color observations, although the 20 s red sampling attenuates a 33 s signal. |
| [Calibration and predictions](https://github.com/EricHe98/astronomy-research/blob/bf424d4da2a5ab2ed9cc602fa2556ad0fe58a801/investigations/ae-aqr-pulses/JOURNAL.md) | We fixed the TESS projections from the first half and chose UV wavelength exclusions. A few sample UV spectra were already inspected for format and flags. |
| [TESS failure and XMM prediction](https://github.com/EricHe98/astronomy-research/blob/fc0251ad45e326402d95748d86de2aed852526a4/investigations/ae-aqr-pulses/JOURNAL.md) | We knew the weak UV brightening response. Initial 300 s bins dropped short edges. Nearly equal subdivisions retaining every read supersede those exploratory ratios. We predicted subproportional UV changes and a 1–4% 33 s response. |
| [Swift follow-up](https://github.com/EricHe98/astronomy-research/blob/ddecaa2006297302a89b0d4ed0ec670be4cdd0df/investigations/ae-aqr-pulses/JOURNAL.md) | XMM missed the target core. Apply the predictions to the 2005 Swift UVW1 segments of ≥200 s. |
| [Paired-color test](https://github.com/EricHe98/astronomy-research/blob/ea535c20b2d1543140b1f4a6133d144ec18dd908/investigations/ae-aqr-pulses/JOURNAL.md) | Both years' dispersed UV and published broad averages were known. Before measuring the undispersed counts, specify common brightness predictor, UV direction, paired test, equal year weights, positive signs in both years and Holm at 5% across two harmonics. This is a targeted follow-up with an unopened channel. Neither year was a blind UV discovery sample. |
| [Throughput rival](https://github.com/EricHe98/astronomy-research/blob/fa912a073dd75a5f6952f040f47eb57c3af8a0bc/investigations/ae-aqr-pulses/JOURNAL.md) | The initial color result and fractional UV slopes were already visible. Grey-gain, independent pixel, orbital nuisance and deletion diagnostics are retrospective. |

## What the red light did

The 45–160 s blind period searches gave 71.06482 s on DQ Her (S74, top peak), 59.09954, 58.56033 and 118.19965 s on AR Sco (S91). The first and third AR Sco peaks are twice the beat frequency and the beat itself, with the fundamental at 9,211 times median power. DQ Her is **2.37** full-baseline Fourier bins from 71.07 s, missing our two-bin requirement. It is 0.31 bins from [the published 71.0655 s](https://doi.org/10.1086/496957). A rounding failure is still a failed literal gate.

AE Aqr S81 had 115,050 rows. We split at barycentric MJD 60519.36707, retained 31,979 and 40,565 clean readings, then 31,917 and 40,516 in 300 s bins of ≥12 samples. We used one 9,967.27 e⁻/s training normalization throughout. The 20 s response is +0.498 and −0.161. All TESS amplitudes below are recorded ppm before dividing by these factors. Training sign flips over 22 binary cycles put 1/2,048 above three empirical errors for each fixed component. Injected sinusoids at 150, 300, 600 and 1,200 ppm per harmonic gave 1,095, 2,047, 2,048 and 2,048 fundamental recoveries, falling to 609, 1,714, 2,045 and 2,048 when required also to beat the stationary and sampling-alias clocks. These are sensitivity trials, not an external check.

The second half projected onto the training phases at +66.91 ± 27.73 and +6.51 ± 66.89 ppm. Only 5/8,192 cycle sign draws beat the first, but the required three-error repeat failed after allowing for training phase. One binary cycle straddles the split. Removing its reserved part gives +62.51 ± 26.61. We defined excess above the twentieth percentile within each of 20 binary phase cells and compared upper tenth to lower half. The 33 s changes were +116 ± 141 and −72 ± 114 ppm. The 16.5 s changes were +91 ± 144 and +45 ± 107. The reserved two-sided flip counts were 4,321 and 5,403 of 8,192. The required signs and significance failed. The continuous fundamental coefficient also changes sign. We stopped further red cut tuning.

All S81 data give a free 33 s amplitude of 87 ± 19 ppm, with a 5 ppm background counterpart and 0/42 larger local frequency controls. But the no-delay and reversed-delay models are competitive. This is **Inconclusive** for orbital localization and red flare response.

## External ultraviolet tests

- **XMM-Newton** 0111180201, 2001. All five Optical Monitor fast lists contain only 492, 509, 556, 1,317 and 1,830 events including sky. The first three have no fast catalogue source. The last two fast sources lie 11.73″ and 10.22″ from the image sources, returning 0.091 and 0.138 vs 52 and 82 corrected counts/s. The small fast window missed the core.
- **Swift** UVW1, 2005. Ten of 17 event segments pass duration, with nine contributing after occupancy and coverage checks. All 12 listed 2015 exposures were shorter than 200 s. With the [Poole et al. correction](https://arxiv.org/abs/0708.2259) linearized below 0.90 recorded counts/frame the 16.5 s cosine gives 1.71 ± 0.63 corrected counts/s. The 33 s coefficient is poorly determined. The 10–25″ wings track brightness (r = 0.98), but neither harmonic is secure in them. [Oruru's thesis](https://scholar.ufs.ac.za/server/api/core/bitstreams/9d362333-47b2-4907-8d98-5562a2b9ebf4/content) already discusses Swift pulsations. No independent response measurement here.

## Stress tests

The table gives UV minus broad slopes in percentage points. The primary error pair uses the larger of the restricted scatter and sequence jackknife, others the sequence errors. Directions and brightness conversion are refitted in each deletion. The two sequence fragments separated by 290 s in 1993 share a Hubble orbit. Combining their errors changes little.

| Change | 33 s | 16.5 s | Holm tails |
|---|---:|---:|---:|
| 17 sequences | 2.31 ± 0.86 | 1.61 ± 0.73 | .0064 / .0133 |
| 16 orbits | 2.31 ± 0.56 | 1.61 ± 0.67 | .0063 / .0145 |
| Only within sequences | 2.19 ± 0.84 | 1.70 ± 1.10 | .058 / .071 |
| 150 s intervals | 2.20 ± 0.46 | 1.66 ± 0.63 | .009 / .013 |
| 450 s intervals | 2.39 ± 0.55 | 1.51 ± 0.71 | .005 / .018 |
| Broad brightness as predictor | 2.28 ± 0.54 | 1.47 ± 0.59 | .004 / .013 |
| Omit brightest tenth | 2.44 ± 0.54 | 1.17 ± 0.69 | .002 / .076 |
| Omit intervals with a UV spike exceeding 1.5 flux units in absolute detrended light | 2.37 ± 0.46 | 1.41 ± 0.51 | .002 / .014 |
| Omit highest leverage sequence in each year | 2.58 ± 0.93 | 1.89 ± 1.00 | .045 / .053 |
| Measure below 1600 Å, predict with longer UV | 2.79 ± 1.01 | 2.09 ± 1.23 | .044 / .059 |
| Measure above 1600 Å, predict with shorter UV | 2.14 ± 0.34 | 1.47 ± 0.47 | .001 / .002 |

A single deletion leaves the 33 s contrast at 1.13–2.12 in 1992 and 2.69–3.67 in 1993. The unadjusted year-only 33 s tails are 0.148 and 0.0156. Applying the **1992** directions to 1993 without phase adjustment gives 2.93 ± 0.71 and 1.54 ± 1.10 points (8 and 32 of 512). This is a transfer check, not a second independent release. Allowing separate broad directions gives 2.29 and 1.60. Including the UV line neighborhoods gives 1.89 and 1.38, a smaller contrast. FOS wavelength shifts and line contamination discourage a temperature fit.

A steady pulse multiplied by grey throughput predicts the same **fractional** change at both frequencies. For one mean UV increment the fitted changes were 21% and 11% (1992), 34% and 12% (1993). The difference is 15.7 ± 5.3 points, approximate restricted tail .015, dropping to 10.3 ± 8.1 within pointings (.179). This tests a common scalar, not chromatic losses or intrinsic pulse variability. Allowing free orbital sine and cosine terms on every spin quadrature yields 2.57 ± 0.63 at 33 s, adding the second orbital harmonic gives 2.44 ± 0.86. Each campaign spans barely more than one orbit.

After subtracting the mean wave, no comparison at 180 offsets (±3–11.9 mHz) matches either color gap. These controls are correlated and avoid the closest spin sidebands. Rotating paired residual scores together within Hubble orbits gives 1 and 26 of 8,192 absolute contrasts as large. This conditional test keeps actual wave changes as noise. A stronger check rephases the entire two-color residual series and injects slightly jittered pulses, including a third harmonic, before refitting brightness, carrier and the full decision. In 256 draws per scenario, at least one component passed in 5 with a stationary pulse, 3 with an equal 2% response, and 237 with an added 2% UV-only response (194 fundamental, 187 harmonic). The same perturbations compare scenarios. This measures sensitivity on the observed flicker, not the chance of discovery after all research choices.

## Priority and history

Checked 2026-12-29 at J2000 20:40:09.16 −00:52:15.1. [SIMBAD](https://simbad.cds.unistra.fr/simbad/sim-id?Ident=AE+Aqr) via the IDIA mirror returned 705 bibliographic associations. We screened titles for oscillations, flares, UV and spin history. [VizieR](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=I/355/gaiadr3) and [VSX](https://vsx.aavso.org/vsx/index.php?view=detail.top&oid=904) agree on the cross-identification. Searches included AE Aqr, AE Aquarii, TIC 248138854, HIP 101991, Gaia 4226332451596335616, 2MASS J20400915−0052151 and the sky position. The arXiv API returned 63 and 36 records for the two names, none in the explicit November 29–December 29 submission queries. Zenodo's long name returned a radio/gamma-ray study, with no matching paired UV result identified. OpenAlex returned HTTP 429 on the dated search and title lookup despite successful individual work lookups earlier. **Priority unresolved.** No claim of being first.

[The 1979 discovery](https://articles.adsabs.harvard.edu/pdf/1979ApJ...234..978P) already discusses nearby quasi-periodic flare signals. We checked the [1994 analysis](https://articles.adsabs.harvard.edu/pdf/1994ApJ...433..313E), especially §4.1 and Table A1, the [1995 two-campaign account](https://articles.adsabs.harvard.edu/pdf/1995ASPC...85..392E), the [flare summary](https://doi.org/10.1017/S0252921100038513) and the [recent same-data spectral comparison](https://arxiv.org/abs/2508.00990) including the FOS wavelength caveat. [Rodriguez et al.](https://arxiv.org/abs/2610.10689) discuss a different fast propeller. The question left here is differential pulse response in two simultaneous channels, not the existence of hot spots, flares or spin modulation.
