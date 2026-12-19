# M13G’s infrared signal repeats on a second Roman detector

**On this branch** · [Probable colour effect in 14 close pairs of stars](investigations/kepler-eclipses/REPORT.md) · [Evidence figure](investigations/kepler-eclipses/eclipses.png) · [Reproduction](investigations/kepler-eclipses/REPRODUCE.md) · [Inconclusive simultaneous Gaia test](investigations/kepler-eclipses/GAIA.md)

The [updated M13G analysis](https://github.com/EricHe98/roman-m13g/pull/1) uses 719 of 722 October exposures after the 90-exposure pilot described below.

The black-widow pulsar **PSR J1641+3627G** in the globular cluster M13 has a companion that orbits it every 2.89 hours. When the companion turns its pulsar-facing side toward us, the system brightens in the infrared. We see that pattern in two sets of Nancy Grace Roman Space Telescope observations taken 33 days apart.

[Read the findings](FINDINGS.md) · [Reproduce the measurement](REPRODUCE.md) · [Browse the code](scripts/) · [Data sources and credits](CREDITS.md)

![Roman F146 light curves folded on the radio orbit and maps of the varying light in October and November](evidence/m13_two_epoch_orbit.png)

The left panels show brightness changes over one orbit. The right panels locate the varying light relative to the radio position and nearby Hubble stars. Detector orientation changes between visits.

## What the short exposures reveal

[Stefano Ivan Stinga](https://doi.org/10.5281/zenodo.25110624) reported the October signal and found the November stacks inconclusive. We used the [radio orbit measured by Yin et al.](https://arxiv.org/abs/2508.05998) to test the individual November exposures. Combining those exposures into eight visit averages retains only **34%** of the expected response to a sinusoid at this period. The short exposures preserve the variation within each visit.

| Roman WFI F146 | Exposures fitted | Semi-amplitude (µJy) | Phase of sinusoidal maximum |
| --- | ---: | ---: | ---: |
| [2 October 2026 · WFI02](evidence/m13_G_10_lightcurve.csv) | 90 | 0.0657 ± 0.0077 | 0.7255 ± 0.0175 |
| [4–5 November 2026 · WFI14](evidence/m13_G_11_lightcurve.csv) | 721 | 0.0591 ± 0.0026 | 0.7134 ± 0.0048 |

The phase difference was **−0.012 ± 0.018 cycles**. The November signal lies 17 milliarcseconds from the predicted radio position. This agreement across two detectors supports the association with M13G. The shape and timing favor heating of the companion. The data leave its temperature, true mass and mass-loss rate undetermined.

Uncertainties here describe statistical scatter. The measured flux scale depends on the five-pixel point-spread function normalization, injection recovery and preliminary commissioning calibration. The time of peak brightness depends on the waveform model. [Uncertainties, controls and limitations](FINDINGS.md#physical-interpretation-and-limits)

## Check the numbers offline

With Python 3.12, run this command from the repository root. It requires no package installation or data downloads.

```sh
python scripts/check_lightcurves.py
```

The script refits both corrected light curves, compares the target with the control tables and checks the November exposure selection. The [full procedure](REPRODUCE.md) starts with individual detector images and includes the [test definition](evidence/M13_NOVEMBER_TEST.md), [selection ledger](evidence/m13_nov_selection.csv) and [decision checks](evidence/m13_nov_decision.json).

**Status · 18 December 2026.** This is a public code and data release. OpenAI Codex designed and executed the analysis and drafted the findings under human direction. The test was fixed locally before measuring the November target. This analysis has had no peer review or external validation. The original October detection belongs to Stinga.
