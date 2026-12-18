# Inconclusive — How often does the brightest star lead us to the wrong target?

**Maintainer’s brief · Inconclusive · Calibration record · 18 December 2026**

An eclipse can tell us which member of a close pair to study. When one fades, subtracting the two pictures should show where the light went missing. We wanted to know how often a spectrograph pointed at the brightest infrared star would miss the eclipsing system.

**We stopped before looking at any of the 25 new targets.** Our method favours the very star we wanted to test. In 12 real comparison scenes we made each star in turn lose 28% of its measured peak light. Our original test accepted the brighter star in all 12 scenes and the fainter star in just three. The other nine were too weak to count. Treating them as evidence for the brighter star would produce a misleading answer.

![Recovery at four imposed depths for bright and faint peaks, with the weakest measurement and the two amplitude screens for each of the 12 pairs at 28%.](recovery.png)

**What an expert would challenge first.** We chose a strict rule for accepting a dip. Reducing the multiplier from five to three raises fainter-star recovery from 3 to 11 out of 12. The same small set of fields helped set the rule and test it. A looser rule needs a fresh test on other fields with known eclipses and on stars where false dips would be easy to mistake for real ones.

**The second concern is which pairs survived.** Only 12 distinct configurations in eight fields supported the comparison. A blend, a masked pixel or the wrong neighbour can exclude a difficult case. An experiment that starts with the easy pairs overstates how well a survey would work. An expert could use this record to design a better test, but could not quote a frequency of wrong identifications from it.

## Specialist report

### Prior work and the comparison made here

| Prior work | Earlier value or method | This investigation |
|---|---|---|
| [Pawlak et al. (2016)](https://arxiv.org/abs/1612.06394) and [Głowacki et al. (2025)](https://arxiv.org/abs/2503.15596) | Updated OGLE collection has 63,252 LMC binary systems, including ellipsoidal variables. Pilot 31706 moved 0.620″ between catalogue positions | 11/25 prospective same-ID matches in a 20″ cone, all within 0.113″. No same-ID match in that cone for 14. [Old and new values by star](prior_positions.csv) |
| [Muraveva et al.](https://arxiv.org/abs/1406.2494) | 999 near-infrared VMC light curves for a different sample of hot binaries | 25 new non-contact systems selected optically. No comparable infrared incidence estimate |
| [Rubin, 16 December, unreviewed](https://skydex.org/roman-lmc-wfi01-shallow-dips) | 22 shallow candidates among 101,313 WFI01 light curves, fitted depths 0.71–2.90% | Different question on overlapping observations. None counted as validation. Our controlled impositions span 15–56% of a component peak |
| [Alard & Lupton](https://arxiv.org/abs/astro-ph/9712287) and [Günther et al.](https://arxiv.org/abs/1707.07978) | Image subtraction and positional tests for blends | Registered and smoothed local difference images with a search for both signs of residuals. No spatially fitted convolution kernel |
| [Earlier Roman pilot](../README.md) | Two peaks separated by 0.618″ at 31706. Probable localization, both full depth tests failed | Replayed 149 existing frames. Neither 31706 nor comparison 12694 clears the new two-date coverage test |

See the [pre-measurement search and design](SELECTION.md) for searches by identifier, position and dataset. No priority claim. The OGLE team found and catalogued these systems. The test here concerns how to follow them up.

### Physical parameters and scale

| Quantity | Value | Meaning |
|---|---:|---|
| LMC reference distance | 49.59 ± 0.09 statistical ± 0.54 systematic kpc | About 162,000 light years from [Pietrzyński et al.](https://arxiv.org/abs/1903.08096). Individual membership and depth unknown |
| Search for an alternative | 0.35–1.20″ | About 17,400–59,500 AU or 0.084–0.289 pc in projection at that distance, using AU = arcsec × pc. The peaks could be unrelated stars. They are not the two components in the close eclipsing orbit |
| Actual distinct trial separations | 0.597–1.175″ | Little information near the 0.35″ floor. One distinct test below 0.60″ |
| [Period and maximum light](sample.csv) | 0.464–1.513 days, I = 17.897–20.450 mag | Ranges of catalogue values across the 25, about 11–36 hours per orbit |
| Primary I depth | 0.357–0.907 mag, 28.02–56.63% | Fraction lost is 1 − 10^(−0.4 ΔI). Infrared colour and blending can change it |
| Median predicted I deficit in our windows | 27.9% early and 28.5% late | Main optical fit for 23 systems. Medians over three methods span 26.8–28.2% and 27.4–28.9%. No infrared prediction for an individual star |
| Measured stellar masses, temperatures and intrinsic infrared depths | Unknown | Trial strengths are local peak fractions. A spectrum or calibrated resolved light curve would be needed |

### Methods

**Selection and use of data.** [Roman programme 1018, dataset M](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/high-cadence-time-series-datasets) supplies 216 F146 pointings on 17 November and 579 on 29–30 November 2026. The [footprint screen](../coverage.json) found 1,399 OGLE systems and 754 on both dates. Excluding flagged doubles, requiring non-contact classification, maximum I of 17–20.5 mag, primary depth ≥0.35 mag and at least six primary and ten reference samples per date left 27. Two had already been examined. Of 19,875 planned target–exposure pairs for the remaining 25, 2,431 fall within 0.04 cycles of primary and 7,591 at absolute phases 0.15–0.35. The other 9,853 mix shoulders and possible secondary eclipses. Another 69 programme exposures fall outside the fixed dataset. A wider selection could constrain the light-curve shape better.

The [optical checks](optical_windows.csv) used both archived harmonic fits and nightly phase-bin medians at approximate heliocentric phases. Among 23 supported cases no method flagged the reference window. Systems 12944 and 12496 fall below 250 good optical observations. They retain sparse direct comparisons in the [journal](JOURNAL.md). The control stop below meant that **zero** of the 19,875 planned new measurements were made. The [25 dispositions](dispositions.csv) are all unresolved. There are zero adjudicated systems, so the possible fraction is still 0–100%.

**Test of the sky background.** Before target work we placed one [off-target field](fields.json) per ordered detector pair, at least 42.415″ from every sample centre. Each comparison mimics a six-frame event against ten reference frames at the opposite end of the run. We reversed the order on the later date. This uses 32 of 795 pointings per field and all 480 planned cutouts from 352 detector files. These are short, widely separated windows designed to expose drift. They miss intermediate positions and have less averaging than many real eclipses. The dates vary photons, pointing and time. The field, band, processing and some detectors are shared.

We used [L2 count rates](https://roman-docs.stsci.edu/data-handbook/wfi-data-levels-and-products), rejecting non-finite data, non-positive uncertainties and the two low [quality bits](https://roman-docs.stsci.edu/data-handbook/wfi-data-levels-and-products/data-quality-information). Register to at least six propagated Gaia DR3 stars per cutout, smooth at 1.05 detector pixels and sample every 0.045″. Estimate relative gains from distant baseline stars. Subtract the test median from the reference median. The [measurement specification](MEASUREMENT.md) fixes the weights, masks and cutoffs. Every 1.2″ circle requires 85% area and coverage on each peak above one fifth of the maximum. A qualifying neighbour is 0.35–1.20″ from the brightest and at least 20% as strong. The maximum absolute residual is the larger of the strongest apparent dip and brightening, divided by the brightest smoothed reference peak. True variables can enter this comparison.

![Observed control tails and error bars on common axes. The worst crowded control contains a bright source just beyond the search circle. Grey masks vetoed the earlier binary at right.](controls.png)

*The largest apparent crowded loss is 17.5% of the brightest peak inside the search circle. It lies near the boundary in field 04-04, 1.76″ from the eligible alternative. The bright source just outside the boundary illustrates the problem with attributing that residual to the neighbour. The right image shows the actual 31706 field where an incompletely sampled peak blocked recovery.*

**Selection losses.** All 480 images registered. Of 381 common sky windows on each date, 152 and 181 were usable. The mutually exclusive losses were 102/104 outside brightness range, 111/78 masked, 13/15 failed normalization and 3/3 empty, respectively. Nine early and five later usable windows exceeded 5%. There were 15 single-date displaced-loss geometries and nine displaced gains across both dates. None repeated within 0.10″ among the 113 windows usable twice. The windows overlap and most were never eligible for the entire paired test. Zero repeats cannot set a per-star false-alarm probability.

### Error budget and decisions

The table gives the 95th percentile of the absolute residual in percent of the brightest peak, with the central 95% range from 2,000 resamples of whole fields in brackets. The counts are evaluable windows. For each date and each detector omission the original rule required at least 20 windows across five fields and a percentile below 5%. The intervals describe instability across fields. They are not confidence limits on an individual eclipse.

| Peak in DN/s | Neighbour | 17 Nov, n and % | 29–30 Nov, n and % | Two-date result |
|---|---|---|---|---|
| 8 to <20 | No | 15 · 5.47 [3.35–7.91] | 18 · 5.26 [2.13–7.42] | Too few and high residuals |
| 8 to <20 | Yes | 45 · 5.32 [3.15–16.28] | 44 · 5.63 [2.22–9.33] | High residuals |
| 20 to <50 | No | 23 · 6.01 [2.41–12.48] | 31 · 2.22 [1.90–2.98] | Early failure |
| 20 to <50 | Yes | 32 · 3.38 [2.77–6.03] | 50 · 2.51 [1.94–5.68] | Pass, both upper ranges exceed 5% |
| 50 to <150 | No | 28 · 2.81 [1.87–2.85] | 25 · 2.10 [1.09–2.23] | Pass, no qualifying alternative |
| 50 to <150 | Yes | 9 · 2.54 [2.01–2.54] | 13 · 1.66 [1.39–1.69] | Too few |

**Position uncertainty.** Use the largest of a 0.05″ floor, each date’s 95th percentile leave-one-star-out residual and the 95th percentile displacement of matched bright peaks. Two of 113 bright peaks jumped at least 0.175″. These are possible identity changes. We report [all shifts](control_pairs.csv) and [both versions of each scatter](control_decision.json). On 12-12 the matched floor is 0.050″ but the all-pair percentile is 0.957″. Requiring five stable matches was an added precaution after the first diagnostic. Nine of 15 fields passed. Three lacked five matches and three exceeded 0.10″. This left 15 of 25 potential targets, only two of the six detector changers. Five targets failed on match counts and five on scatter.

**Conditional recovery.** Only the middle paired band can answer the original question under the calibration rules. From the 32 early paired windows, 11 failed the field test. On the remaining 21, three later windows were masked, two switched the brightest peak, one changed band, one lost the original alternative and one had no qualifying neighbour. Thirteen windows survived. Two shared a primary position. Keeping the first by centre name gives 12 distinct configurations across eight fields.

The [recovery protocol](RECOVERY.md) was committed after the comparison windows were measured and before imposing a loss. At the early bright or alternative position we added the image of a star measured on a different detector to each observed difference image. This is the sign of missing light. The peak loss was 0, 15, 28, 40 or 56% of that component's measured peak on that date. We searched the original and locally plane-subtracted residuals. All four positions must agree within 0.10″, clear the amplitude threshold and select the same peak, with ≥0.35″ displacement for an alternative. This is a conditional experiment with constant depth and fixed masks and gains. It does not vary ephemeris error, Poisson noise or eclipse shape. A neighbour's light in a peak can inflate the imposed signal. One donor supplied all qualifying early profiles and two supplied the later profiles.

| Imposed loss | Brightest star recovered | Fainter star recovered | Fields with at least one fainter recovery |
|---|---:|---:|---:|
| 0% | No accepted loss | Same null | 0/8 |
| 15% | 11/12 | 0/12 | 0/8 |
| 28% | 12/12 | 3/12 | 3/8 |
| 40% | 12/12 | 8/12 | 6/8 |
| 56% | 12/12 | 12/12 | 8/8 |

The multiplier of five applies to the maximum root mean square of the paired control extrema over full and detector-deleted samples. The required losses were 12.39% early and 9.06% late relative to the brightest star. These are screening rules, without Gaussian significance. At a 30% peak ratio, a 28% component eclipse removes about 8.4% of the bright peak. It will usually fail even at the right position. At 28% the fainter recoveries were 0/7, 2/4 and 1/1 at peak ratios below 0.35, 0.35 to below 0.60 and at least 0.60. By separation they were 0/1, 3/5 and 0/6 below 0.60″, 0.60 to below 0.90″ and at least 0.90″. Contrast and separation covary. These data cannot isolate a separation effect.

Omitting one field or detector at a time gives 18–30% recovery of fainter 28% losses and 60–80% at 40%. These are sensitivity ranges from the observed fields. The [grid ledger](recovery.csv) keeps all 320 planned rows including unavailable cases and repeated nulls. Before removing the duplicate window the 28% fainter-star tally was four recovered, nine weak and 19 unavailable. No null or bright-star trial passed as a displaced alternative. The requirement of at least half recovered in **both** roles and at least three fields failed. The [full results](recovery.json) include every omission.

### Strongest objection and what would change the answer

**Is this simply an overly conservative rule?** Yes, the size of the effect depends strongly on that choice. In the [post hoc check](thresholds.json) at 28%, requiring four control scales recovers 5/12 fainter stars and three recovers 11/12. With the amplitude test removed the positions alone recover all 12. No unmodified case was accepted under those alternatives in these 12 scenes. The evidence is too sparse and reused to validate a new rule. The finding is a failure of this particular design to support the proposed frequency measurement. It implies no general limitation on Roman's angular resolution.

To reopen, freeze a new criterion on a training set and apply it to fresh detectors and epochs with real labelled eclipses, a larger set of matched nulls and full-cadence time-varying signals. Include masked cases and bright stars just outside the aperture. Demonstrate coverage near 0.35″ and below a peak ratio of 0.35. A calibrated catalogue could suit *The Astronomical Journal*. This record is incomplete for that purpose.

[Reproduction instructions](REPRODUCE.md) · [All search windows](control_windows.csv) · [Registration ledger](control_registration.csv) · [Archive versions and checksums](control_inputs.json) · [Research journal](JOURNAL.md) · [Credits](../../../CREDITS.md)
