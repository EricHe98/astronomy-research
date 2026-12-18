# LMC eclipse sample journal

## 18 December 2026 · Inputs and control design

The [selection](SELECTION.md) and 27-row [ledger](sample.csv) were committed at 54739c9 before measuring a new field. Two systems had been seen in the pilot. All 25 prospective targets remain in the denominator. The [control footprints](fields.json) and cutout code were committed at 6c3441c before retrieving control fields. The [estimator](MEASUREMENT.md) was committed at a5d6694 before inspecting a control difference. The WFI01 pair was inspected as a diagnostic of this fixed estimator. A single comparison showed an apparent 5.9% deficit and several windows failed the area cut. No thresholds were adjusted. The two widest possible failure modes are a bright neighbour leaving subtraction residuals, and screening out fields so heavily that few new binaries can actually be assessed.

### Historical crossmatch and optical predictions

The [earlier catalogue comparison](prior_positions.csv) uses the same OGLE identifier within a 20″ cone in [Pawlak et al. 2016](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/AcA/66/421). Coordinates are old minus new, positive to the east and north, without a proper-motion adjustment. The 11 same-ID matches among 25 are within 0.113″ of the [updated coordinates](https://arxiv.org/abs/2503.15596). For 14 there is no same-ID row in the cone. This is not an exhaustive alias search. OGLE-IV designations are absent in two earlier entries. For 12961 the designation changes with no shift at published coordinate precision. None of this proves which near-infrared peak dims. The pilot, 31706, was selected partly for a suspected mismatch and had an unusually large 0.620″ change. It would bias any attempt to estimate the fraction from new fields.

The [optical diagnostics](optical_windows.csv) use the geocentric planning approximation from the original coverage calculation. For each selected phase, evaluate the archived ten- and seven-harmonic OGLE I fits and a separate interpolant from phase bins with at least three observing nights. The latter combines same-night measurements within a bin before taking its median. Predict contrast as one minus the ratio of the median primary flux to the median baseline flux. Flag baseline losses of at least 5% relative to the bright tenth-percentile magnitude, or at least 10% of baseline times with more than 10% loss under any available model. This detects contamination and also flags a broad out-of-eclipse wave. The thresholds are descriptive safeguards added after the pilot. They cannot validate the 2026 ephemeris.

For 23 prospective systems neither date triggers that reference warning. The main predicted contrast spans 14.3–49.5% and the night-binned version spans 15.8–50.7%. **These are optical planning values only.** Differences in colour, third light, eclipse shape, timing and the position of the aperture limit their use as infrared predictions. 13714 has the lowest main prediction in the early window.

Two objects fail the original 250-measurement optical support screen. In 12944 the direct medians of nightly measurements give 19.063 versus 18.437 I mag on 11 and 29 nights. For 12496 they give 18.323 versus 17.887 on 3 and 23 nights, with data ending at HJD 2457709.71. These checks compare broad catalogue phase windows. They cannot test every selected instant, and the sparse cases remain flagged. No rows or Roman exposures have been discarded on that basis.

### Calibration decisions to audit

Cross-date positions refer to the strongest baseline peak in each common search circle. A jump of at least 0.175″, half the distance used in the wrong-star test, is recorded as a possible identity switch. Report the positional scatter both with and without these jumps and require at least five matched windows for a positional estimate. That additional minimum is a caution chosen after the WFI01 diagnostic. It is not a scientific threshold. For detector deletion, retest the sample-size rule as well as the 5% rule. Use 2,000 draws of entire control fields, seed 10181218. The two detector dates are never combined to increase the number of independent fields.

Next, finish acquisition and checksum verification of the disjoint controls. Reproduce the false-deficit and positional screens before any decision about the science sample. No new target extraction has been authorized by the results so far.

### Replaying the two previously studied binaries

The [replay](pilot_replay.json) used only the 26 early and 123 later images already examined in the common pilot field. They are a selected subset of the 795 pointings, so this checks the new measurement on known sky structure. It does not estimate recovery or validate a new event. All 149 registered. The brightest baseline peak in **both** circles falls in the 50–150 band under this implementation. The rough 39 and 25 values in the design note do not describe these brightest peaks. Keep the original bin edges.

| System | Primary / reference samples | Area usable | Outcome |
|---|---:|---:|---|
| 31706 early | 4 / 11 | 91.1% | One peak at 29% of maximum has 3 qualifying primary samples, needs 4 |
| 31706 later | 25 / 48 | 86.8% | One peak at 26% has 17 qualifying primary samples, needs 18 |
| 12694 early | 5 / 10 | 93.3% | Largest deficit is 28.6% of the brightest peak, 0.837″ from it and 0.023″ from a resolved alternative |
| 12694 later | 12 / 66 | 82.2% | Fails the minimum area of 85% |

Neither binary yields a two-date identification. In 31706 the two strongest peaks themselves pass the coverage check. A fainter peak can still veto the search because the missing light could occur there. The one measurable 12694 date has no qualifying replication. No adjustment to these rules was made. The ratio in the table is a smoothed image statistic, not an intrinsic eclipse depth.

### Control decision and stop

All 480 off-target stamps from 352 files passed the checksum replay. Image plane reads totalled 5.117 GB and the compressed cutouts occupy 81.7 MB locally. All 30 field-date reductions reproduced. [Offline checks](audit.py) recover both passing strata, the complete 762-row window ledger and nine passing positional fields. Fifteen potential systems survived field calibration, including two with a detector change. No new target images were measured.

At e00dcc6 we froze the [conditional grid](RECOVERY.md) using the experience of these fields. The [replay](recovery.json) gave 12/12 versus 3/12 at the 28% reference loss. The latter is below the minimum half. All nine failures were low amplitude. [Changing the rule afterwards](thresholds.json) recovers as many as 11/12 at three scales, a reason to test a different rule on independent data. It cannot rescue the current one. All 25 [prospective systems](dispositions.csv) stay unresolved. The planned study is closed as an [inconclusive research record](README.md). No new discovery or astronomical rate is claimed.

**Next step.** Check public designations, astrometry, independent epoch coverage and the practical search area for all eight moving-object candidates. Require a second date capable of discriminating competing tracks before any target-pixel work. Reopen this eclipse project with independent calibration across contrast, separation and masking.
