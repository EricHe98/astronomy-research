# Inconclusive — Can old pulse timings make one Roman image a reliable distance estimate?

**The timing helped in November and failed an October test.** For 193 stars with long infrared records, using an old optical clock cut the error of a single November measurement by about a quarter. In a separate comparison of 188 stars in October, a few extreme errors erased the benefit. The strongest apparent change was a factor of 44 in fitted brightness, yet a bright core remained in the images. That is why we cannot recommend applying the correction blindly.

**Scientific use.** Someone planning a distance survey can use the measured error budget to decide when to request another visit and when a clock correction is worth testing. Check repeat measurements of nearby stars first. If they disagree by as much as the pulsation signal, a more precise clock will not solve the problem.

[Maintainer’s brief](BRIEF.md) · [Reproduce and audit](REPRODUCE.md) · [Selection before photometry](SELECTION.md) · [Research log](JOURNAL.md)

![Predicted changes tested on three dates, plus the separate test of whether source shape predicts large errors](comparison.png)

The left panel shows the reduction in root-mean-square (rms) error relative to predicting no change. The right panel asks a different question. Does a broad-looking source warn of a large error? That warning looked useful on 24 October and did not hold up in November. The same 287 stars appear in both fixed-position November rows. Their results are correlated.

## What the experiment measures

An RR Lyrae star expands and contracts. An exposure near maximum light makes a star look too close if that instant is taken as its average. A period of 0.566 days means nearly 9,500 cycles since the typical optical reference date. A small error in that clock can accumulate. The practical question is whether knowing the optical period, time of maximum and amplitude is enough to predict a useful correction **without fitting a new infrared light curve for that star**.

An intensity mean is the magnitude of the average flux over one cycle. The experiment estimates the difference between one F146 exposure and that mean. It does not measure an absolute luminosity, a distance to the Large Magellanic Cloud (LMC), or the full uncertainty of a distance ladder. Distance error here always means the effect the measured magnitude difference would have *if everything else were known*.

## Prior work and new measurements

| Source | Previous number or method | What changes here |
|---|---|---|
| [Soszyński et al. 2016](https://arxiv.org/abs/1606.02727) and [2019](https://arxiv.org/abs/1907.02073), [OGLE LMC files](https://www.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/rrlyr/) | The two single-mode files used here contain 29,151 fundamental RRab and 10,198 overtone RRc. They supply the classifications, periods, I-band maxima and amplitudes. | 933 objects in at least one November program 1018 footprint, 509 in both. These are known stars. |
| [Braga et al. 2019](https://arxiv.org/abs/1812.06372), standard single-point method | JHKs templates gave mean offsets below 0.01 mag with 0.04 mag scatter in their test. | For 193 selected RRab in the broader F146 band the mean residual is +0.002 mag and rms 0.086 mag. Different optical anchors, objects and bands prevent a ranking. |
| [Fung, 15 Dec 2026](https://skydex.org/roman-lmc-leavitt) and [Cao et al.](https://github.com/macrogrants/skydex/pull/1037), unreviewed | 321 RR Lyrae in an earlier two-pass distance-law study. A separate blind search counted 742 OGLE RR Lyrae on searched stars. | The present sample requires an existing clock and measures snapshot prediction error. There is no blind period recovery or new-star count. |
| [Cao et al., PR 1065](https://github.com/macrogrants/skydex/pull/1065), unreviewed, found in the subsequent GitHub audit | For 367 unsaturated RR Lyrae used as controls, the slope against a predicted two-block change was 0.042 ± 0.033, consistent with smearing. | We predict the phase at individual exposures before averaging. A 21.2-hour block spans about 1.56 cycles at the median period. A median-time prediction and an integrated one answer different questions. |
| [Balabhaskaran, 17 Dec 2026](https://skydex.org/roman-lmc-rr-lyrae-eight-filter-pl), [analysis PR](https://github.com/macrogrants/skydex/pull/2145), unreviewed | 293 stars. F146 period–luminosity slope −2.03 ± 0.08 mag/dex with 0.10 mag rms. Fits four harmonics to each star's infrared time series and transfers them to other filters. | A population template learned from other detectors. The 0.116 → 0.086 mag result measures errors within individual stars. Some photons are shared. |

[Marconi et al.](https://arxiv.org/abs/2610.34441) model Roman pulsations. [VMC XLII](https://academic.oup.com/mnras/article/504/1/1/6206842) studies LMC near-infrared distance relations. The narrower contribution here is a transfer test with measured failure rates. The search does not establish priority for optical timing corrections. See the [prospective literature and sensitivity review](SELECTION.md) and [dated log](JOURNAL.md).

## Physical parameters

| Quantity | Value | Interpretation and limits |
|---|---|---|
| Optical period and amplitude | Medians 0.5661 day (13.59 h) and 0.555 mag peak to peak | OGLE I band, 193 primary stars. The optical mean I magnitude has median 18.742. |
| Predicted clock drift | Median 0.0157 cycles, about 13 min at the median period | Formal period contribution over the baseline. It omits period evolution, timing-zero uncertainty and modulation of the pulsations. |
| Roman brightness | Median intensity mean 19.50 AB mag, interquartile range 19.39–19.60, or about 57 µJy at the median | F146, 29–30 November. AB magnitude = 31.4 − 2.5 log₁₀(flux in nJy). Includes any unresolved light. The quartiles describe the spread among stars. |
| One-exposure error | 0.116 → 0.086 mag rms in the selected sample | Small-error distance equivalents about 5.4% → 4.0% from ln(10) × rms / 5. These estimates include measurement scatter in this observing window. |
| Beyond 5% in distance equivalent | 36.5% → 16.5% of measured snapshots after equal weighting by star | Calculated directly as abs(10^(Δm/5) − 1) > 0.05. The threshold is asymmetric in magnitude. This is neither a fraction of unique stars nor a confidence limit on LMC distance. |
| Absolute distance, depth, reddening, metal abundance, temperature and mass | Unmeasured | The same-star comparison removes the need for an adopted absolute luminosity. It does not determine these quantities. |

## Methods

### Cohort and time stamps

The [selection](SELECTION.md) was committed in [69407c2](https://github.com/EricHe98/roman-m13g/commit/69407c2) before reading the Roman time series. The [optical ledger](optical_parent.csv) includes single-mode OGLE stars inside at least one F146 detector polygon in 1018, allowing a 5″ edge margin. Double-mode stars have more than one clock and are outside this model. There are 679 RRab and 254 RRc in the union, of which 362 and 147 have geometric coverage in both windows. Actual measurements determine usability. Fifteen primary stars with adequate measurements were outside that conservative margin in one window. Restricting to the other 178 gives 0.116 → 0.086 mag again.

We used [Balabhaskaran’s public time series](https://huggingface.co/datasets/vishnu597/roman-wfi-lmc-timeseries-variables/tree/4cb0683ff2838b86e0657e09fce8caef86cb4100), a filtered sample of 4,076 variables from roughly 1.87 million sources. It selects strong, smooth variations, normalizes exposure scales and merges nearby detections. We use its positions, times, fluxes, errors and flags. We do not adopt its classes, periods or fitted amplitudes. Every time stamp is considered. Of 865 F146 visits, 864 have time-series measurements. The 25.30 s setup exposure on 17 November is absent. Adding it would increase the early count by one exposure out of 217. The other 216 early and 648 late exposures each last 66.41 s.

A unique match within 0.35″, finite positive flux and error, no upstream flag, ≥150 early and ≥500 late detections and a maximum late circular phase gap ≤0.05 cycles are required. Of 933, 423 were unmatched, 198 failed only the early count, 23 only the late count and one both. No further phase-gap losses. Of 288 usable stars, 193 RRab and 42 RRc have no OGLE remark and propagated formal drift below 0.05 cycles. We retain the other 24 and 29 as diagnostics. The [November ledger](november_ledger.csv) records individual losses. Unmatched stars do not count as negative detections.

We convert UTC midpoint to reduced heliocentric Julian date using MJD − 49999.5 plus the projected Sun-to-Earth light time. Earth stands in for Roman near L2, with an error of order five seconds. That is small compared with the drift of the optical periods. Phase is the fractional part of elapsed time since OGLE I maximum divided by the period. The formal drift estimate is elapsed days times period error divided by period squared. An early implementation missed the 50,000-day origin shift. That invalid run and the correction are documented in the [log](JOURNAL.md). The offline check now tests the convention against a known epoch.

### A prediction made without the test star

We integrate late flux over a cycle using circular trapezoidal weights. Each point gets half the phase gap on either side. Each star contributes total weight one. The model for flux divided by its intensity mean is one plus I amplitude times four cosine and four sine terms at harmonics 1–4 of optical phase. We fit coefficients by weighted least squares, separately by pulsation mode, on the primary-quality stars of the **other** late detectors. We do not adjust the phase or amplitude to fit an individual test star. Only the scoring reference uses its later infrared light.

The predicted magnitude departure is −2.5 log₁₀(model flux ratio). Subtract it from the early magnitude, then compare with the later mean. Average squared errors across available snapshots of each star and average those values equally across stars before taking a square root. This gives 39,100 early points and 123,012 late measurements for the primary 193 stars. The unit of comparison is a star, never 39,100 independent trials. All residuals enter, even when the prediction makes the estimate worse. The [per-star table](november_test.csv) stores **mean squares** for the rms columns, signed means for biases and fractions for tails.

### Transfer to other dates

We read all 432 F146 Level 4 catalogues from programs 1041 and 1008, 17,016,308 rows across 18 detectors, four exposures on 18 October and twenty on 24 October. A target can be off a particular detector or between chips. Of 474 stars on both dates geometrically, 282 have usable pairs. Among 317 primary-quality RRab, 19 lack only the first date, 93 lack only the second and 17 lack both, leaving 188. There are 79 outside the November variable selection. The individual [exposure counts](october_counts.csv) and [star outcomes](october_ledger.csv) include all exclusions.

The first test requires a unique positive point-spread-function (PSF) flux with valid error and zero PSF flag within 0.35″ of the optical position on each date. A PSF is the image a point of light makes on a detector. For each date we average measured magnitudes and predicted departures over the actual times. We compare their changes, later minus earlier, with the error from predicting no change. This tests timing and amplitude transfer. It cannot directly validate the absolute intensity mean. Some stars and the instrument are shared, while photons, dates, detector placements and catalogue handling change.

For local calibration we selected up to 60 references within 3–45″ at 25–120 µJy on 18 October, at least 0.7″ from neighbours and over 1.5″ from the optical RRab/RRc and upstream variables. Subtract the median change of at least ten paired references. We also score the unadjusted changes. For a reused reference take the median of its local residuals before measuring the field scatter. Other variables can survive. Isolated controls may underestimate errors at blended targets. The [reserve protocol](RESERVE.md) specifies the later position test, including every failure condition.

## Error budget and tests that could have failed

| Source of error | Observed scale or control | Consequence |
|---|---|---|
| Number of useful stars and shared calibration | 193 primary stars on 18 detectors, 3,000 detector resamples. Refit on each draw, excluding all copies of the held-out detector. | 95% ranges for rms are 0.110–0.122 mag before and 0.079–0.095 after. Fractional gain 25.8% (19.0–30.7%). Deleting one detector at a time leaves at least 24.3% improvement overall. |
| Unequal success | 165/193 stars improve. WFI06 worsens by about 1%. WFI14 and WFI17 have little net improvement. | The average is not a promise for a particular star, detector or field. |
| Mean estimate | Equal weighting of 20 phase-bin flux means gives 0.1163 → 0.0863 mag. Largest individual change in the reference is 0.0021 mag or less. | Small compared with the empirical scatter. Same photons, so this only checks the estimator. |
| Timing and prediction | First and last halves of 17 November give 0.118 → 0.084 and 0.114 → 0.089 mag. A half-cycle shift gives 0.166 mag. | A deliberately wrong clock hurts. Both halves share the same night and are correlated. |
| Common and differential scale | Upstream commissioning absolute uncertainty about 6% (~0.063 mag). Imposing a relative offset of ±0.02 mag leaves a corrected rms of 0.088–0.089 mag. | A common multiplicative factor cancels. Such offsets are stress tests, not an upper limit. The October local offsets show how much larger an actual inter-program mismatch can be. |
| Apparent accuracy | Mean per-star median formal early error 0.0037 mag. Actual corrected scatter 0.086 mag. | Use the measured scatter. Formal errors miss profile mismatch, crowding, stale clocks and changes in light-curve shape. |
| Residual and tail uncertainty | Average corrected bias +0.0016 mag (95% range −0.0044 to +0.0080). The 5% distance-equivalent tails have detector ranges 31.9–40.4% before and 13.8–20.2% after. | These intervals condition on one pair of time windows. No exposure bootstrap can turn them into uncertainties across seasons. |

All November gates passed. With several possible choices of clock quality, the result is less general. An exploratory split by propagated period error gives gains of 27%, 35%, 13% and −3% for 38, 92, 37 and 26 stars in successive bands ending at 0.01, 0.02, 0.03 and 0.05 cycles. These bands were examined after measuring the outcome. Narrowing the optical match to 0.2″ gives 25.3% improvement on 185 stars.

| Additional November group | Stars | No correction → corrected rms | What failed or remains uncertain |
|---|---:|---:|---|
| Remaining RRab | 24 | 0.100 → 0.102 mag | No average gain. |
| Primary-quality RRc | 42 | 0.060 → 0.048 mag | Detector interval for gain about 1–38%. The >5% tail grows from 2.5% to 4.2%. |
| Other RRc | 29 | 0.056 → 0.053 mag | Small change on a small sample. |

### The failed October test

![All paired October changes and a separate enlargement of the centre with detector intervals](october.png)

The equality line shows what exact prediction would look like. The dashed line is no change. The orange means include **every** star in each bin, even when an individual point falls outside the enlarged panel. Each interval resamples whole 18 October detectors. The groups near zero contain some of the most discrepant pairs.

The primary rms went from 0.6473 to 0.6467 mag. The gain of 0.09% has an approximate 95% interval of −1.9% to +8.5%, missing the 15% threshold. The effect also fails the deletion and control tests. Without local calibration the rms went from 0.624 to 0.620 mag. A shifted clock gives 0.667 mag after local calibration. Among the 79 stars outside the variable reduction, gains were about 0.3%. The median absolute error on all 188 fell from 0.138 to 0.073 mag, but an improvement at the centre cannot stand in for the failed whole-sample test.

The 6,894 distinct comparison stars have rms 0.584 mag even though their robust scatter (1.4826 times the median absolute deviation) is only 0.038 mag. The median local correction is −0.144 mag, with absolute values reaching 0.269. The extreme tail is real in these measurements. It makes the typical 0.0028 mag formal paired error a poor description of the uncertainty. Results for all other groups, alternative detector assignments, counts and positional cuts are in [the October output](october.json).

### The star that appeared to lose almost all its light

![The same four-arcsecond field on both dates, with a diagram showing the offset catalogue fits](field.png)

For OGLE-LMC-RRLYR-12302 the arithmetic mean fitted point-source flux changes from 60.27 to 1.38 µJy, a factor of about 44. All four second-date fits are marked extended and all eight have zero PSF and general warning flags. The fitted point moves 0.223″ between the date means. Both sets of positions lie inside the original search circle. The later fits miss the bright core.

The [eight Level 2 cutouts](field.json) show a strong light concentration at both dates. We mapped catalogue neighbours 1–25″ away to detector coordinates with a local quadratic transform. Withholding every fourth neighbour gives a 95th percentile coordinate residual below 0.001 pixel in these frames. That confirms the local catalogue-to-image mapping only. It imposes no external astrometric precision. We used the same display stretch, north up, east left, and the median of four registered images per date. A simple sum within 2.5 pixels above the median sky at 5–9 pixels gives 856–911 and 973–997 in native summed image units. Between 3 and 13 core pixels have nonzero quality bits per frame. The displayed images and sums include them. The field is crowded, so this diagnostic cannot assign all light to one star or measure its true amplitude. It does rule out using the catalogue ratio alone as evidence for a physical disappearance.

This example motivated the [exploratory morphology audit](shape.json). Of 88 stars with at least one detection marked extended, 33 had absolute corrected residuals above 0.30 mag. Of 100 never marked extended, two did. All 11 errors exceeding 1 mag were in the first group. The general warning flag was clear for every accepted measurement of these 188 stars. Removing all flagged stars after seeing the result yields 0.149 → 0.105 mag on the other 100. This is a post hoc observation. The original protocol still fails. The [pipeline documentation](https://roman-pipeline.readthedocs.io/en/stable/roman/source_catalog/main.html) distinguishes shape and fit flags. An extended appearance can arise from blends and need not identify a galaxy. [Commissioning limitations](https://roman-docs.stsci.edu/roman-news-hub/known-issues/known-issues-for-wfi-exposure-level-data-products) include incomplete modelling of the point-spread function. These data do not isolate one instrumental cause.

## What the reserved observations decided

After the October failure we committed a [second protocol](RESERVE.md) in [d4ac927](https://github.com/EricHe98/roman-m13g/commit/d4ac927) before reading program 1006 photometry. Its 93 final-focus F146 exposures add 49 on 9 November and 44 on 10 November. We used all 1,674 detector catalogues containing 176,390,714 rows. We retained the original optical-position rule and added a second match anchored to the first unique 18 October Roman detection within 0.25″ of OGLE. That position has to recur within 0.06″ at least twice per date. The field references use the same radius and minimum counts. Of 496 optical stars covered, 328 meet the RRab clock criteria. Forty lack a qualifying anchor and another has too few anchor detections. The same 287 pass on each date.

| Later date vs 18 October | Match rule | RRab | No clock → clock rms (mag) | Gain and 95% detector interval | Control rms (mag) | Decision |
|---|---|---:|---:|---:|---:|---|
| 24 Oct | Original | 188 | 0.647 → 0.647 | +0.1% (−1.9 to +8.5%) | 0.584 | Failed |
| 24 Oct | Fixed position, retrospective | 174 | 0.188 → 0.149 | +20% (+8 to +36%) | 0.121 | Failed control limit |
| 9 Nov | Original | 291 | 0.157 → 0.117 | +26% (+14 to +35%) | 0.049 | Passed repeat rules |
| 9 Nov | Fixed position | 287 | 0.156 → 0.116 | +26% (+15 to +35%) | 0.026 | Passed |
| 10 Nov | Original | 292 | 0.159 → 0.108 | +32% (+21 to +42%) | 0.050 | Passed repeat rules |
| 10 Nov | Fixed position | 287 | 0.157 → 0.106 | +33% (+22 to +42%) | 0.025 | Passed |

The intervals condition on the trained recipe and resample the 16 contributing 18 October detectors 3,000 times. Grouping by the later detector instead gives gains of 14–37% and 23–41% for the two fixed-position November comparisons. On deleting each anchor detector the minimum gains are 24% and 30%. Each date clears the predeclared 15% point-estimate rule, a lower bound above zero, the 0.08 mag control limit, sample and detector minima, and positive gains without local offsets and outside the reduction. These are decision rules we set. They do not establish a physical boundary.

For the 123 stars absent from the original variable reduction, the two fixed-position gains are 25% and 26%. Of the 287 test stars, 101 are also in the 193-star primary time-series test. The two later dates give new photons, different detector placements and a reduction independent of the variable-selection cut, but the telescope, clocks and many stars remain shared. Deliberately moving the clock by half a cycle increases the errors to 0.231 and 0.244 mag. See [all 5,598 object/date/match rows](reserve_ledger.csv) and [every comparison](reserve.json).

**Why the October failure still matters.** On exactly the same 174 October stars, fixing the position reduced the number of errors over 0.30 mag from 24 to eight. On the common November stars those counts were 11 to 11 and eight to nine. Position matching explains part of the October tail. It is not the main source of the November success. Even with better matching, the October field scatter exceeds the preset limit.

### Two checks against a convenient story

**The shared starting point.** A specialist could argue that both November successes come from predicting the same 18 October observation. We subtracted the two comparisons after the planned tests, removing that magnitude. On the same 287 stars the direct 9–10 November contrast gives 0.112 → 0.077 mag, a 31% gain. The 95% range is 21–41% grouped by 9 November detector or 24–42% grouped by 10 November detector. Omitting both local offsets gives nearly the same gain. Even the 123 stars absent from the variable list give 0.111 → 0.065 mag. This [diagnostic](anchor_free.json) reuses the reserved photons. October still determines eligibility and the reference positions.

**A shape flag as a cure.** Before reading 1006 morphology we fixed a [repeat test](SHAPE_TEST.md) in [4f94c3b](https://github.com/EricHe98/roman-m13g/commit/4f94c3b). A star counts as marked if any accepted detection on either date is extended. The excess risk of an error above 0.30 mag was +36 percentage points on 24 October, where controls themselves failed. On 9 November the counts were 3/42 versus 9/249, a difference of +3.5 points (95% interval −2.2 to +11.9). On 10 November they were 0/44 versus 9/248, a difference of −3.6 points (−6.5 to −1.4). The latter also fails the deletion and outside-sample direction checks. The shape association did **not** generalize. The [full split](shape_repeat.json) includes the effect of having more opportunities to trigger a flag.

### Who may be worse off?

The 0.03-cycle split suggested by the first window remains **exploratory**. On the two reserved dates 238 stars with smaller formal drift improved by 34% and 41%. For the other 49 the point estimates went in the opposite direction, with rms rising 28% and 25%. Both high-drift intervals include zero gain. The contrast between groups stays positive in the paired detector resamples, including outside the original reduction. Period, amplitude, crowding and clock quality covary. These data do not show that drift alone caused the difference or that exactly 0.03 cycles is an optimal cut. [Group sizes, amplitudes and intervals](clock_quality.json) are available.

## Adversarial assessment and conclusion

**Strongest objection.** A working phase model on a variability-selected sample is not yet a reliable single-epoch distance correction. Selection favours strong pulsators and the input photometry can occasionally refer to the wrong light. The November contrasts outside the list and without the common anchor support prediction of *brightness changes*, but those differences alone cannot test whether the predicted mean is unbiased. The October test failed, the shape rule did not transfer, and only one independent long window supplies a mean. The general distance claim remains **inconclusive**.

The useful output is a benchmark for the phase term, with a reusable [prediction tool](predict.py), denominators and a concrete failure case. A plausible audience is the Roman time-domain calibration community or a methods note for *Research Notes of the AAS*. No submission is planned. A decisive follow-up would freeze the clock-quality split, test a new field and season selected independently of infrared variability, measure full-cycle reference means there, and use externally checked crowded-field photometry. A distance application would still need an absolute calibration, reddening and composition model. Reopen on that evidence.

**Credits.** OGLE identified the stars and measured the optical clocks. The Roman teams obtained programs 1041, 1008, 1006 and 1018. This analysis uses Nancy Grace Roman Space Telescope observations available through the Mikulski Archive for Space Telescopes at STScI and its public AWS distribution. Vishnu Balabhaskaran produced the unofficial November time-series reduction. The standard template and commissioning analyses are credited above. Codex carried out the selection, code, tests, figures and drafting. This is an independent research record without external review or mission endorsement.
