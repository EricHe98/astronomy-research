# Probable · Updated eclipse times improve the return from four-hour observations

[Maintainer’s brief](README.md) · [Reproduction and data index](REPRODUCE.md) · [Design history](JOURNAL.md) · [Referee challenge](ADVERSARIAL.md)

**19 December 2026 · Large Magellanic Cloud (LMC) · Roman programme 1018**

## Question and scope

Given an existing field catalogue and four hours of infrared light per target, how often would two generations of optical predictions have caught an eclipse-like dip? We find a **probable** benefit from updating the timetable. For main eclipses on the longer date the measured gain ranges from **31 to 46 percentage points** across reductions, with 37 points in the original direct test. Counting both expected eclipses gives a gain of **20–33 points**. The shorter date supports the direction but gives a weak constraint on size. Both nights observed the same field.

The practical decision is which ephemeris to propagate before allocating a short observation. An ephemeris gives a reference eclipse time and a period. The test measures how often the centre of a scheduled watch was detectably fainter than both shoulders, counting even unusable measurements against the schedule. Multiple watches can use the same exposure. The gain cannot be converted into telescope hours saved. This experiment neither measures the prevalence of binaries nor diagnoses changes to their orbits.

![Example light curve of OGLE-LMC-ECL-12356 with both windows, eclipse diagram and detector intervals for both timetables on both dates](four_hours.png)

The upper panel uses unbinned fluxes, with formal errors, from [the full 648-point series](example_12356.csv), zoomed to the two watches. The normalization is the full-visit median for illustration. Scoring recalibrates each watch separately. This example was selected afterwards to show a large, clear failure of one clock. It has the deepest catalogue primary in the 109 and no match in the published isolated-event list. The cartoon illustrates occultation, with no scale inference. The lower panel shows every scheduled case as a denominator, with the two reductions on one axis.

## Prior work and new measurements

| Published input or closest comparison | Earlier numbers and convention | Measurement or check here |
|---|---|---|
| [Graczyk et al. 2011](https://arxiv.org/abs/1108.0446), [OGLE-III table format](https://ogle.astrouw.edu.pl/ogle/ogle3/OIII-CVS/lmc/ecl/README) | 26,121 LMC eclipsing systems, out-of-eclipse I < 20 mag. Period in days, epoch in HJD − 2450000 | 478 eligible long-date systems linked to that edition. Its primary schedule caught 7/79 directly and 19/79 in the Roman event list |
| [Pawlak et al. 2016](https://arxiv.org/abs/1612.06394), [Głowacki et al.](https://arxiv.org/abs/2503.15596), [updated OGLE-IV files](https://ogle.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/ecl/README) | 40,204, then 63,252 LMC entries including ellipsoidal variables. Updated I and V, 2010–24, J2000 positions, primary HJD, period in days. No per-row timing uncertainty supplied | 3,005 in the search box. On the same 478, 37/80 directly and 40/80 in the event list. The watches falling within a visit change with the clock |
| [Catalogue entries for OGLE-LMC-ECL-12356](clock_links.csv), LMC100.7.55406 and LMC503.12.129422 | 2.374190 → 2.3741528 d, reference 2453538.0446 → 2460000.4716 HJD. I depths 1.716 → 2.001 mag | Updated minus old period −3.21 s. Predicted centres 2461375.24579 → 2461375.10607 HJD. Four-hour corrected contrasts −48.1% → +31.5%. A negative value means at least one shoulder was fainter |
| [STScI Dataset M](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/high-cadence-time-series-datasets), [visit list](visit_list.csv) | 216 and 579 listed F146 exposures, 66 s each, ~2 min cadence, before and after WFI dryout | The [archive inventories](sources_late.csv) contain 216 and 648 same-field exposures with all 18 detectors. Restricting the scored long-date frames to 579 gives 8/79 → 36/80. We found no documented reason to discard the other 69 usable catalogue times wholesale |
| [Cao and collaborators, unreviewed, 11 December 2026](https://skydex.org/roman-lmc-short-period-variable-candidates) | 17,468 periodic candidates among 1,462,535 stars searched. Another 2,074 event stars, 1,842 unnamed. OGLE-IV recovery 60/69 in the periodic range and 218/949 in the dip table | We found 208 close mutual eclipse-event matches after masking reserved positions. The prespecified timing test on all eligible primaries gives 54/109 catalogue hits versus 0/213 quarter-orbit comparisons. These denominators answer different questions |
| [Cao filter history, amendment A5](https://github.com/macrogrants/skydex/blob/3fcfac3ff962f14dd1d8af9ab2b4ad5aa80e1b9c/findings/code/roman-lmc-short-period-variable-candidates/CUTS.md), [dip finder](https://github.com/macrogrants/skydex/blob/3fcfac3ff962f14dd1d8af9ab2b4ad5aa80e1b9c/findings/code/roman-lmc-short-period-variable-candidates/05_dips.py) | Initial 6/949 recovery prompted revised cuts. Search used the long series without the individual OGLE eclipse predictions | In a separate four-hour flux test 35/54 catalogue hits pass and so do 15/55 stars missing from the event list. The 54 and 50 successful watches overlap only partly |
| [Zasche et al.](https://arxiv.org/abs/1605.07325), [LMC eccentric binaries](https://arxiv.org/abs/1512.04233), [Winn 2010, §3.2](https://arxiv.org/abs/1001.2010) | Minima need not follow an unchanging period or alternate at exactly half an orbit | Two largest half-orbit errors are +27.10 and −8.69 h. Optical secondary phases of 0.635 and 0.428 reduce the residuals to +0.80 and +0.04 h. This is an after-the-fact geometry check |

The search covered catalogue identifiers, positions, programme, technique, released code and other early Roman analyses, including [WFI01 dips](https://skydex.org/roman-lmc-wfi01-shallow-dips). See [selection and search scope](SELECTION.md), [specific aliases](SECONDARIES.md) and [the log](JOURNAL.md). We found no earlier paired four-hour comparison in this field. This is a claim about the benchmark. OGLE identified the binaries and measured their clocks, and Cao and collaborators reported the Roman event sample. Prior work on the individual stars may exist under other names.

## Results for observers

### Comparing timetables on the same population

The primary is the eclipse labelled primary by that edition. “Either” schedules phase zero or 0.5. At these periods at most one such centre can fit per system per date. Both sets use the same sky assignments. The table gives the original direct measurement. The intervals come from resampling whole detectors jointly across the two schedules. Systematic sensitivity follows below.

| Visit and rule | Common parent | OGLE-III | Updated | Difference in percentage points, conditional 95% range | Extra catches per 100 parent systems |
|---|---:|---:|---:|---:|---:|
| 29–30 Nov, primary | 478 | 7/79 | 37/80 | +37.4 [28.3, 46.5] | 6.3 [4.1, 8.9] |
| 29–30 Nov, either | 478 | 17/162 | 50/144 | +24.2 [18.1, 29.9] | 6.9 [5.0, 9.0] |
| 17 Nov, primary | 475 | 2/19 | 4/12 | +22.8 [0.0, 50.0] | 0.4 [0.0, 1.1] |
| 17 Nov, either | 475 | 4/34 | 8/27 | +17.9 [6.0, 32.6] | 0.8 [0.0, 1.7] |

[Every parent and watch](paired_watches.csv) · [All variants, sample sizes and intervals](replay.csv) · [Joint decision](replay.json)

The newer timetable sometimes schedules different stars. On the **same 54 primaries** watchable under both long-date predictions, the counts are 7 and 25. All 18 newly recovered cases had measurable older watches below threshold. Restricting further to the 33 with both measurements usable gives 7 versus 25 again. For either eclipse on the same 127 pairs the counts are 17 and 46. All these subsets are descriptive. They cannot measure the cost of selecting the wrong night.

Two additional alternatives matter. Exchanging which eclipse is called primary explains three older-only successes in the published list, all within four minutes of updated half phase. Allowing both eclipses retains the direct advantage. Restricting to 431 pairs whose periods agree to 1% also retains it, 7/76 → 34/76 for primaries and 16/152 → 46/136 for either. Median absolute period difference in this subset is 3.96 s, with a middle half of 1.27–15.21 s. The updated edition changes both reference date and period. We cannot separate improved estimation, elapsed time and physical evolution.

Only 336 systems are in both dates’ two-clock parents. For those systems the short-date primary comparison is 1/14 → 3/6, and either eclipse gives 2/24 → 6/20. The small primary count misses the ten-watch floor if this restriction is imposed. The [historical replay criterion](REPLAY.md) applies to the complete parents. Both long-date gains exceed ten points with positive lower limits and both shorter-date directions agree with at least ten watches per clock. That combined rule passes. It did not require a positive lower limit on the short date.

### What happens to every scheduled watch?

The updated-only sample is larger because it also includes stars without usable older clocks. “Below” means the measurement was possible and failed the dip threshold. “Controls” means fewer than 20 eligible field stars. Coverage losses include flagged or conflicting measurements and insufficient registration or calibration. The mutually exclusive counts below preserve failures in the denominators.

| Date and schedule | Watches | Pass | Below | Controls | Coverage | No reference |
|---|---:|---:|---:|---:|---:|---:|
| Long, updated primary | 109 | 50 | 22 | 23 | 13 | 1 |
| Long, updated quarters | 213 | 0 | 125 | 70 | 18 | 0 |
| Long, updated half | 88 | 22 | 29 | 30 | 7 | 0 |
| Long, earlier primary | 79 | 7 | 46 | 19 | 6 | 1 |
| Long, earlier half | 83 | 10 | 38 | 31 | 4 | 0 |
| Short, updated primary | 20 | 6 | 6 | 6 | 2 | 0 |
| Short, updated quarters | 32 | 0 | 18 | 5 | 9 | 0 |
| Short, updated half | 18 | 5 | 6 | 4 | 3 | 0 |
| Short, earlier primary | 19 | 2 | 9 | 5 | 3 | 0 |
| Short, earlier half | 15 | 2 | 10 | 1 | 2 | 0 |

[Long date](direct_late.csv) · [Short date](direct_early.csv) · [Older long](older_direct_late.csv) · [Older short](older_direct_early.csv) · [Matched updated subset](paired_watches.csv)

The primary-minus-quarter difference is +45.9 points [39.8, 52.2] on the long date and +30.0 [11.1, 47.6] on the short date. The corresponding same-time field-star scores are 7/6,046 and 0/836 at primary, 9/10,240 and 3/1,643 at the quarters. These are control measurements, potentially reused across watches. No primary passes the reverse-sign screen. Both dates clear the [direct comparison rule](VALIDATION.md), including its 15-point gain and ten-point margins over field and reversed controls. Restricting to stars never scheduled at any tested phase on the other date gives 47/101 versus 0/191 and 4/13 versus 0/11. Only two primary stars repeat as primaries, both misses. [Full sensitivities](direct_tests.csv) and [control denominators](field_controls.csv).

## Methods

### Selection, dates and independence

The [selection at d39bae0](https://github.com/EricHe98/roman-m13g/commit/d39bae0ef701030a7150045805cf46c5e4e5c8ea) precedes the measurements for this project. The first test used only published events. We [fixed the predictions](https://github.com/EricHe98/roman-m13g/commit/d95c9bbe8aa7fe032efb95c9f686a9c386791fe0) and [the sky matches](https://github.com/EricHe98/roman-m13g/commit/e5127c983479189545f5e17912e9e904dda12f21) before reading the event times. We knew earlier results on other stars in this field. The [historical comparison](OLDER_CLOCKS.md), [direct test](VALIDATION.md) and [optical split](OPTICAL.md) came after seeing the initial catalogue result. The [two-clock direct test](REPLAY.md) came after seeing the older-clock catalogue counts and nine short-date watches on the first two detectors. Results from changing [calibrator order](ORDER.md), ranking targets and [testing target-specific scatter](JOURNAL.md) are sensitivity analyses. The labels and thresholds are screening judgements.

The field box spans RA 79.30–81.26°, Dec −70.05 to −69.06° in the OGLE J2000 catalogue. We kept [each row and each reason](forecasts.csv) in priority order. There is no Roman brightness, prior detection or name requirement.

| Step, with disjoint losses | Long | Short |
|---|---:|---:|
| OGLE-IV box, 2,671 eclipsing plus 334 ellipsoidal | 3,005 | 3,005 |
| Reserved for the earlier LMC work | −27 | −27 |
| Ellipsoidal, then missing or nonpositive primary depth | −334, 0 | −334, 0 |
| Period below two days | −957 | −957 |
| Outside the footprint | −980 | −978 |
| Within 5″ of an edge or off the chosen detector too often | −45 | −48 |
| **Eligible on the current clock** | **662** | **661** |
| No OGLE-III database match | −173 | −176 |
| Older period below two days | −11 | −10 |
| **Two-clock parent** | **478** | **475** |

A usable position lies more than 5″ inside the same detector footprint in at least 95% of frames. The period cut ensures each date covers less than half the orbit of an eligible system. We joined the editions by unique database field and number carried in the new edition. All 478 long-date pairs agree in name and lie within 0.236″ across releases. Sixteen lack a modern photometry ID. Removing them gives 7/78 → 37/79. Adding older entries by name alone varies the long catalogue gain by about one point and was excluded from direct scoring. [Link audit](clock_links.csv) · [Name-only sensitivity](alternating_scores.csv).

The early time series spans 6.88 h on 17 November and the late one 21.21 h on 29–30 November 2026 UTC. Elsewhere “visit” denotes a complete time series. STScI counts individual exposures here as visits. We used the full same-field archive through the [fixed cutoff](forecast.py), dropping the unrelated Beta Carinae pointing. This covers 3,888 and 11,664 detector catalogues, respectively, with 1,604,834,471 rows read before local filtering. Six columns suffice for relative flux and matching. The retained footprint includes the union of the two calendars and the exceptional cases, 98 and 409 positions. All usable frames in each scheduled interval enter the reduction. No gaps are filled. The long primary watches span 121–123 frames each and the short ones 124–126. Small offsets between exposures move the stars relative to detector pixels.

The long-date catalogue and flux series share photons. OGLE predicts using earlier years, a ground telescope and optical passbands. The optical shape cannot validate its own clock. The short visit changes the photons, date, pointing and sometimes detector. It shares WFI, F146, pipeline families and much of the field. It was held back from the first timing comparison. It has only 20 primary watches, below that comparison’s standalone minimum of 30. It supplies a smaller, separate check of the direct test.

### Clocks, controls and the published events

For orbital phase *f*, predict HJD = T₀ + (*n* + *f*) P for the integer *n* nearest the run midpoint. Use 0 for primary, ±0.25 for wrong-time comparisons and 0.5 as a diagnostic. Require the full ±2 h window to lie between first and last exposure midpoints. Each clock can select its own stars within a common parent. Take positive time residuals to mean observed later than predicted.

We use UTC-based heliocentric days, adding 2450000 to OGLE-III relative times. For Roman add 2400000.5 to UTC MJD and project the Sun-to-spacecraft vector onto the target direction in light-days. Use start and end header positions advanced to mid-exposure, interpolate and check against an independent midpoint header per date. The middle discrepancy is below 0.001 s. Across the 2,062 unmasked event positions the correction is −19.39 to −11.43 s. Every exported box centre lies within 4.307 s of an exposure midpoint, consistent with rounding to 0.0001 d. This corroborates the convention, without establishing sub-minute absolute timing. See [Eastman et al.](https://arxiv.org/abs/1005.4415) and [header anchors](anchors.csv).

Mask the 27 [reserved targets](https://github.com/EricHe98/roman-m13g/blob/458a491c95858be02c61bec340d77265f5eb5787/investigations/lmc/sample/sample.csv) and their 2″ neighbourhoods. This removes 12 event rows and six periodic ones. Require mutual nearest neighbours within 0.5″ before comparing timings, flag competition within 2″ and ignore whether a name was already present. A hit requires the strongest reported dip centre within the watch. We counted 54 primary hits out of 109 on 17 detectors, **0/105** at −0.25 and **0/108** at +0.25. Nine quarter watches have a matched event elsewhere. All 54 primary hits have a single reported event. Retaining the same full-watch membership, 42 land within half an hour and 51 within an hour. Half phase gives 28/88, with three further matched events outside the window.

![All catalogue watches and event times, including unmatched systems and comparison phases](watches.png)

The catalogue gain of 49.5 points [41.1, 58.2] exceeds the prespecified ten-point threshold. None of 9,999 independent phase rotations, each rebuilding the denominators, matched it. The most extreme gain was 10.4 points. The smallest available rank fraction is 1/10,000. A shared phase shift is harder to reject. Of 9,999 nonzero uniform grid rotations, 89 equalled or exceeded the gain, giving rank 0.009 including the original. This tests coherent phase shifts, distinct from a time shift in minutes. Translating every residual by ±2 or ±30 minutes leaves all 54. Reducing the radius to 0.3″ gives 51, raising it to 1″ gives 54, removing competitors gives 52 and requiring an existing name gives 53. At each of 10, 20, 40 and 80″ we displaced the sky by 64 bearings. Four of 256 trials gave one primary hit, none more. [Scores](tests.json) · [Every rotation](phase_trials.csv) · [Spatial trials](shifted_scores.csv).

On the 478 paired systems, the older and newer schedules give 19/79 and 40/80 in this catalogue test, a difference of 25.9 points [16.3, 36.0]. Either centre gives 35/162 and 58/144, a difference of 18.7 [12.2, 25.0]. Only among the **60 systems with a measured event**, the median absolute distance to the closer centre falls from 81 minutes [61, 129] to 15 [11, 19]. This selection omits unreported events. The [catalogue figure](timetables.png) shows that conditional timing distribution. It cannot give a guaranteed scheduling precision.

### Measuring only the light in a watch

1. Use Roman [Level 4 PSF fluxes](https://roman-docs.stsci.edu/data-handbook/wfi-data-levels-and-products) and take the nearest entry within 0.5″ in the central reference exposure regardless of its flags. Retain every neighbour within 2″. The reference and positional registration can use information outside the watch. The brightness comparison and scale normalization use only in-watch flux. This distinction matters for a new pointing without a reference list.
2. Within 2–25″ choose up to 80 unflagged calibrators isolated by >0.45″ in order of fractional precision. Select at most 100 separate controls, closest in log reference flux within a factor two of the target. Derive local median shifts at search radii 0.25, 0.12 and 0.08″ with at least 12 ties. Reject ambiguous matches, residuals over 0.08″, nonzero PSF or warning flags, nonpositive or invalid flux or error, and relative errors over 20%. Divide by the frame median of individually normalized calibrators with ≥75% watch coverage, requiring at least 12 per frame.
3. Form medians L, C, R in hours [−2, −1.25], [−0.4, 0.4], [1.25, 2] from prediction. Require ten valid measurements and half the frames in each band. Intermediate samples inform the scale and diagnostics. Compute *D* = 1 − C/min(L,R), the weaker of the two drops. Subtract the median of *D* on at least 20 measurable field controls. Pass if the result is ≥3% and ≥5 times max(0.003, 1.4826 × control median absolute deviation). The multiplier is an operational threshold. Reverse the flux ratio and both shoulder comparisons to test central brightening.
4. Keep missing references, failed coverage and control deficits in the denominator. For the long updated primary sample 35 catalogue hits pass directly. Of the remaining 19, seven fail the threshold, seven lack controls and five lack coverage. Of 55 catalogue misses, 15 pass, 15 fall below threshold, 16 lack controls, eight lack coverage and one has no reference. Neither measurement serves as ground truth for the other.

### Error budget and the strongest objection

The [referee challenge](ADVERSARIAL.md) was recorded before the direct comparisons finished. A whole-night dip list revised using recovery of known binaries could overstate the return from a four-hour observation. The direct test removes that selection. Its own most consequential weakness is a star whose scatter is much larger than its neighbours’. The single quarter-phase exception below demonstrates the risk.

| Source | Observed effect | Treatment and remaining uncertainty |
|---|---|---|
| Field, date and calibration in common | Only two dates in one field. Short primary gain +23 points, original interval reaches zero | No population-wide confidence range. Report dates separately. An independent field dominates the remaining need |
| Detector and position | Omitting one detector at a time leaves the direct updated primary-minus-quarter gain at 44–47 points long and 24–33 short | 10,000 paired resamples of 18 whole detectors, seed 1018. Retain every star, control watch and schedule on each drawn detector. Use 2.5th and 97.5th percentiles, omit draws with empty denominators and withhold intervals below 9,000 valid draws |
| Control allocation | Reserving field stars first makes another 22 long primary windows and five short ones measurable, adding eight and two passes. None are lost | [Long](swap_tests_late.csv) primary clocks 8/79 → 45/80 and either 18/162 → 63/144. [Short](swap_tests_early.csv) primary 2/19 → 6/12 and either 4/34 → 10/27. Same photons throughout |
| Scatter and averaging | Original long primary comparison 7/79 → 35/80 if we also require five times the field standard deviation, 7/79 → 32/80 under the stronger joint check below | Use the full method spread. Across tested reductions long primary gains run 31–46 points. The envelope of their individual detector intervals extends from 21 to 58 points. This envelope has no joint coverage guarantee |
| Brightness threshold and blending | Updated long primary passes 52, 50 or 44 of 109 at 2%, 3% or 5%. Nearest within 0.3″ gives 48, brightest within 0.5″ gives 49, any within 0.5″ gives 52 | Nearest within 0.5″ remains primary. Of 21 multiple-row watches ten pass. Component checks below show why an individual identification can fail |
| Epoch convention and clock model | Rounding the older period by 0.5 × 10⁻⁶ d over 2,400 cycles gives about 104 s. A different eclipse label or a displaced secondary can change the answer by hours | Show both schedules. A ±30 min shift is a catalogue sensitivity check. The fitted box centre is a proxy for minimum light |

A zero cell bootstraps to zero when no detector recorded a hit. The true uncertainty remains finite. As a scale illustration only, if 18 exchangeable independent detectors each had a common probability of at least one quarter hit, no hits gives a one-sided 95% upper value of 1 − 0.05^(1/18) ≈ 15% per detector. With 15 short-date detectors the value is 18%. Different numbers of watches per detector and shared processing preclude interpreting those numbers as false-positive limits per star. The alternate calibration actually yields one hit.

![The noisy comparison star shows two flux levels throughout the watch. Its past optical eclipses occur well away from quarter phase.](quarter.png)

In the long +0.25 watch on **OGLE-LMC-ECL-12946**, the original calibration left zero usable controls. Allocating controls first yields 29. It then passes, making **1/213** comparison hits against 58/109 primaries. Individual measurements jump between levels. The corrected median-band drop is 5.33%, the mean-band drop 1.01%, and the star’s point-to-point scatter 4.60% despite typical formal errors near 0.2%. The plot shows individual measurements and the medians defining the statistic. Optical fluxes use the updated maximum for both editions, leaving their baseline offset visible. The stable older secondary is at phase 0.436 [0.4295, 0.4415] from 477 measurements. The 101-point updated fit at 0.456 fails stability. A displaced secondary at 0.25 fails the [specified check](JOURNAL.md). The cause of the flux states remains **inconclusive**. We count the comparison hit.

After finding that exception, we tested every watch under both allocations. Replace medians with means and repeat the comparison including the field standard deviation. Separately require the original corrected drop to exceed five times the star’s own RMS of successive flux differences divided by √2 and its median watch flux, using at least ten adjacent valid pairs. Require the field standard deviation here too. Taking both requirements together is deliberately conservative since one point is noisier than a band and eclipse slopes inflate the scatter. Under original allocation the long gain remains +31.1 [21.2, 41.9] primary and +19.9 [12.7, 27.4] either. The short either-eclipse gain falls to +6.8 [−1.9, 19.5]. The isolated quarter hit fails both additional tests. [All 1,352 reductions](scatter_watches.csv) · [All differences](scatter_tests.csv) · [Exception fits](quarter_fits.csv).

## Physical parameters

| Quantity | Value and uncertainty or range | Meaning and source |
|---|---|---|
| LMC distance | 49.59 ± 0.09 (statistical) ± 0.54 (systematic) kpc, about 162,000 light-years | Adopted [Pietrzyński et al. 2019](https://arxiv.org/abs/1903.08096), 20 late-type eclipsing binaries. A distance scale for the field. Membership and individual line-of-sight distances remain unknown |
| Updated primary-watch sample, long date | 109 non-contact pairs, orbital period median 2.888 d, middle half 2.344–4.561 d | [OGLE predictions](forecasts.csv). These are population spreads. The timetable supplies no individual period uncertainties |
| Maximum optical brightness | Median I = 18.742 mag, middle half 17.956–19.416 | Apparent magnitudes with extinction and any blended light included. The short-date median is 18.688 mag |
| Optical primary depth | Median 0.303 mag, middle half 0.192–0.426 mag, about 24% of the total light at the median | Fraction lost = 1 − 10^(−0.4 ΔI). The short sample median is 0.241 mag, about 20%. Four-hour F146 contrast is a different measurement |
| Worked example 12356 | I = 18.500, V = 18.587 mag. Optical primary depth 2.001 mag, about 84% of total optical light. Period about 57 hours | [OGLE](forecasts.csv) and [Roman](example_12356.csv). The watch compares the dip with nearby shoulders, which can be partly eclipsed. The original 31.5% contrast is smaller than the whole eclipse |
| Limiting system 13272 | Period 8.116686 d, I = 18.229 mag. Primary and secondary depths 0.131 and 0.121 mag. Spacing 0.636 [0.633, 0.638] cycles | [Optical fits](secondary_test.csv), 5,722 points. First-order eccentricity projection about +0.214 [0.209, 0.217] |
| Limiting system 13314 | Period 5.056754 d, I = 18.396 mag. Depths 0.553 and 0.477 mag. Spacing 0.428 [0.427, 0.430] cycles | [Optical fits](secondary_test.csv), 5,784 points. First-order projection about −0.113 [−0.115, −0.110] |
| Individual masses, radii, temperatures, true eccentricities and incidence | Unconstrained by this experiment | The late-type distance standards are an example of what well-characterized binaries can measure. These watches lack stellar classifications, velocity curves and complete multi-band orbits. Selection strongly favours short periods and observable dips |

### Why two apparent clock failures deserve their own picture

A second eclipse need not come halfway around the orbit. After identifying the two largest discrepancies, we tested all 60 paired systems with a catalogue event. We kept the modern optical clock and fitted the historical I-band data without using a Roman event time to choose the secondary. One series uses OGLE-III where IV is absent. The [model specification](SECONDARIES.md) fixes search ranges, widths and stability tests.

For each segment fit a constant plus a downward triangle by least squares, allowing centre, depth and width to vary. Scan centres within 0.07 of primary and between 0.15 and 0.85 for secondary in 0.001-cycle steps. Compare the fit at half phase and a flat alternative. The flexible fit has additional freedom. A reduction in squared error alone would be weak evidence. Require agreement within 0.02 cycles across disjoint season halves and a rounded profile, positive depths and at least 475 valid draws from 500 whole-season resamples. Widen percentile ranges for profile, time split and grid resolution. Of 60 fits, 49 are stable, nine unstable and two too sparse. Eighteen stable spacings exclude 0.5 by this rule. These are event-selected systems.

| OGLE-LMC-ECL | Reported Roman phase | Residual from half phase | Optical secondary phase | Residual using optical secondary, including optical model range | Direct test centred there |
|---|---:|---:|---:|---:|---|
| 13272 | 0.6391 | +27.10 h | 0.635 | +48 min [+31, +77] | 0.17% contrast, below threshold |
| 13314 | 0.4284 | −8.69 h | 0.428 | +3 min [−8, +14] | 21.1% apparent contrast, only nine controls, fails |

![Optical eclipse fits and Roman event timing for the two worst half-cycle errors](secondaries.png)

![Roman fields of the two binaries with large half-phase errors](fields.png)

Both offsets shrink substantially. For 13272 the event remains outside the optical-only envelope. Each Roman box is 3.28 h wide and supplies no calibrated time of minimum. Neither direct remeasurement passes. Both original misses stand. For near-edge-on orbits and symmetric eclipses the first-order scale is *e* cos ω ≈ (π/2)(secondary phase − primary phase − 0.5), with sign tied to the chosen primary, following [Winn, Eq. 33](https://arxiv.org/abs/1001.2010). The ranges above propagate the optical spacing envelope only. Higher orders, inclination, asymmetric light and changing orientation can alter the inference. We claim neither a unique eccentricity nor a changing orbit.

## Does eclipse shape improve the choice of target?

**Inconclusive incremental benefit over depth.** A long flat-bottomed eclipse can occupy all four hours. We asked whether older optical data predict enough curvature to see a drop inside that interval. The [optical plan](OPTICAL.md) preceded the direct comparison. We used 2,138,917 I measurements for 406 modern series, plus 6,353 older measurements for 13 systems lacking a modern field ID. This 419-star set combines updated watches and component checks. The extra series for the limiting cases and the quarter exception are logged separately. Sparse V coverage precluded an equivalent shape comparison.

Fold optical flux on the fixed ephemeris. Apply the same three time bands, with ≥10 measurements across ≥3 seasons in each. Resample complete July-to-July seasons 2,000 times. Report [all contrasts, counts and envelopes](historical.csv) including shifts of ±30 minutes. The fixed 5% split gives 41/53 strong versus 6/41 weak long-date returns, +63 points [48, 77]. Another 3/14 with sparse data and 0/1 older-only pass. On the short date the result is 6/9 versus 0/7, +67 [33, 100], plus 0/3 sparse and 0/1 older-only. This passes the split screen. Yet the conservative lower envelope leaves only six strong long watches, 4/6 versus 39/82 with an interval crossing zero, and 1/2 versus 5/14 short. A simple cut at 0.30 mag gives 38/56 versus 12/52 and 5/9 versus 1/10 on its own larger sample. [All splits](optical_splits.csv).

A later [equal-budget comparison](ranking.csv) uses exactly the same 94 long and 16 short primary watches with a usable modern contrast. One star occurs on both dates. Every Roman measurement failure remains a miss. Choose in decreasing order of shape or depth, breaking boundary ties by ID. Within each detector draw give each order the same number of slots as the count above the 5% shape threshold. On 29–30 November the shape and depth orders give **41 versus 39** at 53 slots, +3.8 points [−1.9, +17.5]. On 17 November they give six versus five at nine slots. The chance of ranking a hit above a miss, awarding half credit for ties, is 0.848 versus 0.778 on the longer date. The paired difference is +0.071 [−0.021, +0.146]. The short-date difference is +0.083 [−0.167, +0.319].

Conditioning on usable Roman measurements gives a larger long-date difference, 41 versus 35 at 43 slots. Observers cannot know that subset in advance. Switching the order of calibration improves some results but the full-sample rank differences remain compatible with zero. [Every rank and return](rank_trace.csv). The credible decision is to prioritize the updated timetable. The evidence for spending extra effort modelling shape remains inadequate.

## Checks of source identity

**Four suggestive associations.** A close positional match can arise when a neighbour takes some of the changing light. A displaced catalogue tests chance alignment, while only the images can show which light changed. Four unnamed rows were close mutual matches to known binaries. OGLE labels below omit the OGLE-LMC-ECL prefix. The signs give reported minus predicted times.

| OGLE | Roman event | Separation | Time residual | Direct component test and failure |
|---|---|---:|---:|---|
| 13341 | RLMCE 05-014224 | 0.200″ | −0.4 min | Nearest star passes with 28.0% contrast. Period below two days |
| 13655 | RLMCE 10-034823 | 0.399″ | +12.5 min | Nearest star nearly flat. Row closest to the event yields 19.2%. The population test keeps the nearest-star miss |
| 31931 | RLMCE 02-077265 | 0.481″ | +15.5 min | Nearest star nearly flat. Event-position row has insufficient usable photometry. Second image date fails the mask test |
| 48436 | RLMCE 05-025248 | 0.276″ | −22.4 min | Nearest nearly flat, event-position row 28.5%. Short period and detector edge |

For the [spatial test](IMAGES.md) we read all 353 preselected calibrated cutouts in the three time bands and two context images. Registered local sky grids use the header WCS. Compare both shoulders with the centre under two smoothing widths and two quality masks. Search the largest absolute residual of either sign within 1.25″. Require a positive peak within 0.12″, consistent shoulder peaks within 0.18″, limited competing peaks, and the stated noise and shoulder-difference margins. The method tests localization and remains subject to PSF changes. See [Alard & Lupton](https://arxiv.org/abs/astro-ph/9712287) and [Günther et al.](https://arxiv.org/abs/1707.07978) for the broader subtraction and blending problems.

![Fields and residuals for all four positions](where.png)

All 16 long-date variants pass within 0.11″ of the Roman positions. Only 31931 has another complete primary window. Two strict-mask versions pass, but including jump-only pixels moves the strongest residual to 1.011″. It passes **six of eight** across both dates and fails the joint test. The other three lack a second spatial repeat. None qualifies as a probable identification. [All masks](locations.csv) · [Direct measurements](special_late.csv) · [Short-date failures](special_early.csv).

![Opposing residual peaks under the two quality masks for the limiting short visit](limiting.png)

The separate seven-family [periodic screen](periodic_neighbours.csv) found one unnamed non-delta-Scuti lead within 2″ and 1% of a period ratio of 0.5, 1 or 2. RLMCV 01-037359 lies 0.553″ from OGLE-LMC-ECL-48481 and differs by 0.329% in period. At least one such lead occurred in 104 of 256 [displaced fields](shifted_positions.csv), mean 0.51. The nearest row is nearly flat while a variable row is 0.587″ from OGLE. The link is **inconclusive**. No new binary designation follows from this work.

## Use and next decisive evidence

The contribution is a reproducible scheduling benchmark and a record of which apparent failures came from the light measurement. The appropriate audience is an observer planning short time series or a team validating crowded-field photometry. A survey-methods poster or a focused Research Note of the AAS could present the benchmark. Before a wider recommendation, freeze both calendars for a disjoint field and additional visits, obtain independent reductions resolving the contributing star and measure between-visit scatter. Full eclipses with colours and velocities would be needed for stellar parameters. This analysis has had no external review.

[Rebuild and audit](REPRODUCE.md) · [Prior decisions and reopen conditions](JOURNAL.md). Automated analysis with OpenAI Codex under human direction produced the code, interpretation and text. Credit for the original measurements belongs to the OGLE and Roman teams and for the earlier event search to the Cao team.
