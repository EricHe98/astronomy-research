# Probable · A 104-minute pulse links a Roman candidate to a star known for years

## Maintainer’s brief

One candidate listed as uncatalogued in Roman images probably has **11 seasons of observations** under another name. The OGLE survey measured a pulse every 104 minutes from the ground. In a later catalogue of stars found with the Nancy Grace Roman Space Telescope, the Cao team independently measured a period just 1.3 seconds shorter. The entry had no earlier name attached.

The surprise is **which star pulses**. Look at the top row. The pink cross, where the older map puts the star, almost lands on the star in the square. But when we show only the light that changes every 104 minutes, the star in the ring lights up. Roman saw that on two dates with two different detectors. We checked that the method could also locate a deliberately added signal at the square.

![Actual Roman fields and maps of changing light. In the upper row the pulse stays in the ring. In the lower row the result depends on the pixel mask.](which-star.png)

**Why it matters.** An observer checking whether to spend time on a new variable can now look up 828 earlier measurements. Picking the nearer star would also give the pulse a brightness about 19% too high. Across the wider sample, three such choices make a star look more than twice as bright. A period paired with the wrong brightness can mislead astronomers who use pulsating stars to measure distances.

**The strongest objection** is that a crowded image could contain two different stars with nearly the same rhythm. The lower row shows why we take this seriously. Restoring flagged pixels changes which spot looks brightest there. A second limitation is that observations from five other Roman programmes were too uneven to give an independent confirmation. A specialist would want the ground survey’s own image of the changing light registered against the two resolved stars. That would test the identification directly.

| OGLE suffix | Roman entry | Assessment | What to do |
|---|---|---|---|
| 08589 | RLMCV 05-030180 | **Probable** | Review as a previously known star. The position and neighbour tests work in both visits. |
| 08670 | RLMCV 16-026049 | **Suggestive** | Keep for review. The short observation hides part of the comparison star. |
| 08888 | RLMCV 10-059553 | **Suggestive** | Same limitation. A separate timing prediction also lost to a comparison source. |
| 08525 | RLMCV 02-049822 | **Inconclusive** | Leave unassigned. The brightest pulsing spot depends on the pixel mask. |

If the probable link is accepted, the Cao catalogue’s count without an earlier name would go from **16,978 to 16,977** and the named count from 490 to 491. All 17,468 signals remain. No external list has been changed. The original search for stars with a second pulse was **inconclusive**. It failed to recover enough known examples.

[Four proposed links and tests](cross_identifications.csv) · [All 283 lines of sight](ledger.csv) · [Methods](#methods) · [Physical parameters](#physical-parameters) · [Reproduce the study](REPRODUCE.md)

## Specialist report

### Prior work and new measurements

[OGLE-IV](https://arxiv.org/abs/2309.15147) published the optical pulsators and their periods. [The Cao team](https://skydex.org/roman-lmc-short-period-variable-candidates) found the infrared signals. All four have entries in their earlier by-catch list. Their later, unreviewed periodic catalogue is the release audited here. We supply a cross-reference and tests of which resolved source varies. We make no claim of priority for the stars, their periods or every previous attempt to link them.

| Earlier work | Previous measurement | What this audit adds |
|---|---|---|
| [OGLE-III](https://arxiv.org/abs/1004.0950) and [SuperMACHO](https://cdsarc.cds.unistra.fr/viz-bin/ReadMe/J/AJ/140/328) | 92 multiples among 2,786 and 138 double classifications among 2,323, respectively | [All older matches](prior_matches.csv). Six of 195 full-window nominal singles already have SuperMACHO evidence for a second frequency. |
| [OGLE-IV LMC delta Scuti catalogue](https://ogle.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/dsct/) | 15,256 stars, including 639 multiple and 14,617 single | 10 and 266 respectively inside the Roman margin. The optical search recovers 7/9 known in the period-ratio band. Roman recovers only 3/6 long-window positives. |
| [Cao release and methods](https://skydex.org/roman-lmc-short-period-variable-candidates) | 17,468 periodic, 490 identified, 16,978 with no match. 188/202 OGLE-IV delta Scuti recoveries by their definition. | We recover all 188 printed names in the [geometric audit](radius_inputs.csv). Two lie outside our 5″ margin. Four *other* entries lack a name and match the period test. Our selection differs from theirs. Do not increment the numerator of 188/202. |
| [vishnu597](https://huggingface.co/datasets/vishnu597/roman-wfi-lmc-timeseries-variables) | 4,076 candidates from a separate Roman reduction | Consistent periods and positions for 08525, 08589 and 08888. [Distances to each position](position_prior.csv) use the same photons. |
| [Fung’s unreviewed analysis](https://doi.org/10.5281/zenodo.25378230) | Six detectors, 53 reported uncatalogued candidates and tests of known stars | [Three direct comparisons](PERIODS.md). In particular, the two trial second periods of 08808 differ by almost exactly three cycles between visits. The data do not settle the alternative. |

#### Four entries for catalogue review

The optical prefix is **OGLE-LMC-DSCT-** and the infrared prefix is **RLMCV**. The linked rows come from [the pinned release](previous_files.json). The Roman periods are their measurements. We hold the published OGLE period fixed in our extraction. A small residual between the two earlier surveys is informative because the Roman search measured its own periods. A fit at an imposed period would not provide the same test.

| OGLE | Roman row | OGLE period (hours) | Cao period (hours) | Cao − OGLE (s) | Their F146 AB | Our long / short F146 AB |
|---|---|---:|---:|---:|---:|---:|
| 08525 | [02-049822](https://github.com/macrogrants/skydex/blob/3fcfac3ff962f14dd1d8af9ab2b4ad5aa80e1b9c/findings/code/roman-lmc-short-period-variable-candidates/periodic_dsct_dateA_confirmed.csv#L2128) | 1.462626 | 1.46246 ± 0.00098 | −0.60 ± 3.53 | 21.58 | 21.585 / 21.547 |
| 08589 | [05-030180](https://github.com/macrogrants/skydex/blob/3fcfac3ff962f14dd1d8af9ab2b4ad5aa80e1b9c/findings/code/roman-lmc-short-period-variable-candidates/periodic_dsct_dateA_confirmed.csv#L2416) | 1.738533 | 1.73817 ± 0.00074 | −1.31 ± 2.66 | 21.54 | 21.540 / 21.574 |
| 08670 | [16-026049](https://github.com/macrogrants/skydex/blob/3fcfac3ff962f14dd1d8af9ab2b4ad5aa80e1b9c/findings/code/roman-lmc-short-period-variable-candidates/periodic_dsct_dateA_confirmed.csv#L2685) | 1.795939 | 1.79709 ± 0.00113 | +4.14 ± 4.07 | 21.39 | 21.391 / 21.393 |
| 08888 | [10-059553](https://github.com/macrogrants/skydex/blob/3fcfac3ff962f14dd1d8af9ab2b4ad5aa80e1b9c/findings/code/roman-lmc-short-period-variable-candidates/periodic_dsct_dateA_confirmed.csv#L3937) | 1.835184 | 1.83599 ± 0.00085 | +2.90 ± 3.06 | 21.55 | 21.553 / 21.553 |

The quoted period errors combine formal catalogue errors in quadrature. OGLE errors in row order are 0.0035, 0.0086, 0.0052 and 0.0060 seconds. The Roman table rounds periods to 0.00001 hour. Frequency structure, aliases and evolving waveforms remain possible. The last three carry Cao’s warning about the repeating pointing frequency. Their four short visits are marked confirmed, their pixel fields empty and their `known` and `near` fields blank. Their AB values are means. Ours use median PSF fluxes. Differences of up to 0.038 mag between our visits illustrate why the digits for lookup do not represent absolute photometric accuracy.

| OGLE | Long Roman position, ICRS degrees | Long minus OGLE east, north (″) | Cao to long / short (″) | Long to short (″) | Long / short detector | Usable of 648 / 216 |
|---|---|---|---:|---:|---|---:|
| 08525 | 80.105827, −69.460223 | +0.256, −0.501 | 0.020 / 0.031 | 0.010 | 02 / 02 | 648 / 213 |
| 08589 | 80.172875, −69.274690 | +0.212, +0.515 | 0.010 / 0.014 | 0.012 | 05 / 09 | 648 / 216 |
| 08670 | 80.252699, −69.917907 | +0.246, −0.766 | 0.022 / 0.039 | 0.018 | 16 / 17 | 455 / 198 |
| 08888 | 80.555170, −69.598967 | −0.676, −0.280 | 0.016 / 0.013 | 0.004 | 10 / 10 | 648 / 216 |

Positive offsets mean east and north. East includes cos declination. A bright neighbour can bias a ground position. Typical OGLE transformation errors of [0.1–0.3″](https://arxiv.org/pdf/1504.05966#page=23) do not describe the full distribution in these blends. We apply no proper-motion correction. Both comparisons of Roman positions use a shared astrometric system.

### The catalogue boundary

The [matching code](https://github.com/macrogrants/skydex/blob/3fcfac3ff962f14dd1d8af9ab2b4ad5aa80e1b9c/findings/code/roman-lmc-short-period-variable-candidates/09_xmatch.py#L58-L92) subtracts a median offset before applying the 0.5″ OGLE radius. It then tests the brightest periodic candidate against a position and magnitude rule or agreement in frequency. A comparison with uncorrected positions alone misses this first step.

We can [bound the unknown correction](RADIUS.md) because a single shift has to bring **all 188** printed OGLE-IV delta Scuti pairs into range. In coordinates (ΔRA cos 69.5°, ΔDec), intersect their allowed regions on a 0.0005″ grid. Use spherical separations and allow 0.00262″ for rounding and the distance to a grid node. A shift of roughly (−0.071″, −0.0065″) from OGLE minus Roman is one feasible example. It is not an estimate of the actual correction.

| OGLE | Raw OGLE to Cao | Enclosure after correction | Lowest bound across detector omissions | Does geometry suffice? |
|---|---:|---:|---:|---|
| 08525 | 0.563″ | 0.487–0.604″ | 0.436″ | Inconclusive |
| 08589 | 0.548″ | 0.481–0.574″ | 0.437″ | Inconclusive |
| 08670 | 0.791″ | 0.720–0.836″ | 0.672″ | Outside |
| 08888 | 0.737″ | 0.753–0.883″ | 0.735″ | Outside |

The endpoints are rounded outwards. We repeated this on a 0.002″ grid and omitted each detector separately. These are [bounds on a catalogue algorithm](radius_bounds.csv), conditional on identical OGLE input positions and the published rule. They are independent of our fitted pulsation amplitudes. They say nothing about whether a particular variable is genuinely the same star. The [earlier by-catch code](https://github.com/macrogrants/skydex/blob/main/findings/code/roman-j052226-692032-hour-long-brightening/06_variables.py#L185) also computed OGLE associations. We could not verify the intermediate by-catch names. Searches by both sets of identifiers and coordinates cannot exclude an earlier association.

### Physical parameters

A delta Scuti star changes brightness as it expands and contracts. One or more oscillations can be present. The main cycle here lasts about as long as a feature film. The much smaller second signal in the original search would help identify how the star oscillates. This distinction matters for calibrating luminosity against period.

| OGLE | Cycle (minutes) | OGLE mean I / V (mag) | Long F146 semiamplitude (mmag) | Short F146 semiamplitude (mmag) | Long varying fraction (%) | F146 minus LMC modulus (mag) |
|---|---:|---:|---:|---:|---:|---:|
| 08525 | 87.76 | 20.639 / 21.017 | 66.9 ± 4.0 | 62.8 ± 5.9 | 6.21 ± 0.38 | +3.11 |
| 08589 | 104.31 | 20.176 / 20.529 | 62.2 ± 4.0 | 62.8 ± 4.0 | 5.73 ± 0.37 | +3.06 |
| 08670 | 107.76 | 19.381 / 19.967 | 74.9 ± 9.4 | 74.8 ± 9.5 | 6.93 ± 0.87 | +2.91 |
| 08888 | 110.11 | 19.870 / 20.640 | 79.4 ± 4.0 | 79.4 ± 4.0 | 7.35 ± 0.37 | +3.08 |

One millimagnitude (mmag) is 0.001 mag. The percentage is a [fit in linear flux](intensity.csv) to the fundamental Fourier component of the observed cycle, without identifying its pulsation mode. Semiamplitude measures excursion from the mean. A sinusoid’s peak-to-peak range is twice as large. OGLE I and V can contain more than one star. Individual mean-magnitude errors are unavailable here.

For context, [Pietrzyński et al.](https://arxiv.org/abs/1903.08096) give 49.59 ± 0.09 statistical ± 0.54 systematic kpc, about 162,000 light-years, for the LMC. We subtract their distance modulus of 18.477 ± 0.004 ± 0.026 mag from long F146. These are conditional scales before any extinction correction. Depth, membership, blending and absolute calibration add unknown terms. Even 0.10″ spans roughly 4,960 AU at that distance. Neither component masses nor temperatures, physical pairing or individual distances can be identified from these measurements.

### Methods

**Sampling and chronology.** The [original plan](SELECTION.md) scored science and story 4/5 before measuring the stars. [Frequencies](optical.csv) were frozen at `93ce134` before the Roman comparison. The [matching check](MATCHING.md) followed early matching failures on five long detectors. The other 13 were reserved for the position test. We recognized the four blanks only after examining the catalogue join. We committed the [follow-up rules](COUNTERPARTS.md) before examining those four sets of images, and the [other-programme test](FORECAST.md) before using those fluxes. Three cases were on development detectors. Only 08888 was on the reserved set. [The journal](JOURNAL.md) records the sequence, including failures.

**All useful observations.** We searched [MAST](https://archive.stsci.edu/missions-and-data/roman) through 18 December 2026 at 17:36 UTC. For [programme 1018](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/high-cadence-time-series-datasets) we checked all 15,570 detector footprints. One exposure across 18 detectors was off field. The remaining 15,552 catalogues cover 216 exposures on 17 November (short, about 7 h) and 648 on 29–30 November (long, about 21 h). The [header audit](visits.csv) includes 69 times beyond the earlier observing list. We used the archive record, including these times. The 18 detectors observed simultaneously at each of 864 times. We read 1,604,834,471 detections and retained 390,197,113 rows in the union of 40″ neighbourhoods. These counts include the same stars repeatedly.

The [ledger](ledger.csv) includes 283 positions. Five never clear a 5″ edge margin and two lie just outside. Of 276 remaining, 202 have long coverage, 231 short and 157 both. Only 155 have two complete windows. One known multiple, 08275, has just 387 long exposures. It cannot meet the 400-point requirement. The blank-name test covers all 276. We did not search for a second mode in isolated snapshots. Their sparse sampling and different filters could otherwise turn the survey into a search over windows as well as frequencies.

**Which point of light?** In each visit, take the first available reference, then match with a per-frame median translation and a unique association within 0.08″. Reject flagged or ambiguous measurements, non-positive or non-finite fluxes or errors, and fractional errors above 20%. At least 12 repeatedly observed reference stars determine the median magnitude offset. In each 2″ neighbourhood fit a constant, slope, three harmonics of the known frequency and the fixed secondary with bounded residual weights. Match local comparison stars outside 2″ in the same 40″ field. The original closest clean match had to be within 0.35″. Retain its failures when ranking alternative positions.

Require ≥400 points over 16 h on the long visit and ≥100 over 3 h on the short visit. Rank the primary semiamplitude divided by its error. Require scores of six and four respectively, twice the runner-up where present, above all eligible local comparisons, at least 20 comparisons, and positions within 0.10″ on the two visits. These are screening rules. [All neighbours](neighbours_late.csv) and [short-visit alternatives](neighbours_early.csv) remain in the record. We cannot recover a star absent from the reference catalogue altogether.

**Can a wrong clock win?** Substitute two other stars’ frequency pairs per eligible target, keeping the actual sky and time series. Of [310 trials](mispaired.csv), 18 pass the position rule at 17 stars. All repeat the originally selected location and fall within 0.269 cycle of the true primary across the long visit. None of 181 trials more than one cycle from all fitted frequencies and primary harmonics repeats. This leaves 18/129 in the overlapping group. A short visit is a poor discriminator between close frequencies.

The [phase check](PRIMARY.md) uses the OGLE period to propagate between the first heliocentric midpoints. Demand an absolute wrapped drift below 0.10 cycle in both long models, with an estimated scale below 0.05 cycle. Allow separate long offsets at the 108 repeating pointing steps. Require both amplitudes to survive. This leaves 109/117 true-clock positions and one of the 18 apparent repeats with a wrong clock. Then [reselect local comparisons](FLUX.md) at the revised brightness. On the long and short dates 0/24,607 and 2/24,277 eligible comparisons reached the respective score thresholds. These rows can recur. The revised local maxima and errors cost no further positions.

#### How much does the choice of position matter?

| Selection | Two-date positions | Missed by first long match | Still missed by nearest well-covered row within 2″ |
|---|---:|---:|---:|
| Initial rule | 117 | 23 | 12 |
| After pointing, phase and flux checks | 109 | 21 | 10 |
| Of those, reserved detectors | 85 | 16 | 6 |
| Of those, changed detector between dates | 36 | 5 | 3 |

The last two rows overlap. The 40 other two-date targets never supplied two clear positions. Initially the long match missed 5/26 on development detectors and 18/91 on reserved ones. Of the 23 misses, ten lacked a clean match and 13 selected another star. Fourteen pulse positions were within 0.35″ anyway. The original miss fraction ranges from 17.6% to 21.3% when a detector is omitted. The [whole comparison](primary-positions.png) shows the two losses under the later model, 08162 and 08776. Only 4.2% and 11.9% of the weakest phase response survive removing the pointing pattern. The first is the only one of 23 without a consistent earlier Roman counterpart.

![Each row shows which of 648 starting exposures would choose the repeated star. The limiting control is shown with its neighbour below.](reference.png)

Changing only the starting image selects the pulse position in [92 to 101 of 117 cases](reference_summary.csv), with 94 on the first and a median of 97. Seventy-nine always succeed, 13 never do, and 25 change. Requiring good visit-wide coverage improves the result more than choosing a lucky image. Among 109 robust positions, the closest well-covered source within 0.35″ gives 95 agreements. Expanding to 2″ gives 99. [Applying a shift from other detectors](astrometry_counts.csv) also gives 99, with one new loss. For all ten remaining disagreements, at least one earlier reduction of the same Roman observations supports the pulse position. There is no basis for applying this miss fraction to an arbitrary catalogue.

![Paired brightness differences for the positional and pulsation choices, including large and inconclusive cases](brightness.png)

The median absolute long mismatch among those ten is 0.151 mag, ranging from 0.115 to 0.188 when a detector is dropped. Eight have enough [paired short data](brightness.csv) to repeat the comparison. 08497 lacks a usable comparison and 08556 has only 55 pairs. In three cases, the nearer star is much brighter on both dates.

| OGLE | Nearest minus pulse, long (mag) | Short (mag) | Long flux ratio | Apparent distance ratio if misassigned |
|---|---:|---:|---:|---:|
| 08383 | −1.223 ± 0.010 | −1.230 ± 0.012 | 3.09 | 0.57 |
| 08670 | −0.968 ± 0.014 | −0.982 ± 0.014 | 2.44 | 0.64 |
| 08888 | −1.040 ± 0.010 | −1.036 ± 0.010 | 2.61 | 0.62 |

Use only frames with both stars measured. Flux scales as 10^(−0.4 Δm). For the *same assumed luminosity and extinction*, distance scales as 10^(Δm/5). These ratios illustrate the cost of attaching the wrong brightness to a period. They do not correct anyone’s distance measurement. The [most extreme comparison](reviewed_positions.csv), 08776, fails the pointing test and is excluded.

#### Could the names be coincidences?

![Measured periods and offsets for the four sources, with chance comparisons and optical phase checks](catalogue-clocks.png)

We kept [every pair](counterpart_pairs.csv) of a target and a published periodic source within 2″. There are 206, of which 186 are named and 20 blank. Periods agree within 1% for 182 named and four blank pairs. The named exceptions are 01372, 08130, 08317 and 08754. Each proposed Roman position has only one [OGLE-IV delta Scuti neighbour](counterpart_neighbours.csv) within 2″ when the entire OGLE list is searched. That statement does not rule out other types of variable.

| Test of blank rows | Pairs within 2″, no period cut | Pairs within 1% | Most in one trial | Pairs within 0.1% |
|---|---:|---:|---:|---:|
| Observed sky | 20 | 4 | 4 | 4 |
| 256 shifted sky maps combined | 3,239 | 44 | 2 | 2 |
| 275 period rotations combined | 5,500 | 115 | 3 | 10 |

Move all positions together by 10, 20, 40 and 80″ at 64 bearings per radius. Separately hold positions fixed and rotate the 276 periods through all nonzero shifts in ID order. At 1%, actual blank matches number zero, four and four at 0.5″, 1″ and 2″. The 0.1% comparison follows inspection. [Every trial](counterpart_trials.csv) is retained. We did not try hundreds of independent skies. The finite counts, selection of this question after matching and recurring stars preclude a calibrated discovery probability.

For an independent optical timing check, extrapolate [11 observing seasons](counterpart_phases.csv) without adjusting the frequency. Fit three harmonics, seasonal offsets and the secondary. Propagate period errors from the weighted optical mean epoch and compare the phase of peak **magnitude** with 105 named controls. The median shift is +0.038 cycle and the robust scatter 0.110 (0.107–0.123 omitting one detector). The four residuals in table order are +0.081, +0.035, +0.158 and −0.094 cycle. All four and 92/105 controls are within a quarter cycle. **None** reaches the specified precision below 0.10 cycle once control scatter is included. This test cannot decisively reject an identity.

#### Where the light changes

Download 648 long and 216 short calibrated 49 × 49 cutouts at each of four fixed positions. Register by each exposure’s sky transformation on a 0.105″ grid. Use heliocentric midpoints, subtract an outer background and apply the catalogue zero points. At each cell fit the two periodic components in **intensity**, with the additional frequency as a nuisance. One model accounts for detector motion and pixel phase. A second adds five shared time series from pixels 0.6–1.7″ away. Smooth the sine and cosine maps with a 0.7-cell Gaussian, then measure the largest amplitude within 1.6″ without fixing the peak to any star.

![Median fields, two motion and background fits for each date, rival positions, missing pixels and control failures](counterpart-maps.png)

The [strict mask](counterpart_maps_early.csv) rejects all flagged pixels. Repeat admitting pixels with only the jump flag, with other quality cuts unchanged. [Compare all eight alternate maps per model across the two dates](counterpart-jump.png). Require a peak within 0.10″ of the selected row in both models. The offset plus twice the largest of 0.02″, model movement and block errors must be under 0.15″. Reject any rival beyond 0.30″ with at least 75% of the peak amplitude. A separate test adds a triangular variation at 6.803 cycles/day near a real neighbour. Require both positions recovered to 0.10″ and separated by more than 0.45″. The added signal tests the ability to tell the stars apart. It provides no evidence of a real pulse.

| OGLE | Largest map offset, long / short | Short comparison star, best usable frames within 0.10″, strict / relaxed | Displaced control passes out of eight | Overall link |
|---|---:|---:|---:|---|
| 08525 | 0.003″ / 0.670″ | 0 / 185 | 2 | Inconclusive |
| 08589 | 0.003″ / 0.013″ | 152 / 216 | 8 | Probable |
| 08670 | 0.006″ / 0.016″ | 95 / 216 | 6 | Suggestive |
| 08888 | 0.003″ / 0.010″ | 96 / 211 | 6 | Suggestive |

Each control combines a date, model and mask. Reported offsets are numerical distances within the maps. The 0.02″ floor limits their interpretation. A cell needs at least 130/216 frames on the short visit. The [coverage record](counterpart_coverage.csv) shows exactly why three strict tests cannot recover the neighbour reliably. In 08525 admitting the flagged pixels moves the short peak to the neighbour. A different mask cannot erase the original failure.

For **08589** the other star is 0.615″ away. All eight tests recover an artificial pulse there to within 0.017″. On the actual maps the strongest competitor has under 8% of the primary amplitude. The catalogue pulse survives at 15.3 and 15.7 error scales, and its maximum phase drift is 0.005 cycle against a 0.015-cycle scale. These are consistent with the proposed link. The new extraction reuses the catalogue photons. It checks location independently of the catalogue’s source assignment.

The [long](counterpart_maps_late.csv) and [short](counterpart_maps_early.csv) positions, [long](counterpart_displaced_late.csv) and [short](counterpart_displaced_early.csv) control trials and [block omissions](counterpart_omissions_late.csv) retain all outcomes. We required both dates, both masks, the phase and pointing checks, brightness-matched controls and no precise timing contradiction. After the short maps we distinguished stable positions with an incomplete control (**suggestive**) from competing peaks (**inconclusive**). This distinction did not relax the probable rule.

#### Inconclusive · Can five other programmes predict these pulses?

We froze the main magnitude sinusoid from the long visit, including its phase and size. [Other public F146 observations](additional_windows.csv) change cadence, photons, detector placements and epoch. They share the telescope and some calibration. The original date description was incomplete. The extra observations span 15 September to 8 December, including six exposures after 1018. We used both earlier and later dates.

Of [341 footprint intersections](additional_frames.csv), 13 fail the edge rule. Of the remaining 328, 55 had no match and 15 were flagged, leaving 258 measurements. Use header midpoints with a heliocentric correction. For 28 predicted-state headers from 1008 we used the Earth as a proxy. The projected difference from interpreting those vectors in the other programmes’ frame is below 0.60 s. Test ±10 s, ±1 published period error and the alternate pointing fit. Apply the same quality, matching and zero-point cuts as in 1018. Subtract a separate mean per programme and detector from the forecast x and measurements y. Compare residuals against a constant and the inverted wave. Also test offsets by programme alone and by programme, detector and date together.

| OGLE | Used / available | Informative dates | RMS around fixed / constant / inverted (mmag) | Response ± error scale | Best comparison response |
|---|---:|---:|---:|---:|---:|
| 08525 | 86 / 102 | 10 | 81 / 96 / 123 | 1.31 ± 0.57 | 0.69 |
| 08589 | 74 / 91 | 9 | 48 / 58 / 81 | 1.02 ± 0.56 | 0.87 |
| 08670 | 33 / 47 | 2 | 16 / 29 / 61 | 0.74 ± 0.58 | 0.54 |
| 08888 | 65 / 88 | 7 | 79 / 89 / 112 | 1.05 ± 0.40 | 1.17 |

![Each measurement against the fixed prediction, a constant and its opposite. The lower row tests nearby stars.](additional-forecast.png)

The response is Σxy/Σx². A value of one reproduces the fixed amplitude and phase in projection. The displayed predictions were never rescaled. Compare the response with the largest of regression uncertainty, [omitting whole groups](additional_omissions.csv), alternate offsets and forecasts, and zero-centred rms among [comparable controls](additional_scores.csv). The [locked rule](FORECAST.md) also requires adequate coverage and leverage, improvement under all offsets, positive omissions and beating all comparable alternatives.

**All four fail the three-error requirement.** For 08670 only one programme and two dates remain. For 08888 another position scores higher. No precise negative response contradicts the proposed identities. The [programme breakdown](additional_programmes.csv) explains why exposure counts overstated sensitivity. After subtracting detector means, median control scatter was 16–18 mmag in photometric programme 1006, 73–89 in alignment programme 1028 and about 350 in unguided programme 1047. These are [control observations](additional_field_scatter.csv) with residual degrees of freedom. All programmes remain in the verdict. No favourable subset is promoted.

#### Inconclusive · Did extra light dilute the ground pulse?

A steady neighbour adds light to the denominator when the pulse is expressed as a percentage. Subtracting faint from bright in linear units cancels any truly constant contribution. This distinction has a long history in [difference imaging](https://arxiv.org/abs/astro-ph/0012143) and [work on Cepheids](https://arxiv.org/abs/astro-ph/0001417). We compared both quantities directly in [117 stars](intensity.csv) using the primary Fourier component, the same weights and nuisance terms, seasonal omissions for I and 108-exposure blocks in F146. Magnitude 20 in each system is one unit. Ratios between systems are meaningful **relative to other stars measured the same way**.

Among 52 robust named controls with offsets ≤0.15″, the median I/F146 fractional amplitude ratio is 1.63 with a standard deviation of 0.32. For 08670 and 08888 it is just 0.49 ± 0.09 and 0.63 ± 0.12. Compare the amount of *changing* light instead. Their ratios are 3.10 ± 0.56 and 2.96 ± 0.54, much closer to the control distribution of 3.60 with standard deviation 0.52. The two control medians range from 1.59 to 1.65 and 3.52 to 3.63 under [detector omissions](intensity_distribution.csv). This comparison suggested dilution after inspecting the measurements. It is not an independent test.

![The contrast between fractional and variable-light ratios, and the unstable comparison in a closer passband](dilution.png)

For a separate test we used [all 244 eligible F087 observations](red_frames.csv) from 257 footprint intersections. This band is [closer to I](https://roman-docs.stsci.edu/roman-instruments/the-wide-field-instrument/observing-with-the-wfi/wfi-optical-elements) than F146. Thirteen edge losses, 25 unmatched and 16 flagged leave 203 measurements. Fit three harmonics at the OGLE frequency and a separate mean per programme and detector. Compare one harmonic and programme offsets alone. Take the largest of the regression vector error, model movement, [control rms](red_scores.csv) and [whole-group omissions](red_omissions.csv). Test a further 20% and 40% change in amplitude across filters or epochs. The [predeclared test](DILUTION.md) also required beating similarly sampled neighbours, ≥20 comparable controls and sufficient coverage.

| OGLE | Usable F087 | Paired frames / detectors | Neighbour / pulse mean flux | What prevents interpretation |
|---|---:|---:|---:|---|
| 08525 | 62/68 | 56 / 14 | 17.09 ± 2.86 | One point left after dropping 1006 |
| 08589 | 55/65 | 50 / 10 | 0.88 ± 0.07 | Omitting detector 5 raises the fit from 8.5% to 254%. The error scale is 232 percentage points. |
| 08670 | 32/47 | 29 / 7 | 2.32 ± 0.27 | Four points left after dropping 10 November. A comparison star also scores higher. |
| 08888 | 54/64 | 49 / 12 | 1.89 ± 0.17 | Eight points left after dropping 1006 cannot constrain the fit |

The ratio is the median of simultaneous flux ratios. Its scale includes the spread over detectors, programmes and dates. If all that flux entered a ground measurement as a constant, a fractional amplitude A would become A/(1 + ratio). For 08670 the nominal 9.4% would become 2.8%, compared with 3.4 ± 0.4% in I. This is a conditional illustration only. **No star passes the [full comparison](red_results.csv)** under either allowance. The amount of neighbouring light entering the OGLE reference, passband response and amplitude evolution remain unknown. We used F087 for its proximity to I. Other bands would require additional assumptions about colour and phase.

### Inconclusive · How often is a second rhythm missing?

This was the original question. If the shorter period is about 77% of the longer one, two ways of oscillating radially are physically plausible. Even two true peaks in the same patch of sky could come from different stars. We needed a test that recovered known examples before interpreting a lack of new ones.

![Fate of the complete long-visit sample and sensitivity at the ground-predicted frequencies](field-screen.png)

**Ground search.** The [input archive](optical_files.csv) has OGLE-IV I observations for 275 targets and an explicitly flagged OGLE-III fallback for 01386. Keep finite points with positive errors no larger than 0.5 mag or four times the median, whichever is smaller. Require ≥100 points and four seasons. Fit seasonal zero points, a season-dependent primary where sampling allows, and two further harmonics. Search both sides of the primary with shorter/longer ratios 0.755–0.785. Sample six times per independent interval and refine the six strongest peaks per side by simultaneous weighted regression. See [Zechmeister & Kürster](https://arxiv.org/abs/0901.2573), [VanderPlas](https://arxiv.org/abs/1703.09824) and the [implementation](OPTICAL.md). Compare daily and yearly aliases, adjacent ratio bands, two time halves and deleted seasons.

The ground amplitude screen required five times the larger of the regression and season error in the amplitude direction, with positive projections in both halves. It forwarded 22/266 nominal singles, including 15/195 with full long coverage. An [early-to-late prediction](season_confirmation.csv) gave no new family-wide success, even missing real doubles. The [V observations](visible.csv) change filters but often share the observing seasons. We also checked [earlier OGLE data](third_phase.csv) and [SuperMACHO candidates](supermacho_ground.csv). See [validation](VALIDATION.md) for the limits on phase coherence.

**Roman screen.** For each nominal single use its fixed ground winner. For a known multiple use its published secondary. Require the long coverage above, secondary amplitude at least four times its adopted error, and greater improvement than shifts of ±1 or ±2 sidereal cycles per day. Compare against [3,009 distinct field controls](family_controls.csv) assigned across the 15 forwarded rows and [32,700](wide_control_hashes.csv) across 169 finite-score rows. The [80](family_maxima.csv) and [54](wide_family_maxima.csv) disjoint sets reached maxima of 1.38 and 1.95. A maximum outside these trials can resolve a rank only to 1/81 or 1/55. Neither number is a probability that a particular frequency is real. In [390 adjacent-band tests](sidebands.csv), 338 had fits and none passed. The repeated use of the same field and similar periods limits those checks.

| Single-mode selection | Stars | Original usable long fits | Clear primary with repeat-pattern error test | Secondary passes both long models |
|---|---:|---:|---:|---:|
| Full long coverage | 195 | 134 | 127 | 3 |
| Exclude six SuperMACHO flags, original denominator | 189 | 129 | 122 | 3 |
| Also exclude 28 prior Roman multiple flags | 161 | 111 | 105 | 1 |
| Also exclude the remaining Fung report | 160 | 110 | 104 | 0 |

[Thresholds and counts](sensitivity.csv) use the initial match without replacements. The original [195 outcomes](ledger.csv) reconcile to 24 with no clean match, two without a ground frequency, nine with inadequate coverage, 26 with a weak primary, 131 below the secondary threshold, two without a ground pass and one previously reported. Of 160 after prior-work exclusions, 104 have sufficient [sensitivity at the initial position](parameters.csv) with a clear primary. Their median four-error threshold is 16 mmag in observed semiamplitude, approximately 1.5% in flux. It is at most 20 mmag in 98. These thresholds apply to a fixed frequency in a potentially blended measurement. We have no calibrated completeness curve or population upper limit.

| Positive control | Usable long points | Original score | Result |
|---|---:|---:|---|
| 01300 | 648 | 0.17 | Weak secondary |
| 01372 | 648 | 7.71 | Passes both models |
| 01403 | 436 | 4.35 | Passes only the original model |
| 08074 | 162 | 0.69 | Insufficient coverage |
| 08156 | 0 | — | No clean first match |
| 08830 | 594 | 7.58 | Passes both models |

**We required four successes out of six.** The original three, and the two left under the pointing test, both fall short. Replacing the position after seeing the outcome cannot repair that failure. [08156 and 08740](missed.png) are the only additional neighbour rows that passed the long secondary screen. Both short secondary fits were weak. In 08156 a different pixel mask moves the short solution, with errors over 1″. In 08740 there is no eligible displaced control. [Every map and control decision](missed_locations.csv) remains available.

The three long single-list successes each have a qualification. [08375](CASE.md) is **inconclusive** for shared origin, despite a strong second rhythm, and had an earlier multiple flag. [08358](DETECTORS.md) has **probable** repeated localization within one unresolved source across different detectors. It failed the optical screen and already had a Roman flag. [08808](PERIODS.md) is **inconclusive** between two different proposed second periods. None establishes a previously unknown double-mode star.

### Error budget and limits of reuse

| Effect | Treatment | Remaining limitation |
|---|---|---|
| Time correlation and pointing | Take the largest of residual regression, deleted half-hour and two-hour blocks, local control scatter and 4 mmag. In the long stress test include whole 108-exposure groups, 108 separate offsets and coefficient movement between models. | Only six long and two short pointing sequences. The short result cannot measure a reliable whole-pattern variance. |
| Choosing a sky position | Report runners-up, local comparisons, model changes, spatially displaced tests and detector omissions. For long-to-short phase add period propagation and 0.001 cycle for timing. | Recurrent blends can survive both visits. The 0.02″ map floor is a working scale. It does not establish absolute astrometric accuracy. |
| Brightness | Convert nJy to AB with [31.4 − 2.5 log₁₀ flux](https://roman-pipeline.readthedocs.io/en/1.1.0/roman/source_catalog/main.html). Paired contrasts use complete pointing groups, alternate averaging, the inter-visit difference and an empirical floor of about 0.010 mag. | Filter response, extinction, unrecognized companions and field calibration limit absolute interpretation. |
| Effective sample size | Drop entire seasons, observing dates, programmes and detectors where applicable. Use actual control scatter when it exceeds a formal error. | Omission ranges indicate sensitivity to grouping. They are not confidence intervals. Nearby stars, releases and repeated extractions share errors. |

## Review and reuse

Read the [adversarial review](ADVERSARIAL.md) before using the proposed names. The [reproduction guide](REPRODUCE.md) gives commands, inputs, checksums, uncertainty definitions and the full offline check. The [journal](JOURNAL.md) distinguishes the prospective screen from the later catalogue work. The [cross-reference](cross_identifications.csv) preserves every decision, including the alternatives that failed. The [guide](guide.csv) and [reviewed positions](reviewed_positions.csv) are for checking a proposed target list. Use the actual sky coordinates and the `robust` flag and the individual decisions before associating a mean flux.

A short data note or a versioned annotation to the public variable-star release would be appropriate after independent inspection. The missing work is to compare against the catalogue authors’ full displaced positions, recover ground reference or difference-image centroids, and obtain resolved observations in a matched passband with a different pointing pattern. Reopen the second-mode census only with a separately validated recovery rule, more known positives and enough continuous data to separate nearby frequencies.

Credit goes to the OGLE team, the Roman mission and archive teams, the Cao team, and the other observers and analysts linked above. Codex carried out this archival analysis under the maintainer’s direction. The conclusions have not undergone independent specialist review.
