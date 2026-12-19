# Probable sensitivity of short-period Gaia eclipse predictions to reprocessing

**19 December 2026 · Large Magellanic Cloud bar · Gaia DR3 and DR4, Roman programme 1018, OGLE-IV**

[Plain-language brief](README.md) · [Reproduction guide](REPRODUCE.md) · [Chronology](JOURNAL.md) · [Adversarial review](ADVERSARIAL.md)

## Which predictions are safe to use?

A predicted eclipse can cost a night of telescope time. [Cao and collaborators](https://skydex.org/roman-lmc-short-period-variable-candidates) reported that many rapid eclipse candidates from Gaia looked steady in Roman infrared data. We asked whether the optical predictions held up. One comparison turned out to be particularly informative. **Reprocess the very same spacecraft visits, and the typical candidate in this selection retains roughly two fifths to one half of its old pattern.** The typical known binary retains nearly all of it.

**Probable processing effect.** The comparison began as a secondary diagnostic. In two disjoint star samples the predicted pattern weakened for 164/169 and 203/208 measurable candidates. Median changes in the contrast between predicted faint and bright visits were −0.040 and −0.048 mag. The latter sample met the [criteria committed before reading its time series](VALIDATION.md). This measures sensitivity to the release, including source assignment, passband and selection on the old fit. It does not tell us which reduction best describes the star.

**Inconclusive original test.** Only 14/51 selected stars could test both later optical and infrared widths. One met both discrepancy rules. Both control requirements failed. **Suggestive neighbour effect.** Directions measured with Roman predict some variation in Gaia, including in systems with real eclipses. The causal contribution to the processing effect is unknown.

A follow-up team can use the [first sample](processing.csv) and [outside sample](outer_result.csv) to check whether a particular forecast is supported by both reductions. An unstable forecast warrants a fresh light curve before scheduling a narrow window. Do not delete candidates, multiply published depths by a common factor or infer the purity of Gaia's catalogue.

![Original versus reprocessed G coefficients and their spread among the two samples and the controls](retention.png)

## Prior work and new measurements

| Source and scope | Earlier measurement or prediction | What this audit adds |
|---|---|---|
| [Mowlavi et al. 2017](https://arxiv.org/abs/1703.10597), [2023, Eqs. 1–3, Table 6, §4.3](https://arxiv.org/abs/2211.00929) | 2,184,477 DR3 candidates. In their LMC region 13,897/26,020 had no OGLE-IV match, falling to 1,446/8,358 above rank 0.5. They warned about crowding and judged at least a third of the new cases real by inspection. | Here 518/604 rapid entries lie beyond 2″ from all seven OGLE groups. In this restricted box, 448 have usable paired data and 435 have a smaller coefficient. Different sky, period and matching rules. No new estimate of the genuine fraction. |
| [Cao et al., 11 December, unreviewed](https://skydex.org/roman-lmc-short-period-variable-candidates), [pinned counts](https://github.com/macrogrants/skydex/blob/3fcfac3ff962f14dd1d8af9ab2b4ad5aa80e1b9c/findings/code/roman-lmc-short-period-variable-candidates/summary_xmatch_catalogs.csv) | 2,029 Gaia ECL in the box, 831 Roman matches, 695 searched, 205 in range and 16 recovered. Of 173 without OGLE, 154 called constant, median fitted semi-amplitude 0.12%. Recovered 60/69 short OGLE systems. | Same initial 2,029. Geometry selects 225, including 191 without a nearby OGLE variable. No individual list of their non-detections identified. Our 51 broad, bright predictions yield 38 usable long Roman series, 37 below the infrared cut. Width, period recovery and sinusoidal semi-amplitude are different estimators. |
| [Gaia DR3 geometric model](https://gea.esac.esa.int/archive/documentation/GDR3/Gaia_archive/chap_datamodel/sec_dm_variability_tables/ssec_dm_vari_eclipsing_binary.html), [DR4 photometry §5.1](https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu5pho/sec_cu5pho_intro/) | A fully reproduced G model has coefficient 1. ESA describes changes in calibration, image modelling, effective passband and inputs and cautions against comparing mean photometry. | On identical visits the median coefficient goes 0.984 → 0.434 inside and 0.982 → 0.370 outside. A separate zero point is fitted to each series. No comparable published paired value located for this selection. |
| [DR4 binary selection](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu7var/sec_cu7var_eb/ssec_cu7var_eb_properties.html), [variability products](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu7var/sec_cu7var_intro/ssec_cu7var_dataproducts.html) | Minimum model rank changed from 0.40 to 0.42. A variability flag, class and fitted orbit have distinct meanings. | Among 515 linked candidates, 261 flagged VARIABLE, three best class ECL and zero DR4 binary-table periods. Of 184 linked controls, 126 have periods. This check was opened last. |
| [Holl et al. 2023, Eq. 4, Fig. 18](https://arxiv.org/abs/2212.11971), [Sullivan et al.](https://arxiv.org/abs/2411.04196), [DR4 method](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu7var/sec_cu7var_spursig/ssec_cu7var_spursig_calibration.html) | Scan-dependent blending is known. Models included 10–400 mas pairs. The adaptive-optics comparison found little **mean** contamination beyond about 0.3″ in its sample. DR4 fits angular harmonics. | Externally measured directions, later individual visits. For 23/140 eligible stars, all beyond 0.30″, median G difference +0.032 mag along versus across the pair. A different sample and statistic. |
| [STScI Dataset M](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/high-cadence-time-series-datasets), [earlier field analysis](https://github.com/EricHe98/roman-m13g/pull/14) | 6.9 and 21.2 hours in November 2026. Initial lists of 216 and 579 frames per detector. | Used all 216 and 648, including the additional 69 on the long date. For the 38 usable primary series the median long width is 0.01967 mag versus 0.01971 using only listed frames. |

Credit for identifying the candidates belongs to Gaia and for the comparison systems to [OGLE](https://arxiv.org/abs/1612.06394). The **new question** is how much of a particular forecast survives at fixed visits. See [selection and searches](SELECTION.md), [directional literature](DIRECTION.md) and [validation search](VALIDATION.md). The [VSX listing](https://vsx.aavso.org/index.php?oid=4238986&view=detail.top) for the middle example gives 0.66997 d and G 17.79–17.89, consistent with the DR3 period of 0.669966 d. It credits Gaia and provides no independent epoch test.

## Methods

### Selection and chronology

We used published parameters and geometry first. [The original protocol](SELECTION.md) precedes new epoch measurements. [Epoch rules](EPOCH_RULES.md) resolve the archive flag schema. [The log](JOURNAL.md) records the diagnostic before opening DR3 epochs, including the small DR4 schema check and aggregate Roman quality information already seen. The effect inside motivated the outside test. The DR4 outcome columns were withheld from both. No test was randomized or registered with a third party.

- **Parent.** DR3 classifier ECL in ICRS RA 79.30–81.26°, Dec −70.05 to −69.06°. From [2,029 entries](field.csv) retain 604 with periods 4 min to 17 h, all actually longer than 4.8 h. Use reciprocal fitted frequency. Propagate available proper motion from 2016.0 to 2026.91 for Roman. Require a common detector with a margin above 5″ for ≥95% of the long visit. This selects 225. Within 0.5″ of an OGLE entry are 31, including ten RR Lyrae. Another three lie within 2″. Retain every entry in the ledger. “Candidate” below means the 191 outside 2″ and their similarly selected counterparts elsewhere, irrespective of other catalogues.
- **Controls.** Seek compatible OGLE eclipses within 0.5″, accepting period ratios 0.5, 1 or 2 within 1%. Include longer-period controls to measure response to real variability. Only three of the 72 overlap the 225, giving 294 distinct [targets](targets.csv). Keep the 27 previously reserved positions masked. Twelve of the 225 have earlier study associations, none among the 191. For the later two-instrument question use the 51 with an eclipse term, DR3 G ≤19.5 and uniform model width ≥0.15 mag. The same strength criterion gives 53 optical controls.
- **Repeat.** Among 440 [other entries](outer.csv), freeze 241 candidates and 83 controls with no coverage on either Roman date and more than 2″ inside the box boundary. The remaining 86 and 30 include edge and partial-coverage cases. No repeated source, paired transit or linked DR4 identity across the two samples. Different stars, photons and neighbours. Shared sky region, spacecraft, scan dates, catalogue selection and reductions.
- **Associations.** Require a unique probable DR3–DR4 neighbour in both directions, separation ≤0.5″ and mean G within 0.75 mag. [Inside](links.csv) 293/294 link. [Outside and remainder](outer_links.csv) 437/440 link. Input row counts were 9,980 and 15,610 DR3 and 19,616 and 28,730 DR4 respectively. These include rejected epochs. Never round identifiers through floating point.

### Same-visit comparison

Reconstruct the [published periodic Gaussian and half-period terms](models.py), including copies across phase zero. Define width W as the 90th minus 10th magnitude percentile over 4,096 uniform phases. The full spans reproduce reported eclipse depths within 0.001 mag for 189 in-field candidates. Two pure ellipsoidal fits remain in the broad comparison only.

Use finite positive G fluxes and errors with valid times and magnitudes. For DR3 remove variability-processing rejections in the main run. For DR4 require at least one accepted astrometric-field CCD. Use G BJD(TCB) minus 2455197.5. Match exact transit IDs within each linked source through 28 May 2017 with a 60 s time tolerance. No common ID failed that check. Largest difference in the analysed sets was 21.26 s. Both reductions use the **same DR3 time** to compute each model value. Within the two main candidate rosters 5,116 and 6,797 visits pair before quality cuts. Respectively 356 and 598 eligible DR3 visits and 517 and 695 early DR4 visits lack partners. [Per-source pairing](paired.csv) and [outside checks](outer_checks.csv) retain the losses.

For a star, let m be its vector of predicted magnitudes on the paired visits and y the measured G magnitudes. Fit an intercept and slope b = Σ[(m − mean m)(y − mean y)] / Σ[(m − mean m)²] separately for each release. No phase, frequency, shape or visit selection is fitted here. Compare Δb = b₄ − b₃. The signed ratio b₄/b₃ expresses how much of the original *pattern* remains. All original slopes in the main measured groups are positive. A negative ratio means an opposite pattern. The ratio is neither a flux fraction nor an eclipse depth. Medians of ratios and differences are taken **after** pairing.

Require ≥20 pairs, ≥70% of usable DR3 visits, ≥4 occupied 90-day intervals and sampled predicted width ≥0.5 W. In the first 191 the overlapping losses are 14, 3, 0 and 9. In the outside 241 they are 22, 3, 2 and 12, including two without a link. Raw comparisons without that cut give 185 decreases among 191 and 233 among 239 with coefficients. The measured counts below retain the full denominators.

## Same-visit results and error budget

| Sample | Measurable / roster | Paired transits | Smaller b | Median b₃ → b₄ | Median Δb with block limits | Median fraction retained with block limits |
|---|---:|---:|---:|---:|---:|---:|
| Roman region, candidates | 169/191 | 4,668 | 164 | 0.984 → 0.434 | −0.531 [−0.699, −0.374] | 0.473 [0.311, 0.597] |
| Roman region, known | 67/72 | 2,146 | 35 | 0.999 → 0.999 | −0.001 [−0.018, +0.011] | 0.999 [0.982, 1.011] |
| Outside both visits, candidates | 208/241 | 6,164 | 203 | 0.982 → 0.370 | −0.588 [−0.714, −0.459] | 0.391 [0.286, 0.496] |
| Outside both visits, known | 77/83 | 2,520 | 43 | 0.997 → 0.988 | −0.002 [−0.027, +0.010] | 0.998 [0.973, 1.010] |
| Other positions, candidates | 71/86 | 1,994 | 68 | 0.996 → 0.416 | −0.542 [−0.692, −0.414] | 0.432 [0.310, 0.552] |
| Other positions, known | 29/30 | 909 | 20 | 1.004 → 0.923 | −0.009 [−0.045, +0.017] | 0.991 [0.955, 1.018] |

The last two rows are descriptive. In the first two candidate samples eight and nine slopes respectively change sign. A smaller b can mean an imperceptible change. On the main samples the counts also hold for a decrease in absolute strength. Across the [first](targets.csv) and [remaining](outer.csv) rosters of 518 candidates in total, 448 qualify, yielding 12,826 matched visits. The corresponding 173/185 controls yield 5,575. Keep the groups separate when interpreting the result.

**How the ranges were calculated.** Resample entire common Gaia time intervals across all stars together, crossed with whole Roman detector footprints inside or 6 × 3 equal-coordinate sky tiles outside. For each of 45, 90 and 180 days, use 5,000 draws, recomputing the fits with at least two contributing blocks and nonzero model leverage, then taking an equal-star median with spatial multiplicities. The table gives the widest endpoints of central 95% resampling intervals. The 180-day comparison has only six blocks. These are sensitivity ranges conditional on the roster, waveform and release choices. Shared selection and calibration are not randomised by this procedure. [First ranges](processing_intervals.csv) · [Outside ranges](outer_intervals.csv) · [Omitted intervals](processing_omissions.csv) · [Outside omissions](outer_omissions.csv).

**The entire repeat rule passed.** At least 120 candidates and 40 controls were required. 97.6% of measured candidates decreased (84.2% of all 241), above 80%. Median Δb was below −0.33 and the control median within ±0.10. Every candidate upper limit was below −0.20 and every control interval inside ±0.15. See [all decisions](outer_gates.csv). The repeat tests transfer to other stars under the same selection, not robustness to a different survey.

![Roman F146 images beside both G series for the median case, strongest contrary in-field change and a known system](same_visits.png)

The first star, DR3 4658165604849792384, is the middle case by retained fraction. The curve is fixed at its published shape. The horizontal line is constant light. Both are references, with no fit to a new ephemeris. Points are single visits with formal errors. Roman images in this report cover 3.6″ per side with north up, east left, from the central long-date exposure. The strongest contrary case in the main samples lies outside Roman, DR3 4658131421105706240, with b rising from 0.867 to 1.156.

| Challenge | Measured sensitivity and remaining risk |
|---|---|
| A few epochs or the least-squares estimator dominate | Subtract G₃ from G₄ per visit. Compare the median differences in the faintest and brightest predicted quarters, using floor(N/4) at each end. Medians −0.0401 and −0.0484 mag, with 164/169 and 202/208 negative. Controls +0.0002 and −0.0001 mag. All 90-day deletions give a decrease for 159 and 199 candidates. Weighting by inverse summed error variance gives median Δb −0.526 and −0.592. |
| The change is only a new mean or timing | Separate intercepts absorb offsets. Median central widths over paired visits change 0.123 → 0.084 and 0.127 → 0.088 mag. Known systems give 0.191 → 0.191 and 0.214 → 0.220. A real change in the star between visits cannot explain two reductions of a given visit. CCD membership and treatment of light from neighbours can differ. |
| Flags, identities or unreliable G | Keeping all numeric DR3 points gives 163/172 and 199/209 decreases, median Δb −0.477 and −0.544. Removing both DR3 reject classes restores the main medians. Inside, 142/146 unchanged IDs, 39/40 fully paired stars and 163/167 without a mean-G warning decline. No individual transit is claimed to be wrong. |
| Signal quality and control selection | In-field DR3 rank ≤0.45 gives 134/138 decreases and rank (0.45, 0.50] gives 30/31. None of the three above 0.50 qualifies. In the shared G = 18–19.5, W = 0.10–0.30 range the retained medians are 0.512 versus 0.992 (102 versus 14 stars) and 0.402 versus 0.994 (108 versus 23). See [inside](processing_groups.csv) and [outside](outer_groups.csv) including empty bins. |
| A fitted noise pattern regresses toward zero | This is the leading objection. The control stars have already been found twice. The typical paired control is brighter, slower and higher ranked. In a post hoc [unique assignment](comparable.py) within 0.02 in rank, 0.5 mag in G and factors of two in period and width, only 22/173 controls have distinct matches. Retention 0.522 versus 0.986, with larger candidate loss in 21/22. Just [12 controls](short_binaries.csv) are short, median 0.986, minimum 0.779. Six can be matched separately and five favour a greater drop. [All assignments and failures](matched_checks.csv). This does not remove selection bias. |

### What the newer catalogue says

After locking the tests, we joined [the outcomes](dr4_labels.csv) using the verified links. Of 518 candidates, 515 link. Among these 261 are VARIABLE, 144 POSSIBLE and 110 NON_VARIABLE. Three have [best class](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_all--source_catalogues/ssec_dm_all_source_flags.html) ECL (4658146500756787200, 4658169109541156480, 4658289201076926336). **None has a period in the DR4 eclipsing-binary table.** Among 184 linked controls, 126 have a period, 111 within 1% of the old one, eleven near half or double and four elsewhere. Of the 515, 476 had *old* ranks ≥0.42. A new fit can have a different rank. Applying a new threshold to the old rank cannot reproduce catalogue selection. The absence of a solution adds no independent confirmation of constancy.

## Inconclusive test with later Gaia and Roman observations

### Measurements and failure conditions

**Gaia.** Keep new visits from 1 June 2017 TCB, omit the gap after 28 May, check for duplicate transits. Use the [ESA correction](EPOCH_RULES.md) to field-transit G errors, adding the tabulated magnitude-dependent flux error in quadrature before conversion to magnitude errors. Require 30 usable observations, ≥80% of numeric visits and six populated 90-day blocks. For each of 128 uniformly spaced phase offsets sample the DR3 model on actual timestamps, at the fitted frequency and ±1 and ±2 formal errors. The smallest of five fifth-percentile widths must exceed or equal 70% of W and four times the median corrected error. This tolerates phase drift but misses some aliases and changes in shape.

Resample complete blocks 2,000 times, also testing 45 and 180 days with at least four blocks. Use the largest supported 97.5th percentile or observed width, whichever is larger, plus 0.01 mag. Flag only an upper estimate below 75% of the conservative sampled prediction. No noise subtraction. The allowance is a sensitivity choice. Of 51, all pass retention and time blocks, 40 pass count, 20 coverage and 48 noise. Median 35 usable visits, corrected single-visit error 0.0172 mag and measured width 0.131 mag. The fixed-phase coefficient on new photons has median +0.016 and −0.019 in the paired candidate samples versus +0.939 and +0.931 for controls. Clock drift alone can suppress it. [Phase grids](phase_grid.csv) · [All flag choices](gaia_checks.csv).

**Roman.** Read all 15,552 public F146 detector catalogues on 17 and 29–30 November 2026, 398,970,614 and 1,205,863,857 rows before masking. Keep local neighbourhoods around 225 Gaia and 64 OGLE positions. All are inside on the long date, 172 and 42 have some short coverage. Positions can represent the same star. The nearest references yield 34,259 and 133,342 valid Gaia-position measurements on the short and long visits and 7,442 and 34,097 at OGLE positions. No claim of independent photons at coincident coordinates.

Register to each detector’s middle exposure using up to 80 separate scale stars, with at least twelve ties, progressively tightening the matching radius from 0.25″ to 0.08″. Reject duplicates, flags, warnings, invalid fluxes and relative errors above 20%. Divide by the median relative response of at least twelve calibration stars measured in ≥75% of that visit. Use barycentric times with interpolated spacecraft light-time anchors. Choose the nearest reference within 0.3″, require clean photometry, no companion brighter than half within 0.5″ and ≥80% usable exposures. From neighbours 2–25″ away use up to 100 closest in log flux within a factor of two. Require ≥20 controls meeting completeness. The 90th percentile of their widths must be less than half the predicted width. This accounts for excess scatter beyond formal errors. On the long visit require no phase gap above 0.08 cycles at nominal and ±2 frequency errors.

Measure relative-magnitude widths. For the long date take the maximum including omission of each 216-frame sequence in turn and add 0.01 mag. Flag an upper estimate below half W. For short-period OGLE controls use half the published I depth if no compatible G model exists. A high-quality short-date width above the same cut vetoes the flag. A short quiet sequence proves nothing. [Positions](positions.csv) · [All neighbours](neighbours.csv) · [Both reference choices, rejected frames and widths](roman.csv).

Among the 51, 44 have clean unambiguous long references, 41 pass completeness, 40 have enough controls and 50 pass phase coverage. Failures overlap. On the 38 testable series the median single-exposure error is 0.0025 mag, the observed width 0.0197 and the local 90th-percentile width 0.0312. Use the empirical scatter. Of 41 short-date positions, 32 meet quality and none contradicts quietness. Absolute infrared amplitudes can differ because of colour, unresolved neighbours, a wrong match or the geometry of a grazing eclipse.

### The composite failed

| Rule fixed in advance | Outcome | Interpretation |
|---|---|---|
| At least 17/51 pass both bands without a short-date contradiction. Lower detector limit >20%. | G shortfall 1/16 measurable, infrared quiet 37/38 measurable, both measurable 14/51. Joint 1/51, 2.0%, detector range 0–6.8%. | Failed even on attainable sample size. Unmeasurable stars remain unresolved. |
| At least 20 optical positives testable and at most 10% flagged | 8/53, zero flags | Failed size. The zero-width resampling range for zero observed errors cannot bound the true risk. |
| At least 20 infrared positives testable and at most 10% flagged | 21/34, five flags (24%, detector range 6–44%) | Failed error rate. Four remain after the early veto. Three of 20 fall below the alternative folded-I cut. |

Resample all 18 detectors 10,000 times with each detector’s entire numerator and denominator. This tests spatial dependence within the available observation dates. It cannot cover a date-wide calibration error. [Calibration](calibration.csv) · [Detector counts](detectors.csv) · [All sensitivities](sensitivity.csv). Changing the width cut to 0.10 or 0.20 mag gives 1/120 or 1/26. Using the brightest reference instead changes seven primary matches but leaves the same joint flag. Isolation, larger control scatter estimates and excluding the mean-G warning leave it too. Ten of 51 have a published depth error above half the depth. Requiring smaller errors preserves that flag. Stricter DR4 CCD screening gives 2/51, all numerical data give 1/51.

For the infrared positives use all 64 short-period [OGLE series](ogle_widths.csv) after five reserved exclusions. Select 34 with I ≤19.8 and depth ≥0.15 mag. A supplemental optical check uses 64 phase bins of median I, ≥5 points per bin and ≥20 cycles, with periodic linear interpolation and the same phase scan. Only 41/64 have usable G associations with epoch series, 24/34 in the strong subset. Four of 34 pass optical measurability, zero flags, none testable beyond G = 19. They cannot top up the primary calibration. [Full positive results](positive_roman.csv) · [Fainter comparison](short_check.csv).

![Widths with thresholds and all usable and failed samples, plus the single joint flag, the least reliable optical series and a missed known binary](widths.png)

Read the top row against the solid equality line and dashed cuts. Missing counts have no plottable width pair. The upper estimates already include block or sequence variation and the additive allowance. Below, all usable Roman measurements are plotted. The dashed zero line is constant light. Each date has its own baseline.

- **Only joint flag.** DR3 4657953055443733760, 80.34193°, −69.86005°, period 9.418 h, G 18.986. Model W = 0.230 mag, sampled expectation 0.188, later measured G width 0.084, upper 0.105 against cut 0.141. F146 width 0.0226, upper 0.0327 against 0.115, earlier width 0.0385. Clean isolated reference 0.016″ away, 648/648 long and 216/216 short exposures. A follow-up target only.
- **Largest optical upper estimate.** DR3 4658171823884493184 reaches 3.634 mag and carries the DR4 mean-G warning. A large upper estimate does not confirm the published eclipse. The unflagged cohort gives the same joint outcome.
- **A known binary that fails the screen.** OGLE-LMC-ECL-47782, period 11.753 h, I depth 0.175 mag. Its long width of 0.0379 mag over 644 points falls below 0.0875 even with the margin. The earlier width is 0.1805 over 175 points. Matching at about 0.12″ still leaves room for blending or a wrong counterpart. Sparse outliers and a real narrow dip can both escape a central width.

## Suggestive evidence from neighbour directions

An exploratory association between later G width and the DR3 fraction of images with multiple peaks prompted a separate [directional prediction](DIRECTION.md). We fixed it after seeing widths and before inspecting directions. It tests a sign. When two images overlap along Gaia’s measurement direction, extra light can enter the measurement. When the images are far apart along that axis, the target should look fainter.

Use long exposures 108, 324 and 540 (zero-based). Require a clean Roman target within 0.15″ and the brightest neighbour at 0.20–0.80″ with ≥10% of its flux. Fix the central-frame position angle east from north modulo 180°. Require a repeat in another exposure within 0.08″ per component and 10° in angle. Match [Gaia astrometry](astrometry_files.csv) and photometry by transit, circular-average the valid scan angles and use the absolute cosine of the angle difference. A positive Spearman correlation with G magnitude means fainter at greater projected separation. It differs from Gaia’s own fitted diagnostics.

Require ≥20 paired new observations, ≥80% coverage, four 90-day blocks and both projection extremes sampled (quartiles ≤0.5 and ≥0.75). Compare the end quarters with at least five visits each. [Axis roster](sky_axes.csv) · [All source results](axis_results.csv) · [Sensitivity and gates](axis_summary.csv).

| Group | Repeatable axis → usable / roster | Detectors | Median rank correlation, detector range | Along minus across (mag) | Rotated 45° / old orbit correlations |
|---|---:|---:|---:|---:|---:|
| Other in-field candidates | 31 → 23/140 | 10 | +0.281 [0.117, 0.377] | +0.032 | +0.104 / +0.055 |
| Original 51 | 13 → 11/51 | 8 | +0.433 [0.141, 0.589] | +0.112 | −0.002 / +0.063 |
| Known binaries | 13 → 10/72 | 7 | +0.204 [−0.061, 0.405] | +0.036 | +0.012 / +0.688 |

The prespecified detector and date-deletion tests passed. In the 23, 18/9,999 random within-detector shuffles equalled or beat the statistic (plus-one tail 0.0019). [Complete enumeration](axis_permutations.csv) gives 192/82,944, or 96/41,472 preserving projection eligibility. This is conditional on exchangeable axes. With just eight assignments for the 11, two are as strong. Both groups stay positive in each direction of travel. Offsetting the predicted axes by ±10° gives 0.221–0.276 and 0.332–0.413. Earlier reprocessed visits on the same stars give +0.081 and −0.053.

The [crossed date and detector calculation](axis_intervals.csv) broadens the ranges to +0.0004 to +0.461 and −0.036 to +0.657. None of the repeated candidate pairs lies at ≤0.30″. The controls themselves show a signal. Thus the field supports a possible source of variation, with no reliable attribution to an individual pair or proof of a mechanism for the full processing difference.

![Roman pair directions and the Gaia magnitudes for typical, strong, opposing and known-binary cases](directions.png)

## Physical parameters

These are conditional scales, useful for judging what an eclipse interpretation would require. Read [per-object parameters](physical.csv) alongside the [joint tests](joint.csv). Sample spreads describe different stars. They are not errors on one binary.

| Quantity | Measurement or assumption | Physical meaning and uncertainty |
|---|---|---|
| Measurable candidates, inside / outside | Median period 9.78 / 10.27 h, G 18.81 / 18.81, W 0.117 / 0.118 mag | About 10% less light in the faint part of the published pattern. Period aliases and dilution are possible. |
| Original 51 | Median 9.61 h, middle half 6.98–12.41 h. Median formal period error 0.71 s | Timing errors can accumulate over thousands of cycles. A 0.000049 cycle/day error gives about 0.20 cycles after 4,000 days. |
| Brightness and colour | G 19.07, middle half 18.81–19.16. Median BP−RP +0.89 mag versus −0.05 in the strong optical controls | Apparent magnitudes, uncorrected for reddening and blends. Median multi-peak image fraction 5% versus zero. No reliable component temperature. |
| Predicted central change | W = 0.200 mag, middle half 0.172–0.258 | 100 × (1 − 10^(−0.4 W)) gives 16.8% less light, approximately 15–21% across that middle half. A central range differs from peak depth. |
| Distance and luminosity scale | [LMC centre](https://arxiv.org/abs/1903.08096) 49.59 ± 0.09 statistical ± 0.54 systematic kpc, about 162,000 light years | Assuming membership, zero extinction and no other light, subtract distance modulus 18.477 to obtain median absolute G ≈ +0.59. Median parallax signal-to-noise −0.18. Individual distances unknown. |
| Hypothetical orbit at 9.61 h | Assume a circular binary with total mass 2 solar masses. Centre separation 2.88 solar radii, about 2.0 million km | Kepler’s law a³ = G M P²/(4π²). At 1–6 solar masses, 2.29–4.15 solar radii. These masses illustrate sensitivity. No dynamical mass is measured. |
| Room for each star | With equal masses the [Eggleton radius](https://adsabs.harvard.edu/pdf/1983ApJ...268..368E) is 0.379 a, or 1.09 solar radii at 2 solar masses | The approximate size available before mass transfer. Compact or contact systems are plausible on this timescale. Actual radii, mass ratio, inclination and eclipse geometry are unknown. |

The combination of short periods, high apparent luminosity if placed at the LMC centre and small available stellar volumes makes foreground membership and blended light important alternatives. The 12 short comparison binaries are the nearest empirical analogues here. The selected sample cannot give a rate per star in the LMC.

## What would change the verdict?

The [strongest objection](ADVERSARIAL.md) survives. A model selected because it fitted a noisy DR3 series is favoured on that same reduction. The observed difference matters for planning even if selection explains it all. A specialist would reasonably require independently labelled objects at comparable rank, colour, period, crowding and brightness, several cycles of resolved optical photometry with observation times chosen independently of the catalogue, and a second sky region with a different scanning history. A new fit should propagate joint model errors and allow competing periods before source-level classifications.

A plausible venue for a developed version is an *Astronomy & Astrophysics* research article on survey validation. This is a reproducible archive audit for expert review. Extending the known short-period comparison, testing a different field, and independent human review of the association and calibration code remain outstanding.

**Credits.** This work uses ESA Gaia observations processed by DPAC, OGLE-IV catalogues and time series, and public NASA Nancy Grace Roman Space Telescope commissioning products from STScI/MAST. [Gaia error-table credit and licence](EPOCH_RULES.md#attribution) · [Data sources and commands](REPRODUCE.md). Automated analysis and drafting by Codex. No endorsement by any survey team is implied.
