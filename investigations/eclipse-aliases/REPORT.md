# Probable nightly sampling error behind a 505-day eclipse timetable

**Specialist report · 19 December 2026**

[Plain-language brief](README.md) · [Reproduction](REPRODUCE.md) · [Decision history](JOURNAL.md) · [Adversarial review](ADVERSARIAL.md)

**Probable.** The dominant brightness dip of OGLE-SMC-ECL-07689 recurs about once a day. A ground-based catalogue gives 504.617 days for the proposed orbit. An existing Gaia solution of 1.987 days puts two dips in that orbit. On average the shorter periods predict missing seasons better in both surveys. The full orbital period, classification and any additional long cycle remain **inconclusive**. OGLE already marks the classification uncertain.

This is a result about **which dates to trust for follow-up**. A roughly 254-fold period ratio translates into a fortyfold change in orbital size at fixed mass. In a sample set aside before comparing periods, six of 22,232 matches meet the predicted frequency relation, against 0–3 in each of 200 neighbouring windows. The strongest example is one of those six. The result justifies a catalogue warning and a check of the original light curves before scheduling spectra. It supplies no error rate for all OGLE stars.

**Two important failures.** The original joint test on two *different*, bright stars is inconclusive because one TESS control set missed its threshold. Additional visits help explain the failure. The DECam check on the wider list also failed its control requirement. Neither test independently confirms the 505-day case. All three plans and failures are retained.

## Prior work and new measurements

| Prior publication or table | Earlier numbers and scope | This comparison |
|---|---|---|
| [Pawlak et al. 2016](https://arxiv.org/abs/1612.06394), [Głowacki et al. 2024, Table 1, §5.2 and Fig. 6](https://arxiv.org/pdf/2503.15596) | 48,605 then 75,400 binary candidates of several types. Of 38,827 DR3 candidates in the comparison area, 61% matched, 65% of matches agreed directly and 75.3% allowing multiples. The authors show daily aliases for EROS-2. | Start from 67,971 current ECL identifiers and 49,770 DR4 solutions in padded areas. 26,837 pass our tighter sky match, 3,016 disagree at the stated tolerance and 13 meet this frequency screen. Footprints and matching rules differ. |
| [Gaia DR3, Mowlavi et al.](https://arxiv.org/abs/2211.00929), [DR4 processing](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu7var/sec_cu7var_eb/ssec_cu7var_eb_processing.html) | 2,184,477 DR3 candidates, about 2.4 million DR4 solutions. Many Gaia visits are shared. The [rapid sample](https://github.com/EricHe98/roman-m13g/pull/16) left 10 conflicts out of 3,241 compatible Gaia solutions. | Seven of the ten meet this rule using DR4. In a separate sample with no requirement for DR3 coverage, six further matches survive even at half the frequency tolerance. |
| [OGLE SMC ECL](https://ogle.astrouw.edu.pl/ogle/ogle4/OCVS/smc/ecl/), [Gaia DR4](https://gea.esac.esa.int/archive/), [source 4687198866415705216](physical.csv) | OGLE 504.6172478 d, no period error in this file. Gaia 1.98668579 d, local propagated error 0.65 s. No per-object prior comparison identified. | The difference between the two dip frequencies is 1.00273832 d⁻¹. It misses a sidereal cycle per day by +0.00000041 d⁻¹. The 1σ formal Gaia contribution alone is 0.00000383 d⁻¹. Direct mean absolute errors drop from 0.0574 to 0.0423 mag in G and from 0.0793 to 0.0637 in I. |
| [Jayasinghe et al., V table](https://cdsarc.cds.unistra.fr/viz-bin/cat/II/366), [VSX](https://cdsarc.cds.unistra.fr/viz-bin/cat/B/vsx), [Christy et al. 2023, g table](https://arxiv.org/abs/2205.02239) | LMC 40904 has a tentative 0.1442 d pulsator period and an EW classification at 0.2883960 d. LMC 40989 has a VSX entry named for Gaia DR3. | The prior 0.1442 d brightness recurrence is recovered. At 40989, TESS and SkyMapper favour 0.16864 d between dips. Neither yields a unique orbital period. |
| [Prša et al.](https://archive.stsci.edu/hlsp/tess-ebs), [Kostov et al. 2025, tables 3 and 4](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJS/279/50) | 4,584 and 10,001 systems. | No match in those tables within 6″ of the ten prior or six reserved targets. [Prior records](pilot_history.csv) and [new searches](new_history.csv) preserve empty results. This is a limited prior-work check. |

The sampling mechanism is well known. See [Bayne et al. on 167 SMC systems](https://academic.oup.com/mnras/article/331/3/609/1021457), [VanderPlas on periodograms](https://arxiv.org/abs/1703.09824) and [Dawson & Fabrycky on sampling windows](https://doi.org/10.1088/0004-637X/722/1/937). Our contribution is the separated test in the two Cloud directions, individual cross-predictions and the limits of using lower resolution imaging to arbitrate them. The [selection record](SELECTION.md) lists searches by position, alternative identifiers and recent unreviewed analyses. We also searched the additional OGLE names, the 505-day example’s Gaia and OGLE field identifiers, [VSX and TIC](new_catalogues.csv) and the five comparison tables. None of these checks establishes priority. The absence of an entry is weak evidence given differing names, radii and period conventions.

## The thirteen conflicts

The short names expand to OGLE-Cloud-ECL-number. A is the Gaia DR4 period and B is the published OGLE-IV period. Both are **prior values**, in days, rounded here. The new columns show the frequency residual in millionths of a cycle per day and the outcome of predicting missing seasons. For the ordinary case the residual is |2/A − 2/B| minus 1.00273790935. LMC 53932 uses the sum. A tick means a stable preference for A’s family. A dash means undecided. “Sparse” means the comparison could not run. All 13 pass the G preference in the base reduction, which reuses the Gaia visits.

| OGLE ECL | A (d) | B (d) | Residual | I | Main qualification |
|---|---:|---:|---:|:---:|---|
| **Reserved sample** | | | | | |
| SMC 07689 | 1.986686 | 504.617248 | +0.41 | ✓ | Survives stricter G cuts. V undecided. |
| SMC 07767 | 1.454268 | 5.368681 | −6.68 | ✓ | Direct I preference reverses with a frequency shift. |
| SMC 07920 | 1.102079 | 2.463025 | +5.06 | ✓ | V agrees. OGLE classification uncertain. |
| SMC 01451 | 0.478424 | 0.629394 | −4.32 | ✓ | Strict G test too sparse. Crowded and unreliable independent matches. |
| LMC 53932 | 3.324185 | 4.986386 | +5.34 | — | Also near a 2/3 period ratio. The long family has smaller I error. |
| LMC 40346 | 0.799893 | 0.570921 | +38.93 | — | I gain 0.0029 mag falls short. |
| **Previously inspected** | | | | | |
| LMC 40904 | 0.288396 | 0.337135 | −180.04 | Sparse | Only two I seasons. Already in ASAS-SN. Outside the narrower window. |
| LMC 40989 | 0.337273 | 0.405907 | −63.03 | Sparse | Only 32 I points in two seasons. Brighter neighbour 27″ away. |
| LMC 03784 | 0.440799 | 0.565852 | −13.78 | Sparse | 39 I points. Both earlier EROS bands prefer A. |
| SMC 06960 | 0.619533 | 0.472707 | −21.51 | ✓ | A is longer here. V and EROS blue favour A. |
| SMC 10377 | 0.494901 | 0.658228 | +13.48 | — | Individual DECam pass, failed controls. |
| LMC 57708 | 0.539176 | 0.424439 | +2.29 | — | B family smaller I error, unstable. |
| SMC 08520 | 0.409943 | 0.516000 | +22.56 | — | 0.0015 mag I gain. |

The other [three pilot conflicts](pilot.csv) remain in the record. LMC 34077 has 0.332779 vs 6.351735 d and fails the image forecast. LMC 48277 has 1.258756 vs 2.517494 d and fails the forecast. SMC 08724 has 0.847825 vs 1.695638 d. Neither of its two image frequencies passed. The latter two are compatible with a factor of two under DR4. The original ten were selected using DR3. [Every candidate and alternative test](candidates.csv) includes conflicts outside the nominal screen.

## Methods

### Census and comparison windows

We fixed the [score and thresholds](SELECTION.md) before reading the larger period comparison or new time series. [Census code](census.py) counts both Clouds, all eclipse types and possible nearby OGLE RR Lyrae and δ Scuti stars. Of 67,971 ECL entries, two cataclysmic objects are excluded, 41,114 lack a link within 0.4″ and 18 have a second catalogued variable within 2″. We used mutual nearest neighbours. The [DR4-led search](release4.py) covers all populated order-5 nested HEALPix cells and neighbours, including some extra cells for efficient queries. An ID-only count exposed 43 entries absent from the main source join. Wider astrometry and photometry restored all 43, including 24 accepted pairs.

The 26,837 pairs have two positive periods. The [ledger](clocks.csv) separates 4,215 studied OGLE names and 390 inside the previous Roman field, leaving 18,067 LMC-direction and 4,165 SMC-direction entries. These are directions, not memberships. Select 2,679 of the reserved pairs with no agreement to 1% at period ratios 0.5, 1 or 2. Two similar eclipses yield a dip frequency near twice the orbital frequency. The test asks if the absolute frequency difference, or sum for a reflection through zero, lies within 0.0002 d⁻¹ of 1.00273790935 d⁻¹. At that spacing the two predictions nearly coincide at the same stellar time each night. They differ by half a cycle about twelve hours later.

![Six conflicts at the sidereal frequency, with all 200 local comparison counts and the solar day.](frequency.png)

Shift the centre by ±0.0005 times 1 through 100 d⁻¹. In the [fixed decision](frequency_decision.csv), six clears the minimum of five, supplies both directions, exceeds every shifted count and more than doubles the mean. After dropping any one 2° sky cell the smallest excess is 3.515. Resample cells separately within each direction 5,000 times, using 2° bins in RA and declination, the same grid displaced 1° and 4° bins. The widest envelope of central 95% limits is 0.59–11.48 for the excess over 0.50. These coordinate cells have unequal sky area. Closely related surveys and a common observing strategy can correlate errors across cells. The exact six is an inventory. **1/201** is the best attainable local rank with this design, not a calibrated probability.

| Sensitivity check, reserved sample | Central count | Mean nearby | Largest nearby |
|---|---:|---:|---:|
| Nominal | 6 | 0.500 | 3 |
| Position within 0.2″ | 6 | 0.490 | 3 |
| Exclude ratios near 1.5, 3, 4 and reciprocals | 5 | 0.460 | 3 |
| Half width | 6 | 0.280 | 3 |
| Double width, overlapping comparison intervals | 8 | 0.960 | 4 |
| Tight positions, broader harmonic exclusions and half width | 5 | 0.255 | 3 |

At a solar day there are zero matches. Replacing (2/A, 2/B) with (1/A, 2/B), (2/A, 1/B) and (1/A, 1/B) gives 0, 1 and 1. Four SMC matches stand against a comparison mean of 0.065 and maximum of one. The two LMC cases alone do not stand out. **The result is driven by the SMC direction.** Outside the reserved group the counts are seven rapid and zero Roman-field matches. See [counts](frequency_counts.csv), [every window](windows.csv), [spatial limits](frequency_limits.csv) and the [later joint stress tests](sensitivity.csv).

DR4 positions at J2017.5 are compared with the OGLE J2000 coordinates. Position offsets in [physical.csv](physical.csv) are Gaia minus OGLE, east and north in arcsec. J2000 does not establish a mean measurement epoch. Back-projecting the motions to 2000, 2010 and 2015 shows the sensitivity. For 07689, the original offset is (−0.015, −0.067)″, length 0.068″, or 0.055″ at 2000. All six reserved cases persist for radii from 0.2 to 1″. A deliberately shifted census at 5, 10 and 20″ in eight directions gives 34 incidental 0.4″ matches in total and zero daily flags. Blends at the same position survive that test. See [all displacements](sky_offsets.csv).

### Seasonal prediction

[The secondary design](SEASONS.md) predates the new light curves and follows the catalogue screen. Pick four unused controls per conflict from direct agreements within 0.01%, matched on direction, type, magnitude, log period, log depth and position. Give each an artificial daily competitor with the sign of its paired star. The [distances](season_matches.csv) disclose imperfect matches. Among 65 stars we kept 5,611 of 5,617 [DR4 G transits](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry.html), requiring finite times and magnitudes, positive flux and uncertainty and a contributing CCD. We used 72,358 I and 3,769 V points from all available OGLE-IV series. Three V files are absent. OGLE times are HJD. Gaia times are BJD(TCB) minus 2455197.5 d, restored before folding. The original comparisons are within-band. Exploratory transfers use the reported time bases without a fitted offset. They should not be used as precision eclipse times. See [Eastman et al.](https://arxiv.org/abs/1005.4415).

Divide observations into 365.25-day years starting at JD 2451726.5. With at least three years and 20 points left for every training set, predict each withheld observation by the median of the five closest phases in the other years. Compare the training median and both periods at half, direct and double scale. Average absolute errors by year, weighting years equally. A stable preference must beat both the constant and rival by over 0.003 mag, keep its direction without each year's scores and agree in sign with the direct periods. Rechoose the best scale in 5,000 resamples of whole years. Require both lower central 95% bounds above zero. We separately [refit each omission](season_errors.csv). A shared preference requires both G and I. For attributing a ground ambiguity we also require stability under ±1 formal Gaia frequency error and a stronger ground sampling window. The window is the length of the mean unit vector at the frequency difference or reflected sum, with 0 indicating distributed phases and 1 the same phase every visit.

| Test | Known periods preferred | False periods preferred | Failed or undecided |
|---|---:|---:|---:|
| G, 52 controls | 50 | 0 | 2 |
| I, 52 controls | 37 | 0 | 15, including four too sparse |
| G with stricter CCD cuts, later check | 38 | 0 | 14, including eight too sparse |

The required 26 correct and zero false are met in each main band. Five of 13 cases have a common preference. Four retain it with frequency perturbations. Three retain it with stricter CCD cuts, including 07689 and 07920 from the reserved sample. These are screening outcomes, not calibrated odds. The controls were selected to agree. They cannot estimate how often both catalogues choose the same wrong period.

## The 505-day example

![Gaia and OGLE agree on the approximately daily dip. The long fold brings the ground points together but scatters the Gaia minima.](two-clocks.png)

[OGLE](https://ogle.astrouw.edu.pl/ogle/ogle4/OCVS/smc/ecl/remarks.txt) lists an uncertain classification. At the proposed long period the brightness changes would repeat every 252 days. The sampling-window lengths are **0.927 in I** and **0.145 in G**. A phase reached repeatedly from Chile may be poorly represented elsewhere. The change in cadence is the reason a second fold can mislead even when it appears to contain two eclipses.

| Band | Points / years | Constant | Direct A / B | Best A / B | Gain B minus A, grouped 95% interval |
|---|---:|---:|---:|---:|---:|
| Gaia G | 88 / 6 | 0.0558 | 0.0423 / 0.0574 | 0.0327 / 0.0547 | +0.0221 [0.0090, 0.0343] |
| OGLE I | 2,256 / 13 | 0.0805 | 0.0637 / 0.0793 | 0.0637 / 0.0753 | +0.0116 [0.0046, 0.0243] |
| OGLE V | 76 / 12 | 0.0496 | 0.0472 / 0.0448 | 0.0405 / 0.0391 | −0.0013 [−0.0070, 0.0086] |

All errors are mean absolute prediction errors in magnitudes. The direct difference favours A in **five of six** individual G years and **11 of 13** I years. Year-to-year standard deviations are 0.0176 and 0.0229 mag. Each full refit excluding one year preserves the **family** preference, but a direct G comparison reverses once. G chooses A/2 and I chooses A. In V, B/2 wins on average without meeting the stability test. [Scores](season_scores.csv) · [yearly errors](season_errors.csv) · [intervals](season_limits.csv) · [every threshold](season_gates.csv).

An exploratory transfer uses the other survey's five nearest phases, only subtracting the median residual in the receiving band. A beats B in all six G and 13 I years for **this different test**. Averaging first by night gives 0.0418 vs 0.0838 mag predicting G and 0.0628 vs 0.0866 predicting I. Both catalogues supplied the periods. This is consistency, not an external validation. [All 65 transfers](transfer.csv).

### Scan, crowding and short-term variation

[Gaia’s scan-angle diagnostic](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_main_source_catalogue/ssec_dm_spurious_signal.html) gives a 0.0238 mag combined scan-angle amplitude and +0.105 correlation with the image fit diagnostic. The separate sinusoidal search on 86 visits peaks at 2.01346 d⁻¹, close to **4/A**. In a later check, a recurrence every A/4 gives errors 0.0594 in G and 0.0865 in I, worse than A/2 at 0.0327 and 0.0641. A sharp dip naturally puts power in several harmonics. There is no unique count of orbits in these tests.

A stricter G reduction requires at least eight contributing CCDs, zero processing flags on all nine astrometric CCD slots and no default-colour, dubious-colour or high-order transit problem bits. That leaves 62 points. Their A-family advantage is 0.0133 mag, lower grouped bound 0.0064. The direct comparison also stays positive. [Scan and harmonic audit](scan_tests.csv) · [strict control results](clean_controls.csv) · [all strict decisions](clean_decision.csv).

We also inspected 34 disjoint Gaia pairs and 476 I pairs separated by 0.04–0.25 d, choosing longest separations first without using brightness. Four G changes exceed 0.2 mag in about 1 h 47 min. **None of the four pairs survives intact** under the strict CCD check. Each first endpoint has one flagged CCD. The [blue and red flux changes](smc_colours.csv) sometimes conflict, and the nearest Gaia DR3 neighbour lies only 2.53″ away. Even the shorter timetable loses to constant brightness in several years of the G pair test. The small mean improvement on all G pairs (0.069 to 0.055 mag absolute error) is insufficient for a separate detection. Both I years with pairs favour the short prediction, but scatter greatly exceeds the nominal precision. [Pairs](hour_pairs.csv) · [year comparisons](hour_years.csv) · [all denominators](pair_counts.csv).

## Physical parameters

| Quantity | Value or range | Interpretation |
|---|---|---|
| SMC 07689 position, ICRS, J2017.5 | 16.571028°, −73.251352° | [DR4](physical.csv), source 4687198866415705216. OGLE-IV SMC726.11.21850, OGLE-III SMC111.3.10431. |
| Parallax, μα* and μδ | −0.088 ± 0.153 mas, +0.956 ± 0.107 and −1.244 ± 0.095 mas yr⁻¹ | Formal errors. Parallax does not furnish a useful inverse distance. Membership unconfirmed. |
| Mean G and BP−RP, maximum-light I and V | 19.431, −0.064, 19.363, 19.405 mag | V−I ≈ 0.042. Different filters, epochs and crowding. No temperature inferred. |
| SMC centre as a scenario | 62.44 ± 0.47 statistical ± 0.81 systematic kpc, modulus 18.977 ± 0.016 ± 0.028 mag | [Graczyk et al. 2020](https://arxiv.org/abs/2010.08754). If at the centre and before extinction correction, combined maximum-light absolute V ≈ +0.43. Depth, dust and blending dominate the distance-modulus precision. |
| Published I depths | 0.297 and 0.237 mag, about 24% and 20% loss | Fractional loss = 1 − 10^(−0.4 Δm). No correction for a third star. |
| Repetition of similar dips | A/2 ≈ 23 h 50 min, B/2 ≈ 252 d | The first matches the observations better. Which minima correspond to the same component is unresolved. |
| Separation for **assumed** total mass 2 solar masses | 8.38 vs 336 solar radii, about 0.039 vs 1.56 au | Relative semimajor axis a = [G M P²/(4π²)]^(1/3). Multiply by (M / 2 solar masses)^(1/3). The ratio of 40.1 is independent of that normalization. |
| Folded I width at half depth | 2.8–3.1 hours vs 25–40 days | [Sensitivity range](durations.csv) from 20, 30, 40 bins, two bin origins and every single-year deletion. These are conditional widths, not directly timed eclipses. |
| Conditional sum of radii | At least about 1.5–1.7 vs 52–83 solar radii at 2 solar masses | Central circular geometry only. Width W shorter than first-to-last contact implies (R₁+R₂)/a ≥ sin(πW/P) for an ideal resolved dip. Binning, blends, eccentricity and a wrong clock invalidate that bound. |
| Comparable binary candidate | [SMC 09034](season_roster.csv), I = 19.299, depth 0.293 mag, A = 1.988629 d | Similar apparent brightness and depth with agreement between catalogues. The 671-day alternative in its control row was constructed here. It is **not** a published period. |
| Bright comparison stars LMC 40904 and 40989 | G = 15.27 and 17.06. DR4 parallaxes +0.762 ± 0.014 and +0.217 ± 0.034 mas. DR3 gives +0.798 ± 0.025 and +0.290 ± 0.050 mas. | Likely foreground. Release differences and [DR4 parallax systematics](https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu3ast/sec_cu3ast_results/sec_cu3ast_syst.html) preclude treating formal errors alone as distance precision. |

For a context check, a pair of stars with radii of a few solar radii can produce an hours-long dip in the short orbit. The long fold would require extended stars in this circular model. A blue object of modest combined brightness offers no obvious evidence for them. This argument is conditional on the model and membership. It cannot exclude an additional long signal. The observed magnitudes, astrometry, depth, local period uncertainties and both sizes for **all thirteen** are in the [physical table](physical.csv). Actual masses, radii, temperatures, extinction, inclination and radial velocities remain unknown.

## Independent observations and their limits

### Another camera on the same side of Earth

[EROS-2](https://arxiv.org/abs/2512.12745) covered earlier years in Chile. Six fields have a match within 1″. Use all 3,483 rows in each colour subject to positive errors below 0.30 mag and usable magnitudes, leaving 2,371 red and 3,168 blue. The EROS time is HJD minus 2450000. Reject attribution beyond 0.6″ or a magnitude mismatch above 0.8. SMC 01451 fails both. At LMC 03784 the magnitude match is available in red only. Both colours there favour A by 0.041 and 0.063 mag. At SMC 06960 only blue gives a stable preference, by 0.010 mag. The other comparisons are undecided. The two bands share nights and the Chilean sampling ambiguity. [Identity checks](eros_identity.csv) · [all scores](season_scores.csv).

[NOIRLab Source Catalog DR2](https://doi.org/10.3847/1538-3881/abd6e1) provided 7,563 measurements of 120 entries including neighbours. The [test fixed before retrieval](EXTERNAL.md) used all 65 positions, with matches within 1″ for 64. Require a unique counterpart near the target, valid automatic aperture photometry, uncertainty below 0.10 mag, seeing below 2″ and at least four measurements per retained band. Use approximate mid-exposure barycentric times. Predict each epoch from OGLE I at the two fixed periods with one offset per band, weight nights equally, vary timing by ±180 s and omit each year. Resample nights and years separately. Only 29 controls meet coverage and identity requirements. Two of the full 52 give secure correct wins and zero prefer the false clock. Five correct were required.

**Inconclusive.** For SMC 07689 the 109 observations give errors 0.0436 vs 0.0568 mag. The gain of 0.0132 has a range of −0.0043 to +0.0378 by night and −0.0032 to +0.0741 by year. All rows have neighbour and deblending flags. The nearest comparison source fits a constant better than either transferred clock. No star receives independent credit from this failed test. [All cuts](nsc_scores.csv) · [decisions](nsc_decision.csv) · [limits](nsc_limits.csv) · [actual predictions](nsc_predictions.csv).

### Different longitude and space imaging

![The selected TESS target and two confused fields, all at identical scale.](fields.png)

The [forecast](SELECTION.md) compares a quarter of the OGLE flux deficit with an hourly noise floor and assumed leakage of 0.1% of the brightness-weighted scene, repeated at twice that leakage. This is a planning model. Of 232 TESS sectors at ten prior targets, 196 were excluded because seven stars failed attribution or signal forecasts. We used all 36 for the remaining three. All six reserved cases fail the same forecast, costing 101 sectors, nine at 07689. In that field neighbours inside 42″ have about 363 times the target’s G light combined. The forecast signal-to-noise including leakage is only 0.15. A missing measurement imposes **no upper limit**. [Prior screen](pilot_forecast.csv) · [reserved screen](new_forecast.csv).

[SkyMapper DR4](https://skymapper.anu.edu.au/data-release/dr4/) provided two isolated targets with at least 20 good detections. We used point-spread-function measurements, flags below four, no masked pixels, positive errors below 0.1 mag and at least three points per filter. Convert exposure-start MJD to approximate mid-exposure BJD(TDB) at Siding Spring. Fit independent filter offsets and one common sine and cosine at either dip frequency. At LMC 40904, 29 of 32 points on nine nights favour A. Squared residuals are 0.0446 vs 0.0844 mag². At LMC 40989, 53 of 56 on 20 nights give 0.1507 vs 0.4406. Improvement over B is 47% and 66%, over a constant 62% and 81%. No [night removal](australia_deletions.csv) reverses the preference. The weakest gains over B are 15.5% and 43.3%. This is exploratory, with sparse colours and a common-amplitude assumption. It changes both instrument and observing longitude.

### What TESS can and cannot establish

![An alignment near midnight drifts apart by noon and returns on the next night. The measured TESS bins dim at the Gaia spacing.](daylight.png)

This is an illustration for **LMC 40989**, a different star from SMC 07689. The triangles show the two fixed spacings given a common start, not two independently estimated epochs. Choose the Gaia-frequency minimum closest to mean solar midnight at Las Campanas, within about two hours, and put each exposure after the latest such start. The [illustration](daylight.py) shows 113,452 measurements in the first 24 hours. The remaining 1,279 fall in the tail before the next alignment. The fits use all 114,731 illuminated, quality-selected measurements. The full-frame timestamps are adequate for this comparison, without a source-specific barycentric correction for eclipse timing.

Use 11 × 11 [TESSCut](https://mast.stsci.edu/tesscut/) full-frame cutouts at 1,800, 600 and 200 s cadences. Require quality zero, finite time and target pixels, and half the outer pixels finite. Subtract the median of the outer two pixel rings per cadence and sum a 3 × 3 square. In each sector with at least ten days and 200 exposures, fit a sine and cosine at each fixed dip frequency with an intercept and slope per two-day block. Take the largest of the formal regression error, propagated flux error and rms amplitude of off-frequency fits. There are up to 40 per trial, spaced by 0.05 d⁻¹ from ±0.10 to ±1.05, excluding nearby harmonics. Cadence smearing and imperfect aperture throughput affect absolute amplitudes. The within-sector comparison uses the same timestamps and nuisance terms at both frequencies.

Require four sectors, two observing years and two camera–CCD groups. A winning median ratio must exceed three, median amplitude-to-background five, and at least 75% of sectors must exceed twice the rival amplitude. Check the central pixel and omit each detector and observing year. Use the widest 95% envelope on paired differences from 5,000 whole-sector, whole-year and whole-detector resamples. Enforce a positive lower bound, median position offset below 0.4 pixel and at least 75% inside 0.6 pixel. The [full rules](SELECTION.md) apply both ways.

Of 906 possible control stars, we evaluated 29 in a fixed order until ten passed per group. Eight failed the contrast forecast and one lacked secure TIC identification. Each control competes against a false frequency displaced by one sidereal cycle per day. The original four-sector design sampled the available time span at modest cost. **It failed.** Six of 80 sector centres fell on calibration pixels. Finite values passed the original quality mask, including a series of zeros. No sector has been removed from that decision.

After the control failure and before scoring pilot fluxes, we [specified](JOURNAL.md) a conservative geometric test using [the detector layout, page 44](https://archive.stsci.edu/files/live/sites/mast/files/home/missions-and-data/active-missions/tess/_documents/EXP-TESS-ARC-ICD-TM-0014-Rev-F.pdf#page=44). Accept the whole stamp only if every column is 45–2091 and row 1–2047 in the physical headers, safe under either indexing convention. We then retrieved **all 478 remaining visits** for the same stars.

| Control test | Sectors used / listed | Exposures retained / delivered | Bright and faint recoveries | False wins |
|---|---:|---:|---:|---:|
| Original, no hardware mask | 80/80 | 647,073 / 663,273 | 8/10 and 7/10 | 0 |
| Same four visits, full stamp illuminated | 73/80 | 584,747 / 663,273 | 7/10 and 7/10 | 0 |
| Additional visits only, illuminated | 457/478 | 2,954,205 / 3,178,823 | 9/10 and 10/10 | 0 |
| Combined, illuminated | 530/558 | 3,538,952 / 3,842,096 | 10/10 and 10/10 | 0 |

At least eight per set and zero false wins were required. Removing bad pixels alone often leaves fewer than four visits. SMC 09146 has just three good additional sectors. Even **without** the hardware cut, using all additional visits gives 9 and 10. More visits matter as well as detector geometry. The same control stars recur. The original joint decision stays **inconclusive**. [All masks](hardware_counts.csv) · [controls](hardware_controls.csv) · [per-star results](hardware_rules.csv).

![Both period folds on the same scale, plus the positions of varying light and the neighbours.](space-camera.png)

| Target | Quality-selected, then illuminated | Years / detector groups | Median A vs B amplitude, e⁻/s | Paired A − B and grouped envelope, e⁻/s | Median offset |
|---|---:|---:|---:|---:|---:|
| LMC 40904 | 90,493 of 93,828 → 90,493 | 5 / 3 | 15.80 vs 0.20 | +15.57 [13.61, 15.89] | 0.124 pixel |
| LMC 40989 | 118,424 of 121,866 → 114,731 | 6 / 3 | 3.84 vs 0.12 | +3.73 [3.25, 3.83] | 0.135 pixel |
| SMC 08724, harmonic check | 43,028 of 45,903 → 43,028 | 2 / 3 | 0.28 vs 0.29 | −0.07 [−2.63, 0.17] | 0.530 pixel |

At LMC 40989, including off-detector sector 38 gives +3.72 [3.23, 3.83]. Both bright targets also pass their individual numerical conditions on four visits. These measurements establish which brightness cycle dominates in the apertures. In a later 0.3–11 d⁻¹ scan, the Gaia dip frequency is within one sector resolution of the strongest peak in 13/13 and 13/16 illuminated sectors. The other three favour 0.71, 0.45 and 0.53 d⁻¹, not the OGLE frequency. These slower peaks vary by visit. They remain potential contamination or residual trends. None of the six SMC 08724 sectors has its highest peak near either candidate. Its off-centre maxima and low signal prevent attribution.

[Higgins & Bell](https://arxiv.org/abs/2204.06020) model the instrumental response. We use a simpler positive in-phase centroid over five pixels on a side, calibrated on real controls, and check the full complex amplitude map. The target pixel is strongest in phase and in absolute amplitude in all 29 illuminated bright-target sectors. The median east and north offsets in arcsec are (−1.84, +0.89) and (−1.18, +1.18). We retain the largest calibration radius, 0.240 pixel or about 5″, including the original controls. The expanded groups yield the 0.2-pixel floor. This radius describes performance, not a formal probability region.

* At 40904 the 4.94″ neighbour shares the target pixel in 12/13 sectors. Scaling [TESS rates](https://heasarc.gsfc.nasa.gov/docs/tess/telescope_information.html) by its G and RP flux ratios gives about 2.7 and 3.2 e⁻/s of total light. Even twice the latter falls short of 15.8 e⁻/s. Colour differences, an unusual variable or an uncatalogued source remain possible.
* At 40989 the star 26.97″ away is roughly 5.5 times brighter in G. A deliberately recentered aperture still picks up 68% of the target modulation through overlap, but its central pixel carries 0.25 vs 1.10 e⁻/s. The variable 57.77″ away has 0.011 e⁻/s in its central pixel. Neither is the peak in any illuminated sector. [Positions and red flux](fields.csv) · [aperture tests](field_results.csv) · [every sector](field_sectors.csv).

In the same data, the differences between consecutive minimum levels are +1.04 [−2.09, +2.43] and −0.05 [−0.47, +0.23] e⁻/s, using ±0.05 in orbital phase. The signed sine and cosine components at one cycle per orbit also span zero. [Other widths, harmonics and extractions](parity_ranges.csv) do not supply independent photons. Spots, ellipsoidal variation and pulsation remain possible.

## Error budget, use and next evidence

| Dominant uncertainty | Measured scale or sensitivity | Consequence |
|---|---|---|
| Population selection and shared sky coverage | Six flags become 5–8 under the alternative screens. The weakest grouped lower excess is only about half a case. | Probable excess in the selected comparison. No completeness or population correction. |
| Time sampling and seasonal changes | 07689 direct annual scatter 0.018–0.023 mag, larger than the mean direct improvements. G’s family improvement falls from 0.022 to 0.013 mag with strict cuts. | Weight whole seasons. Report the weaker result and the contrary V tendency. |
| Blending and instrument | Neighbour 2.53″ from 07689, all 109 DECam measurements flagged. TESS centroid radius up to 5″ on other targets. | No confirmed identity for every signal. The cleanest TESS fields cannot validate the most crowded ones. |
| Model and physical scale | Half versus whole period, possible eccentricity, assumed mass, differing band depths | No measured masses, eclipse ephemeris or unique orbital period. |

The strongest objection is that we selected pairs on two catalogues and then tested many of the same observations. [The adversarial review](ADVERSARIAL.md) explains why we retain a **probable** sampling warning. Apply the list to schedule resolved, multi-longitude follow-up. For SMC 07689 specifically, observe through a predicted three-hour dip and the surrounding baseline on multiple dates when the long clock predicts no dip. Use image subtraction with local comparison stars and obtain velocities across both proposed short-cycle phases. A repeatable long modulation after subtracting the short one, or variability centred on a neighbour, would change the interpretation.

A methods and catalogue note in *Research Notes of the AAS* would be plausible after independent reduction and a check with resolved, differently timed data. A physical solution needs spectroscopy. No submission or contact is planned. This is a complementary archive study motivated by the Roman-field programme. No new Roman pixels enter the claim. OpenAI Codex implemented the analysis and prepared the text under human direction. Credit for the objects and published periods belongs to the survey teams. See [provenance and acknowledgements](REPRODUCE.md).
