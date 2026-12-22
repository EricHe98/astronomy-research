# J0952−3827 · Research record

**21 December 2026 · Probable eclipsing white dwarf pair.** The measurement is a train of dips. The proposed 12.7-minute orbit and the explanation of the timing drift are successively less secure.

## Flagship reanalysis · 22 December 2026

The review starts from [9e629be](https://github.com/EricHe98/astronomy-research/commit/9e629be0c962e887b341e744cb1c3dc2e50b86ee). Preserve the original prediction and all failures. Replay from an empty cache. Check the event times with fixed integer counts and compare the same four clock families using Gaia alone to estimate joint timing and profile uncertainty. Carry those fits forward without tuning to Chile. Compare multiple numerical integrations of the two detached models and test rotation, blends and light travel time.

**Before measuring image fluxes.** Seek every public DECam science exposure in this field, including gaps and catalog misses. Force the position regardless of brightness, compare field stars and neighbors, and keep a footprint and quality ledger. Use the original prediction and report both all usable epochs and epochs outside the catalog test. Omit one night at a time. The 23 catalog detections have already been seen. Remeasuring them checks extraction only. All review tests are retrospective unless explicitly identified as withheld.

**During the image replay.** In the first partial batch the 2023 April 14 r image (1194211) looked especially informative. The frozen prediction is 7.8% and the nearby steady model expects almost nothing. The source looked faint relative to another r image. Before completing the older r exposures, add a retrospective common-star comparison with calibration scatter measured on stars of similar brightness. Check color, aperture size, raw counts, sky and neighboring objects, then drop this exposure. Any additional leverage tied to this single night must be identified as such.

The image audit is in progress. Of 106 matching public raw and calibrated exposure numbers, 74 miss the target by the detector metadata test. This includes 66 pointings near the field in February and March 2023. The remaining 32 require individual WCS and image checks. We are testing apertures on both [pipeline-calibrated exposures](https://noirlab.edu/science/sites/default/files/media/archives/documents/scidoc1927.pdf) and raw counts corrected for amplifier overscan. The headline still uses the original catalog sample. No partial image result enters its score.

## Search and calibration

The initial question was whether sparse visits hide rapid eclipses. A twenty-second dip can change several consecutive Gaia readings and barely affect a visit average. The dangerous alternative is a detector pattern repeating every time Gaia scans a star. The test that would change the interpretation was a forecast of losses on a different telescope.

The [source list](sources.csv) fixes this southern extension of the search. We selected Gaia DR4 variability classifications of white dwarfs south of −30°, G from 13 to 20.75, excluding previous cohorts, reserves, pilot and follow-up targets. The 96 feasibility positions remain in the denominator. This is a selected sample with gaps, unsuited to an occurrence estimate. We developed the morphology cuts on earlier data and examined trigger counts before attempting to link cycles. This was exploratory. Benchmark identities and morphologies were known by the timing stage. No published period was supplied to the solver.

| Step | Result |
|---|---|
| Require ≥15 visits with ≥5 valid focal-plane detectors | 3,177 / 3,179 stars |
| Repeated sharp losses with the bit for exclusion from the mean restored | 271 stars, versus 427 for brightenings. With original flags 93 versus 33. |
| Opposite edges on different days with coverage in 2016 or later | 144 stars, 457 candidate events |
| Repeated losses in the central image samples more than one day apart | 31 stars |
| At least eight image-supported events | One star. J0952 has 14 of 16 proposed events supported, in 13 day groups. |

The first screen compares contiguous segments and fits steps, ramps and resolved minima. At the repetition stage the strongest edge must score ≥4, with another day's loss ≥3.5 and either a second edge ≥3 or another loss ≥5. These are ranking cuts. We reject spikes and compare the darkest adjacent pair on detectors AF2–9 with the strongest central five-sample sum after subtracting the lower outer background. Require ≥10% calibrated loss, ≥6% core loss and the latter at least half the former. This guards against flux-extraction mistakes. It uses the same photons.

The separate panel has eight benchmark binaries and 226 comparison stars. Six binaries and 17 comparisons showed repeated edges. Seven objects retained repeated image losses, six known binaries and one comparison. **Zero of 226 comparisons reached eight events.** No assumption that every comparison is constant is needed to count these triggers. The accepted benchmark, J0722−1839, had 15 supported events, 14 aligned. The misses were J1539+5027 (2), J2243+5242 (6), J0651+2844 (3), J1749+0924 (0), J1901+5309 (6), J0538+1953 (6) and J2029+1534 (0). These counts include zero for stars stopped by the repetition cut. Recovery of one well-sampled period is a limited calibration.

Independent signal generation used opaque disks with random inclination conditional on eclipse, two temperatures, beaming, ellipsoidal variation, orbital evolution and finite integration. We added signals to 168 comparison series in each period band, retaining actual cadence and noise. These trials start after reduction and cannot test signal-dependent flags or image cuts. A correct clock is within one accumulated cycle of the injected orbital frequency or its second harmonic across the anchor baseline.

| Orbital minutes | Repeated edges / 168 | Correct / ≥8 visits | Correct / ≥8 distinct days |
|---|---:|---:|---:|
| 5–10 | 96 | 47/55 | 44/51 |
| 10–20 | 94 | 29/30 | 25/26 |
| 20–40 | 77 | 12/13 | 11/11 |
| 40–60 | 55 | 1/1 | 1/1 |

The original timing calibration used 89 systems with at least eight distinct days. We replayed the broader eight-visit rule as well, adding ten systems. Only 89 of all 672 draws recovered a clock under that broader rule. Longer periods and shallow eclipses are readily missed.

## Cycle counts and timing

We fit each event on its own, allowing a center outside the sampled segment. We chose up to two disjoint triples of well-timed events far apart in time. For each triple we enumerated integer cycles between its endpoints and checked the middle event. The approach follows the integer-count problem described by [Freire & Ridolfi](https://arxiv.org/abs/1802.07211). We used a separate solver for eclipses. Constant intervals spanned 120–10,800 s, changing intervals 210–3,600 s. The latter allowed shortening up to the radiation scale for a 1.25 solar mass chirp mass, with timing tolerance and a small expanding branch.

We retained up to 2,800 proposals per band and family, then up to 100 per band, family and triple after timing refinement. The 2,339 distinct proposals were ranked against **all** usable fluxes. The top gain was 665.66, the next 262.28. The winner also predicts three significant losses outside the seeds. We shifted whole observing groups separated by gaps over one day by independent offsets up to half a day, retaining internal cadence and rerunning the clock search. **None of 128 randomized searches reached the observed score.** The strongest reached 335.15. The plus-one resolution is 1/129. This conditions on the selected morphology and does not assign a false-alarm probability to the entire project.

We used [Gaia per-detector times](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry_ccd.html), converted TCB to TDB and normalized each detector to its median. Errors include the larger of quoted and empirical adjacent-difference noise, 2.1% in quadrature, a within-visit floor and a factor 1.6 on AF1. Ten readings were restored solely for the mean-exclusion flag. The robust cost sums 5 log(1 + residual²/4) for standardized residuals. Nine-point quadrature integrates the profiles. We resampled groups split by five-day gaps and half-years. For each predicted time we combine the largest shape displacement and the largest timing standard error in quadrature.

The 500 best seeds (201 steady and 299 changing) and explicit aliases from half through ten times the interval were refit. One equivalent solution uses half the interval with a fitted depth of only 1.8% on alternate events. Finite quotas and local optimizations can miss aliases. The figure shows four-second bins with the larger of formal and group-deletion errors. Individual centers use a fixed shape over a ±55 s window with 16th–84th percentile limits and a 1 s allowance. No center reached a window edge. Cycle counts are assigned by the fitted clock.

## Reserved observations

The timing solution was chosen in a local research record before inspecting the comparison fluxes. The preselected fifth follow-up used Gaia's separate detectors, NSC DR2, Australian SkyMapper and the four mapped 200 s TESS views. Exposure counts and coverage were known. The test required a positive response of at least three errors, improvement over a constant and persistence outside any single visit. The period, drift, phase, depth and width remained fixed. A separate scale measures agreement. Parameter and shape errors broaden the pulse while preserving its area, about 7.1 s of missing light per dip. No public preregistration is claimed.

**DECam.** At NSC 159187_9925 all 23 detections have zero flags and lie within 0.12″ of the Gaia position. Two additional frames containing comparison stars in the wider field have no catalogued star within 42″ of this position. They supply no upper limit. The original test used catalog fluxes only. UTC exposure starts agree with the date strings within 0.07 ms. We added half the 52–90 s exposures and applied the Cerro Tololo light-time correction. In each frame we subtracted the median offset of 37–215 field stars after six iterations, adding the larger of 0.01 mag or 1.4826 times their median absolute residual in quadrature.

We fitted log losses relative to each filter's weighted average. For centered prediction x and observed loss y, fixed gain is the weighted sum of 2xy − x². A fitted slope gives the scale. We took the larger of the scatter-adjusted formal error and the night jackknife. Panel D converts to fractional losses relative to the geometric mean. Its bars show individual errors before centering. The second aperture gives 0.952 ± 0.188. The other two apertures and automatic photometry also give positive results. All four extractions share images. Only one exposure has a predicted loss exceeding 10%. Dropping the 15-exposure night gives **0.795 ± 0.319**. Allowing separate levels each night and filter gives 0.902 ± 0.143.

A common random phase per night across filters matched or exceeded the fixed gain 43 times in 32,768 trials. Among 210 nearby stars with at least 12 exposures and predicted sensitivity ≥3, the largest standardized slope was 2.20 and none matched the fixed gain. Nearby stars share calibration. Neither count measures survey-wide significance. The Chilean images overlap Gaia in calendar time, so they test the telescope and the forecast much better than a long extrapolation.

**Gaia reserve.** The sky-mapper detector alone gives a fixed gain of 36.09, exceeded by 0/8,191 group shifts. Without the 14 discovery visits its scale is 1.00 ± 0.19. The planned joint test with 114 blue and 109 red readings fails, with gain −0.87 and 72/8,191 shifts at least as good. A blue outlier in visit 100 has flag 3712. Dropping six flagged readings after inspection yields 0.98 ± 0.16 overall but just 0.53 ± 0.59 for color alone. The joint failure stands. Gaia shares observing conditions across detectors.

**Other telescopes.** Three of seven Australian SkyMapper measurements at 1099563616 pass the cuts. They miss the dips. The all-flags fit is unstable. No Rubin Fink match within 5″ or useful phase-resolved spectrum was identified. A single 109 s GALEX visit cannot test repetition. Infrared survey imaging was not used for timing.

TESS used flight response functions with a sky plane, detrending data and prediction with the same daily quadratic, and spacecraft positions checked against the supplied time corrections. Of 42,159 quality-selected frames, 42,110 survived. A 200 s integration dilutes the expected loss to at most about 3.6%. Taking the largest error from measurement noise and deleting days, weeks or sectors gives 1.59 ± 1.79 electrons/s. Without timing blur the result is 1.31 ± 1.59. An expected rate of order 1.2 is illustrative. The signal cannot distinguish this position from neighbors at 10.82″, 15.02″ and 26.65″.

| Sector | Frames used | Electrons/s |
|---|---:|---:|
| 62 | 10,810 | −2.46 ± 4.57 |
| 63 | 10,938 | 1.01 ± 2.82 |
| 89 | 11,998 | 5.77 ± 3.59 |
| 99 | 8,364 | 1.85 ± 3.60 |

## The strongest objection

Could a search through so many cycle counts have found an accidental match to a detector pattern, then won the ground test on one favorable night? The shuffled searches are too few to establish a rare-event probability. The strongest answer is that the unadjusted prediction works on another instrument and remains positive outside the best night. The remaining eight exposures alone give only 2.49 standard errors. A steady local alternative can also put many of the Chilean exposures in the right place. This is strong evidence for timed dips and substantially weaker evidence for their cause.

| Gaia-trained explanation | Gaia cost ↓ | DECam fixed gain ↑ | Nominal weight | Skeptical weight |
|---|---:|---:|---:|---:|
| Changing interval | 881.7 | 55.75 | 83.3% | 15.0% |
| Nearby steady interval | 1160.5 | 53.39 | 15.4% | 35.6% |
| Other cycle family | 1051.0 | 44.05 | 0.10% | 8.4% |
| Best steady model on Gaia | 1124.1 | 0.26 | <0.01% | <0.01% |
| Sinusoidal pulsation | 1214.8 | 22.04 | <0.01% | 0.06% |
| Three harmonics | 1131.9 | 47.40 | 0.51% | 17.6% |
| Six harmonics | 1007.5 | 46.91 | 0.40% | 15.8% |
| Detector pattern | 1236.5 | 0 | <0.01% | <0.01% |
| Unresolved eclipsing blend | Same as changing | 55.75 | 0.33% | 7.5% |

These are stress tests chosen after validation. We give smooth rotation or pulsation the fitted drift and free harmonic phases. An arbitrary narrow magnetic pulse remains possible. An unresolved eclipsing source gets exactly the same signal as the target. It must supply at least about 40% of the total light even if it disappears entirely. A background ordinary stellar pair would also need an implausibly short orbit or multiple occulting structures. The Gaia classifier frequency gives a cost of 1204.4 and gain −15.97 and is recorded separately.

Only DECam enters these forecast weights. In row order, nominal prior percentages are 25, 15, 10, 10, 10, 10, 10, 9.9, 0.1. Skeptical percentages are 2, 8, 15, 15, 15, 15, 15, 14, 1 with errors multiplied by 1.5. We multiply by exp(gain / twice the variance multiplier) and normalize. This compares point forecasts with assumed errors and priors. It does not marginalize all clocks or measure population odds. Only the primary forecast includes the full timing spread.

### Four clocks on equal terms

The preceding table records the original test. Its 53.39 score for the nearby steady clock came from a fit at the optimizer’s period boundary (381.858786 s). Allowing a wider range improves its Gaia cost from 1160.5 to 1144.4 at 381.858722 s. We refit each family on Gaia using separate odd and even depths, a baseline, a width, an epoch and a spacing, with a free derivative only for changing models. We integrated Gaussian and raised-cosine profiles analytically over the exposures.

For each shape we drew the whole parameter vector from each of three normal approximations. The covariance came from the fit curvature, deleting observing groups, or deleting half-years. We kept 2,048 draws per cell with physical depths and permitted widths. Rejection ranged from zero to 24%, principally because one steady rival has a weak secondary. This is an equal-weight sensitivity mixture of 12,288 predictions per family. The draws preserve correlations across all dates. They cannot measure the chance of an unsearched cycle count.

For each draw we computed the original within-filter DECam gain. The score below is twice the log of the mean of exp(gain/2). This averages **likelihoods**. Using the mean predicted flux instead gives 55.90 and 48.54 for the first two models. The first set of weights uses equal prior odds. The stress test starts at 2%, 33%, 32% and 33% in row order and multiplies flux errors by 1.5. These retrospective comparisons condition on the four clocks. They cannot establish decay.

| Gaia fit, interval in seconds | All 23 | Eight outside 2018 | Equal priors | Skeptical |
|---|---:|---:|---:|---:|
| Changing 381.858977 | 55.68 | 8.73 | 89.57% | 16.96% |
| Steady 381.858722 | 51.34 | 7.80 | 10.19% | 64.22% |
| Changing 1145.576925 | 43.87 | 0.00 | 0.24% | 18.82% |
| Steady 1154.087817 | 0.18 | 0.00 | <0.01% | <0.01% |

The 14-center check uses the assigned cycle number divided by 100,000 as its coordinate. With center limits lo and hi, inverse-variance weights are 1 / [1 + ((hi − lo)/2)²] in inverse seconds squared. Both fits include a free epoch and slope. Twice the quadratic coefficient divided by 10¹⁰ times the reference interval gives the derivative. Sort by physical time before splitting on gaps over a day. Transit indices wrap. The near equality with the flux result is an internal check only.

### How well do alternatives work?

**A rotating magnetic white dwarf.** A dark patch rotating across a sphere ordinarily gives broad variations. For isotropic intensity between zero and Imax, the maximum change in projected flux through angle θ is πR² Imax sin(θ/2) at unit distance. Integrate the positive difference of the two visible projected hemispheres to obtain this bound. Averaging exposures preserves it. At a normal brightness half the maximum possible, the largest expected contrast across our selected 13–21 s lags is 0.321 for a 382 s spin. Seventeen pairs selected by predicted phase in 16 groups give **0.375 ± 0.032**. The difference is modest and selected on the same data. A V-shaped pulse at the limiting recovery rate costs 897, versus 882 for the Gaussian. At one-quarter maximum brightness it costs 887. The V is a limiting profile, not a physical spot fit. Strong beaming or a magnetically powered spot remains viable. Polarimetry and fast spectra matter.

**Two unresolved sources.** If one source fades by fraction L of the total light, the image center should move away from it by L/(1−L) times its offset from the original center. We measured [Gaia AF2–9 windows](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_image.html) along the scan with Gaussian templates of 38, 50 and 65 milliarcseconds (mas), a local background and free amplitude. We projected that displacement along each scan, removed a separate level or linear trend per visit, and deleted five-day groups for errors.

Of 957 windows, 34 lacked usable coordinates. An initial fit with the other 923 put 47 centers at the search boundary for the 50 mas template. Within eight visits the supplied coordinates moved by over 500 mas between detectors. Keeping them gave offsets of (+27 ± 32, +48 ± 53) mas east and north with visit levels. Excluding those visits **after inspection** left 862 windows, 45 with expected losses above 20%. The result became (−2.5 ± 3.9, −2.9 ± 3.2) mas. Allowing a linear trend gave (+8.1 ± 4.4, −2.4 ± 4.9) mas. A synthetic 60 mas equal-light blend returned offsets near the expected 30 mas in either direction. That tests the extraction. The sensitivity to coordinate cuts and visit motion prevents a secure exclusion of close blends.

**Light travel time.** On the fixed cycles, remove the same best-fitting epoch and slope from each trial. The frozen curvature gives 1.47 s weighted RMS. A circular outer orbit with a 0.1 solar mass third body at 14.3 AU, seen edge-on near maximum acceleration, can contribute half the curvature with 1.46 s RMS. Even an extreme model assigning it all the drift at 10.1 AU gives 1.50 s. The latter neglects intrinsic decay and is a timing counterexample only. A longer baseline, velocities and independent masses are needed.

### Can the two periods be separated physically?

A separate calculation compares circular, detached white dwarfs. The short-period hypothesis must account for a missing secondary eclipse halfway between dips. The long-period hypothesis must reproduce both depths. Each has two masses uniform from 0.13 to 1.2 solar masses, [cold radii](https://academic.oup.com/mnras/article/478/1/899/4992343) enlarged by up to 22% or 65% below 0.35 solar masses, a uniform light ratio expressed as a fraction and a uniform impact parameter conditional on eclipse. Reject Roche overflow. Integrate uniform disks over each exposure, round folded offsets to 0.5 s, fit a constant level, add 3.5% noise and inflate each visit variance by 1 + 0.08(n − 1).

Shape alone gives nearly equal log evidences relative to a constant. For a circular binary the radiation prediction is dP/dt = −(96/5)(2π)⁸ᐟ³ [G Mchirp / (c³ P)]⁵ᐟ³. We allow 10% extra dispersion as an illustrative [tidal uncertainty](https://arxiv.org/abs/2011.04722). A second branch adds a Gaussian line-of-sight acceleration of width 6 × 10⁻⁶ m/s². Nominal period odds are equal with 10% prior on extra acceleration. The skeptical test gives the longer orbit only 1%, allows acceleration half the time and doubles the shape variance. The [two numerical integrations](evidence.json) use 131,072 and 262,144 draws per period before detachment cuts. Some disfavored cells have only a few effective samples. The weight ranges in the report are sensitivity checks. Pulse shape and timing come from the same Gaia measurements. **Do not multiply these weights by the forecast weights.**

**Convergence.** In the two original runs the isolated 6.36-minute case had effective sample sizes of only 4.1 and 1.9. We integrated the uniform light fraction analytically using the quadratic flux likelihood and a truncated normal integral. Four independent scrambled Sobol designs each used 524,288 proposals per period and five exposure nodes. For the shorter orbit half the proposals concentrate one mass in 0.13–0.21 and the other in 0.23–0.68 solar masses, swapping labels at random. Inverse mixture-density weights restore the original prior before conditioning on detachment. The minimum effective sample size rose to 80, with a 0.13 range in natural log evidence in that difficult cell. The longer-period weights span 99.940–99.942% nominally and 65.53–65.67% under skeptical assumptions. No numerical precision compensates for the assumed radius, light, acceleration or tidal distributions.

A third star could mimic all of the apparent drift with an acceleration of 5.81 × 10⁻⁶ m/s². For an edge-on circular outer orbit observed near maximum acceleration and a one-solar-mass inner pair, 0.1 solar masses at 10 AU gives a 31-year orbit. Its light-travel delay differs from a parabola by only 1.9 s at ±2.75 years. A solar mass at 32 AU gives about 128 years and 0.11 s. Rapid multicolor imaging, velocities and a later timing baseline are the decisive missing tests. A follow-up study with those data could suit *Monthly Notices of the Royal Astronomical Society*.

## Prior work check

On 21 December 2026 we searched by Gaia ID, 09:52:54.26 −38:27:06.6, decimal coordinates, J095254.26−382706, J0952−3827, the two possible periods and their aliases. The existing white dwarf identification and variable classification are credited in the [comparison table](README.md#prior-work-and-identification).

- No match was found in the [Munday close double white dwarf compilation](https://github.com/JamesMunday98/CloseDWDbinaries/tree/71f9ad1bd5e0e8d8bd02a218c018d0665a87545b), the [ultracompact compilation](https://zenodo.org/records/18842123), [ZTF eclipsing white dwarfs](https://janvanroestel.github.io/eclipsingWD-explorer/), [Lin et al.](https://zenodo.org/records/21980866), [Ren et al.](https://arxiv.org/abs/2302.02802), [Steen et al.](https://arxiv.org/abs/2404.02201), [Jestin et al.](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/A+A/712/A243) or VSX through VizieR within 10″.
- We checked the scope of the [new Gaia search](https://arxiv.org/abs/2612.20959), [nine ZTF accretors](https://arxiv.org/abs/2610.40015) and [unreviewed Skydex work](https://skydex.org/white-dwarf-periodic-candidates-gaia-dr4-ztf-tess). The absence of a searchable report cannot exclude an unpublished lead or an object buried in an unindexed table. SIMBAD, the direct VSX endpoint and the Gaia variability summary query did not return usable results in this check. Repeat the cross-identifications before claiming priority.
- On 22 December we retrieved the Gaia DR4 region 9123 Parquet files directly from the [ESA bulk archive](https://cdn.gea.esac.esa.int/?prefix=Gaia/gdr4/Variability/). VariSummary, VariClassifierResult and VariClassifierFeature contain this source. Its 122 selected G visits span 1,995.42 days, with a 0.323 mag range. No ID matched in VariEclipsingBinary, VariShortTimescale or VariRotationModulation. The direct [VSX query](https://vsx.aavso.org/index.php?view=api.list&ra=148.226079&dec=-38.451840&radius=0.002778&format=json) and the VizieR Harvard mirror returned no match within 10″. The same direct request recovered Algol at its known location. We repeated the literature search by source number, sexagesimal and decimal position and period. We found no earlier report of this timing solution.
- [CDS reports a SIMBAD outage](https://simbad.cds.unistra.fr/). Strasbourg was unavailable, Harvard returned gateway errors and South Africa timed out. These are missing checks. Repeat a cone and identifier search and check unindexed tables before claiming novelty.
