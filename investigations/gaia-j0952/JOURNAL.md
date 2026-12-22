# J0952−3827 · Research record

**21 December 2026 · Probable eclipsing white dwarf pair.** The measurement is a train of dips. The proposed 12.7-minute orbit and the explanation of the timing drift are successively less secure.

## Flagship reanalysis · 22 December 2026

The review starts from [9e629be](https://github.com/EricHe98/astronomy-research/commit/9e629be0c962e887b341e744cb1c3dc2e50b86ee). Preserve the original prediction and all failures. Replay from an empty cache. Check the event times with fixed integer counts and compare the same four clock families using Gaia alone to estimate joint timing and profile uncertainty. Carry those fits forward without tuning to Chile. Compare multiple numerical integrations of the two detached models and test rotation, blends and light travel time.

**Before measuring image fluxes.** Seek every public DECam science exposure in this field, including gaps and catalog misses. Force the position regardless of brightness, compare field stars and neighbors, and keep a footprint and quality ledger. Use the original prediction and report both all usable epochs and epochs outside the catalog test. Omit one night at a time. The 23 catalog detections have already been seen. Remeasuring them checks extraction only. All review tests are retrospective unless explicitly identified as withheld.

**During the image replay.** In the first partial batch the 2023 April 14 r image (1194211) looked especially informative. The frozen prediction is 7.8% and the nearby steady model expects almost nothing. The source looked faint relative to another r image. Before completing the older r exposures, add a retrospective common-star comparison with calibration scatter measured on stars of similar brightness. Check color, aperture size, raw counts, sky and neighboring objects, then drop this exposure. Any additional leverage tied to this single night must be identified as such.

## A prediction for the RApid Temporal Survey

**Recorded before extracting the target light curve.** We found the [RApid Temporal Survey](https://academic.oup.com/mnras/article/360/1/314/1061372) field B6 in ESO's raw archive. Hakala and collaborators, programme **084.D-0054(A)**, were looking for ultracompact binaries. [Barclay et al.](https://arxiv.org/abs/1101.2445) report the earlier 2003–08 runs. This field was observed on 24 March 2010 with the Wide Field Imager on the MPG/ESO 2.2 m telescope at La Silla. The initial ESO product search returned only infrared survey data and guide stars. The raw pointing search uncovered **80 unfiltered exposures**, plus a single longer exposure in each of U, B and V. Those three cannot test time variation within a band.

From pointing and time metadata alone we recorded the following numbers in a local research log before opening the images. Propagate the [unchanged Gaia fit](prediction.json) to the 29.917 s observations, with about 26 s timing uncertainty. It predicts more than 8% loss on frames **1, 5, 38, 42, 46, 50, 54, 58, 62, 66**. The nearby steady family favors **24, 28, 32, 36**. With 5% errors on individual frames the blurred fixed pattern should be worth about 5.8 standard errors before fitting a trend. At 10% that drops to 2.9. Sampling nearly four times per dip could mimic a repeating change in the instrument.

**Decision rule.** Require a positive scale at least three errors above zero and fewer than 1% of at least 100 comparison stars scoring as high. Use the largest of propagated errors, residual inflation, deleting adjacent time blocks and the observed scatter of the control scales. Test synthetic eclipses with different geometry and timing on controls. Neither a fitted shift nor the strongest of the alternate apertures can rescue a failed fixed test. Treat the comparison of clock families separately. The whole run is one night with one clock and one passband.

We then used the first images to locate chip 8 and choose a procedure on field stars. The pilot using the first 30 raw frames, with the target withheld, gave one three-error excursion among 193 similarly faint stars. The primary extraction uses overscan, ten biases, five sky flats and apertures of 1.75 times the field half-light radius, limited to 4.5–9 pixels. Keep exposures with ≥25 reference stars, throughput above 30% of typical, relative reference scatter below 8%, registration RMS below 0.55 pixel and half-light radius below 5 pixels. Keep faint and negative target measurements. Compare a constant plus linear trend against the same baseline with the unshifted fractional loss. Delete 960 s blocks, about 2½ dips each. The code for controls skips the target aperture. This sequence documents our choices. There was no public preregistration.

## What La Silla settles

**The fixed test passed.** [The procedure at 56db5a3](https://github.com/EricHe98/astronomy-research/commit/56db5a31cee915d49a0f2c4d1fef37cf1b8e942f) first ran without the target. The complete 80 exposures from 03:07 to 05:11 UTC passed the field cuts. Signal scale **1.418 ± 0.363** against the timing-blurred forecast, 3.90 adopted errors. None of the 193 field stars scored as high. The rank resolution with one added to numerator and denominator is **1/194**. This is a test at one selected position. Membership in the same field and the color mismatch limit any false-alarm interpretation.

By brightness rank the eight faintest measurements were frames 50, 46, 54, 62, 1, 58, 42 and 66. All were in the ten marked windows. Seven fell below 90% of the median. The other two marked frames gave 100% and 101%. The ten averaged 87.4% against 100.9% for the remaining 70. We chose this description after inspecting the fluxes. Time clustering and unequal noise make an independent-draw rank calculation inappropriate.

**Extraction.** Based on observations collected at the European Southern Observatory under ESO programme 084.D-0054(A). We used the [ESO raw archive](https://archive.eso.org/tap_obs/examples/), including the five White evening twilight flats, ten following morning bias images and five dome flats. On each science frame match binned peaks on chip 8 (CCD 54) to Gaia DR4 positions propagated by proper motion to 2010.225. Use zero motion where missing. Fit a quadratic map from local sky coordinates to detector pixels, refining on bright stars beyond 30″. The 206–209 retained stars per exposure gave centroid RMS 0.18–0.26 pixel. No target recentering. Subtract smoothed row overscan and median bias, divide by the median normalized sky flat, estimate background and scatter at 13–21 pixels and integrate a tapered circular aperture. Subtracting a local sky also allows a check directly on the uncorrected images.

Divide by the median response of isolated 15.5–18.5 mag references relative to their own typical counts. Use the full fractional scatter or 0.8%, whichever is larger, plus sky, background-estimation and source noise in quadrature. We adopted 1.5 electrons per count to allow more source noise than the [handbook](https://www.eso.org/sci/facilities/lasilla/instruments/wfi/doc/2P2-MAN-ESO-90100-0001.pdf#page=37) value of 1.9. No target aperture touched a flagged pixel under our flat and saturation test. Take DATE-OBS as UTC start, add half EXPTIME, check MJD-OBS to 0.01 s, and correct at the header observatory position. The handbook's approximate 0.034 s shutter duration offset is negligible here. Those checks do not independently establish absolute UTC.

| Uncertainty or challenge | Result for the unshifted test |
|---|---|
| Propagated scale error, then inflated by residuals | 0.097, then 0.129 |
| Scale scatter across the 193 comparison stars | 0.097. Largest standardized response 2.08 |
| Delete each of eight consecutive time blocks | 1.09–1.52. Jackknife error **0.363**, adopted |
| Fixed and smaller apertures, dome flats and uncorrected data | 1.41–1.47, all pass. Same photons |
| Add seeing, airmass, throughput or a quadratic trend separately | 1.41–1.42. Equal weights give 1.32 |
| Twelve other positions within 30″ and nine sky apertures | Largest neighbor response 0.243 ± 0.089 in target units at NSC 159187_9969, 20.9″ away. No sky response above 1.38 errors. Close blends remain possible |
| Three fitted offsets for successive frames modulo four | Gain 88.25. The fixed pattern adds 132.33 more after these offsets. A four-exposure repetition alone fits poorly |

**Controls and selection.** Use every isolated star with G 19.5–20.5 more than 30″ away, nearest Gaia neighbor beyond 6″ and positive typical counts within a factor of two of the pool median. No variability clipping. All 193 have redder BP−RP than J0952. Their errors can miss color-dependent refraction and extinction. Add occultations of two uniform disks to the observed control light curves, integrating 61 samples per exposure. Draw closest approach 0.16–0.54 of the summed radii, speed 0.043–0.063 summed radii/s and alternating flux shares 0.42–0.58. The gate recovered 145/193 at zero lag, 55/193 for normally scattered lags with 25.6 s width and 18/193 for uniformly random phases. The latter contain genuine added dips. They measure phase tolerance, not a false-positive rate. These injections cannot reproduce detector defects.

### The spacing changes

The 25.6 s uncertainty moves **the whole train** of dips. Averaging possible times makes the predicted dips broader and shallower than one realization. After the fixed test we fitted a single lag and depth scale to the sharp exposure-integrated template. The peak was **1.5 s early**, with a formal one-unit fit range of −2.25 to −0.75 s on a 0.25 s grid. The two halves peaked at −2.75 and −1.5 s. The block jackknife gave 1.67 s and the alternative reductions peaked at −2.0 to −1.25 s. The sharp depth scale was 0.986 ± 0.141, versus 1.018 at zero lag. Separate odd and even scales differed by 0.088 ± 0.106 and improved the fit by only 0.68. This still leaves one eclipse per short orbit viable.

Compare **all 80** fractional fluxes with each Gaia family. Project out an identical weighted constant and linear trend from the data and from every prediction. Integrate the Gaussian likelihood ratio against the truncated Gaia parameter distributions, preserving timing, width and depth correlations and sharing a single realization across the night. The entries are twice the natural log of the predictive likelihood ratio against the trend alone. Higher is better. Noise independence here is an approximation. Do not turn these scores into discovery odds.

| Timing family | Reference | Double all errors | 15 s common clock uncertainty and 1.5× errors |
|---|---:|---:|---:|
| Changing, 381.86 s | 293.85 | 70.75 | 127.08 |
| Steady, nearby | 258.73 | 38.89 | 98.88 |
| Changing, 1,146 s | 84.09 | 18.28 | 34.88 |
| Steady, 1,154 s | −28.14 | −11.68 | −15.92 |

At the representative La Silla minimum the two central nearby steady forecasts place a dip **153–154 s earlier**. Their score comes from the tails of their uncertainty distributions. The first integration with 32,768 widened samples had only 2.4 effective draws for that family. We replaced it with balanced importance sampling for every family. Use six proposals per shape, covariance and clock-error case, including the original Gaussian, one widened along arrival time and four proposals near regions of high likelihood. A separate pilot locates those regions. Divide by the full mixture density to preserve the Gaia distribution. The La Silla fluxes determine where to spend samples, never the input ephemeris. Keep equal weights for the two shapes and three covariance estimates. With 4,096 scrambled Sobol points per proposal, all ten scenarios have over 1,450 effective draws per family and 311 per component, by the weight diagnostic. Doubling from 2,048 with another scramble changed the family scores by at most 0.045. A missed mode or incorrect covariance remains possible. See the full table for response multipliers 0.8 and 1.2.

### Counting every steady alternative

For a steady spacing between 120 and 10,800 s we can do better than the discovery solver’s finite shortlist. Use only the 14 separately timed Gaia centers. For each possible whole number of intervals between endpoints, interpolate between the two measured dates. If every timing error is at most ε, an interior event lies within 2ε of its interpolated time. At most one integer fits when the trial spacing exceeds 4ε. Intersect the allowed period ranges from **every pair** of centers. This is sufficient because the intervals of allowed zero points must then have a common intersection. No published cycle numbers enter this test.

- **Zero of 1,289,953** endpoint counts fit within 15 s at every center. Individual typical timing errors are 1.4–2.8 s before the 1 s allowance. At 10 s, dropping any one event still gave no fit. A mock 381.859 s train recovered its allowed integer subdivisions too.
- The assumptions matter. Allow 20 or 25 s per Gaia event and **6 or 96** counts survive. At 25 s, including just the two faintest La Silla midpoints leaves 38. Including all seven below 90% leaves **eight** between 123.82 and 127.93 s. This last comparison assumes those frames each contain a dip within 25 s of midpoint. We chose that challenge after inspecting the data.
- Give each of the eight a fresh phase, depth and three possible Gaussian widths on the 2010 data alone. Their best improvement was 186.23 against 300.29 for the sharp Gaia template with one lag and depth fit. Within each tiny surviving period range, endpoint-to-endpoint phase drift across this night changes by less than 0.001 s. The comparison is descriptive. A nonuniform double eclipse, a switch of source or a misidentified event could violate the regular-grid hypothesis.

**Physical limit.** Use the 2010 train as one time, BJD TDB 2455279.679134 at relative count −570363. Give it a 2 s extraction allowance plus an assumed 5 s absolute clock error in quadrature. Over 9.30 years with the 14 Gaia centers the quadratic fit gives −7.41 × 10⁻¹² s/s with 1.47 s weighted RMS. Adding or subtracting one whole count for 2010 increases that to 18.41 or 17.94 s. Clock allowances of 1–15 s give −7.43 to −7.37 × 10⁻¹². This conditional fit leaves the published prediction unchanged.

The 2010 point challenges some specific outer orbits. For the circular, edge-on examples below, fitting only epoch and slope leaves 7.06 s RMS if a 0.1 solar mass object at 10.1 AU supplies all the drift. But a half-solar-mass companion at 32 AU supplying half the drift gives **1.51 s** against **1.48 s** for the frozen curvature. These examples assume maximum acceleration near the reference date. The observations strongly favor changing arrival intervals. Gravitational radiation remains **suggestive** as the cause.

## What the images add

**One exposure carries most of the new evidence.** On 14 April 2023 the star was faint when the original clock predicted a dip and a nearly identical steady clock predicted none. But a third clock also predicted a dip. The star was fainter than all three expected. Both the choice of error budget and this single measurement change the ranking.

**Coverage.** The [NOIRLab archive](https://astroarchive.noirlab.edu/) gave 106 matching raw and calibrated DECam exposure numbers in our public search. In 74 cases all 61 detector rectangles missed the star. This includes 66 pointings in February and March 2023 and exposures 652681 and 864340 where NSC listed other stars nearby. Those two catalog absences carry no brightness information. All remaining 32 fell on active detectors, at least 144 pixels inside an edge. Raw and calibrated UTC starts and exposure lengths agreed. We used the same midpoint and barycentric corrections as for the original prediction, integrating each model over the 40–90 s shutter intervals.

**Photometry.** In each [calibrated exposure](https://noirlab.edu/science/sites/default/files/media/archives/documents/scidoc1927.pdf), apply a common shift from field stars to the sky coordinates. The target motion is about 0.01″ over the sequence. Keep the aperture fixed on the predicted position even when the star is invisible. Use a radius 1.35 times the image full width at half maximum, limited to 4.5–9 pixels. Weight edge pixels linearly, subtract the median sky at 13–21 pixels and repeat at a fixed radius of six pixels. No quality mask flagged either source aperture. Two frames had flags in the sky ring, 15 pixels in 618252 and 43 in 1477041. The median includes them.

For the raw check, subtract the row median of each amplifier’s overscan excluding four columns at either end, apply header gains, order the two science regions by pixel coordinate and trim to the calibrated dimensions. Assuming A always came first failed on southern chips in the pilot. The final code reads DATASEC for both amplifiers. Raw counts have no master flat, and use the calibrated coordinates and seeing. Both reductions use the same photons and comparison catalog.

Use isolated NSC stars more than 30″ away with median magnitude 15.5–20 in the filter. Require ten or more unsaturated references above ten times the noise in both apertures. Scale by the median ratio to catalog flux, with one unit equal to magnitude 20. Include counting noise, sky and sky-estimation noise, and the full robust fractional dispersion of the standards with a 1% minimum. Do not reduce that dispersion by the square root of the star count.

**Failed and weak frames.** Frame 653664 had eight and six usable references on calibrated pixels and too few on raw pixels. Its calibrated flux of −2.04 ± 2.45 is retained for inspection only. Two weak 2017 i frames, 627154 and 627155, give 0.43 ± 0.14 and 0.08 ± 0.46. We kept both, including a negative raw flux for the latter. We also measured all 12 NSC positions within 30″ besides J0952. Only six give positive reference levels in every required filter for the calibrated variable-radius comparison. The largest positive standardized slope among them is 1.01. The nearest catalog entry is 10.46″ away. A neighbor 10.74″ away actually looks fainter in 2026 than in 2023, opposite to J0952. These measurements cannot separate an unresolved blend.

**Does the remeasurement agree?** Fit a brightness level per filter using the frozen fractional losses, then regress centered fractional losses on the prediction. Use the larger error from residuals or deleting nights, conditional on these reference levels. The last column estimates levels from the additional frames alone.

| Reduction and aperture | Original 23 | All 31 | Without May 2018 | Eight additional only |
|---|---:|---:|---:|---:|
| Calibrated, seeing-scaled | 0.946 ± 0.190 | 1.127 ± 0.228 | 1.248 ± 0.624 | 2.13 ± 20.74 |
| Calibrated, six pixels | 0.950 ± 0.250 | 1.131 ± 0.201 | 1.196 ± 0.555 | 2.09 ± 49.03 |
| Raw, seeing-scaled | 0.962 ± 0.211 | 1.046 ± 0.170 | 1.054 ± 0.540 | 1.52 ± 31.88 |
| Raw, six pixels | 0.981 ± 0.254 | 1.043 ± 0.171 | 0.972 ± 0.381 | 1.33 ± 29.83 |

The eight additional exposures span seven nights. The last column is unstable because deleting either useful red point leaves almost no leverage within a filter. A large fitted scale there does not demonstrate a deeper eclipse. The 23 original images overlap the catalog test completely.

**Can brightness measured in the original frames predict the eight extra ones?** For each Gaia draw use a flat prior on one flux level per filter. Integrate it out by Gaussian least squares on the 23 original exposures. Score the extra exposures jointly relative to constant light, carrying the shared uncertainty in each level. Equivalently, subtract the integrated log likelihood on the 23 from that on all 31, then subtract the same difference for constant light. Average the likelihood ratios with the original Gaia draw weights and take twice the log. This deliberately keeps the draw weights fixed. The scores below use the calibrated variable-radius aperture.

| Gaia interval | Usual errors | Add 5% per night | Add 5%, omit 2023 | 2023 expected loss |
|---|---:|---:|---:|---:|
| Changing 381.858977 s | 32.76 | 3.91 | 0.49 | 8.0% |
| Steady 381.858722 s | −5.70 | −1.02 | −0.40 | <0.01% |
| Changing 1145.577 s | 34.57 | 3.48 | −0.04 | 7.1% |
| Steady 1154.088 s | 26.15 | 1.40 | 0.00 | 2.1% |

**Why widen the errors?** In the 90 s red exposure 1194211, starting at 04:49:11.606 UTC, the star gave 0.709 ± 0.014. The changing short clock predicted 0.758 with a total predictive error of 0.016. That discrepancy is **3.02 standard errors even under the preferred fit**. The star was 15% fainter than on 1 May 2026 in the calibrated reduction and 11% fainter in the raw reduction. The 2023 image is the only additional high-precision measurement with a large predicted loss.

We repeated the red comparison with Gaia positions advanced to each date. We selected isolated sources within 0.45° with G of 16–20.8, BP−RP of −0.6 to 3.2 and no Gaia variability flag. A robust color slope on log count ratios after subtracting detector-pair medians used 7,181 comparison stars for 2023 versus 2026. Of those, 151 shared the target’s detector pair. The target ratio changed from 0.858 to 0.862 with color correction. Among 2,492 stars within half a magnitude, 12 had ratios as low. Only **three** comparison stars had BP−RP below 0.5. Their median residual ratio was 0.956. Against the nearly uneclipsed 2017 frame 623092 the target ratio was also 0.862, with 7 of 1,579 as low. The comparisons share the same 2023 image and were chosen after inspecting it. These counts are descriptive.

The brightness-matched scatter ranges from 1.8% to 3.7% and the small blue subset departs from unity by up to 4.4%. We therefore stress-tested an additional 5% of the median original flux per filter, fully correlated within each night and filter. This choice is retrospective. The 2023 discrepancy falls to 0.87 standard errors for the preferred clock and 2.03 for the nearby steady one. The two changing clocks trade places in the table. Dropping April 2023 leaves all four gains below one in the stress test. The image supports a real faint epoch, with **inconclusive** discrimination between changing intervals. With the extra calibration allowance, equal prior weights give the preferred clock 46% of the weight among these four models. Starting it at 2% and inflating the individual errors by 1.5 gives 4.4%. The raw seeing-scaled reduction gives 46% and 4.0%. The [evidence](evidence.json) includes all four extractions and deletions. Do not multiply these scores by the catalog evidence.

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

**Other telescopes.** Three of seven Australian SkyMapper measurements at 1099563616 pass the cuts. They miss the dips. The all-flags fit is unstable. The [Rubin Fink service](https://doc.lsst.fink-broker.org/services/api/conesearch/) returned no alert within 5″. A wider search on 22 December was empty even at 9′ and recovered the example object at 8.986275°, −42.709834°. This gives no useful constraint on fading. The [Gaia mean spectrum summary](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_xp_summary.html) lists 103 blue and 104 red transits with just two significant basis coefficients per band. These means cannot track line motion through an orbit. We found no useful phase-resolved spectrum. A single 109 s GALEX visit cannot test repetition. Infrared survey imaging was not used for timing.

TESS used flight response functions with a sky plane, detrending data and prediction with the same daily quadratic, and spacecraft positions checked against the supplied time corrections. Of 42,159 quality-selected frames, 42,110 survived. A 200 s integration dilutes the expected loss to at most about 3.6%. Taking the largest error from measurement noise and deleting days, weeks or sectors gives 1.59 ± 1.79 electrons/s. Without timing blur the result is 1.31 ± 1.59. An expected rate of order 1.2 is illustrative. The signal cannot distinguish this position from neighbors at 10.82″, 15.02″ and 26.65″.

| Sector | Frames used | Electrons/s |
|---|---:|---:|
| 62 | 10,810 | −2.46 ± 4.57 |
| 63 | 10,938 | 1.01 ± 2.82 |
| 89 | 11,998 | 5.77 ± 3.59 |
| 99 | 8,364 | 1.85 ± 3.60 |

## The strongest objection

Could an accidental match to a Gaia detector pattern win a ground test on one favorable night? The shuffled Gaia searches are too few to establish a rare-event probability. Removing the best DECam night leaves only 2.49 standard errors, and a nearby steady model fits many DECam points. The stronger answer now comes from a different telescope, a different decade and a different phase for that steady model. La Silla caught seven deep fades in the predicted set, in a run where nearly four exposures fit into one dip interval. The matching-frame and control-star tests above address that sampling risk. Another timed sequence on a different cadence remains valuable. The table below describes **only the original DECam test**.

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

Of 957 windows, 34 lacked usable coordinates. The Gaia source table gives RUWE 1.025 and zero percent multiple peaks, weak checks on unresolved sources. An initial fit with the other 923 put 47 centers at the search boundary for the 50 mas template. Within eight visits the supplied coordinates moved by over 500 mas between detectors. Keeping them gave offsets of (+27 ± 32, +48 ± 53) mas east and north with visit levels. Excluding those visits **after inspection** left 862 windows, 45 with expected losses above 20%. The result became (−2.5 ± 3.9, −2.9 ± 3.2) mas. Allowing a linear trend gave (+8.1 ± 4.4, −2.4 ± 4.9) mas. A synthetic 60 mas equal-light blend returned offsets near the expected 30 mas in either direction. That tests the extraction. The sensitivity to coordinate cuts and visit motion prevents a secure exclusion of close blends.

**Light travel time.** For Gaia alone on the fixed cycles, remove the same best-fitting epoch and slope from each trial. The frozen curvature gives 1.47 s weighted RMS. A circular outer orbit with a 0.1 solar mass third body at 14.3 AU, seen edge-on near maximum acceleration, can contribute half the curvature with 1.46 s RMS. Even an extreme model assigning it all the drift at 10.1 AU gives 1.50 s. The latter neglects intrinsic decay and is a timing counterexample only. See [the longer baseline](#what-la-silla-settles) for the updated test.

### Could infalling gas spin up a magnetic white dwarf?

**There are zero detected photons in the X-ray apertures at J0952.** This tests one way to speed up a spinning star. It does not measure the orbit. The [first eROSITA survey](https://heasarc.gsfc.nasa.gov/docs/srg/erosita/archive/) crossed this position six times over about 20 hours on 30–31 May 2020, within the Gaia baseline. These are brief scans, not continuous coverage. We could not reach the [deeper three-survey service](https://erosita.mpe.mpg.de/dr2/AllSkySurveyData_dr2/UpperLimitServer_dr2/).

| eRASS1 at the fixed sky position | 0.2–2.3 keV | 2.3–5.0 keV |
|---|---:|---:|
| Effective exposure | 111.35 s | 83.29 s |
| Counts at J0952 / expected sky | 0 / 0.52 | 0 / 0.33 |
| Counts in eight nearby apertures combined / expected sky | 4 / 4.16 | 5 / 2.62 |
| Counts at EX Hya, a known magnetic accretor / expected sky | 5,423 / 1.03 | 305 / 0.48 |
| Flux limit reaching us, erg cm⁻² s⁻¹ | 7.40 × 10⁻¹⁴ | 9.28 × 10⁻¹³ |
| Isotropic equivalent at 768 pc, erg/s | 5.23 × 10³⁰ | 6.55 × 10³¹ |

**A real warning.** The soft-band position is flagged. [1eRASS J095256.5−382802](https://heasarc.gsfc.nasa.gov/W3Browse/erosita/erass1main.html) is 61.7″ away with quoted positional error 5.1″. This is the only catalog source within 2′ in either band. Including catalog sources increases the expected soft background from 0.52 to 0.67. We checked the images. Neither band has an occupied pixel center within 40″. The nearest ones are 45.7″ and 47.7″ away. Within 40″ the exposure varies from 110.2 to 112.4 s and from 82.5 to 84.1 s. The empty apertures therefore have coverage. The eight comparison positions are 3′ away, spaced every 45° from north. The bright control checks the retrieval and counting, not sensitivity to every kind of magnetic star.

Use the [Tubín-Arenas et al.](https://arxiv.org/abs/2401.17305) one-sided 99.87% limits separately in each band. For Poisson counts and a flat prior on nonnegative source intensity, zero events give a source limit of −ln(0.0013) = 6.65 counts independent of the assumed fixed background. Both archive background choices give the same result here. Divide by the 75% aperture fraction, exposure and energy conversion factor from the FITS header. The conversion assumes an absorbed power law with photon index 2 and hydrogen column 3 × 10²⁰ cm⁻². A 50 eV blackbody at that column would raise the soft limit by about 40% using their Table A.1. Neither limit bounds the intrinsic power hidden by absorption.

**How much gas would it take?** Consider an efficient way to transfer angular momentum from a disk. Treat the measured drift as intrinsic, with one or two dips per turn, constant moment of inertia I = kMR² and steady flow. With angular speed Ω, the required torque is IΩ |Ṗ/P|. Give each kilogram the Keplerian specific angular momentum √(GM r<sub>co</sub>) at the [corotation radius](https://academic.oup.com/mnras/article/474/2/2750/4622972) r<sub>co</sub> = (GM/Ω²)<sup>1/3</sup>. Divide torque by this quantity to estimate the minimum inflow in this model. GMṀ/R is the available gravitational power scale. Some goes into rotation. We do not assume all of it escapes as light.

| Example with 0.6 solar masses, k = 0.20 and a cold radius of 8,658 km | One dip per spin | Two dips per spin |
|---|---:|---:|
| Matter needed, solar masses per year | 1.24 × 10⁻⁹ | 4.93 × 10⁻¹⁰ |
| Gravitational power scale, erg/s | 7.21 × 10³³ | 2.86 × 10³³ |
| Rate of gain of rotational energy, erg/s | 9.38 × 10³² | 2.35 × 10³² |
| Soft counts expected if 1% / 0.1% of the power reaches us in that band | 91.6 / 9.2 | 36.4 / 3.6 |
| Maximum apparent soft fraction in this example | 0.073% | 0.183% |
| Range of this bound across the grid | 0.031–0.50% | 0.078–1.25% |
| Corresponding hard fraction in this example | 0.91% | 2.29% |

The reference inflows are about 32 and 13 times [the quiescent plus outburst estimate for EX Hya](https://arxiv.org/abs/2412.13850). The two assumed efficiencies are scenarios. EX Hya need not share this star’s spectrum, distance, geometry or accretion state. The grid steps from 0.25 to 1.10 solar masses by 0.01. It uses k of 0.10 or 0.25 and the endpoints of the one-standard-error ranges for parallax and drift. It gives a sensitivity range, without assigning probabilities to these choices.

**Verdict.** Steady disk spin-up with 1% visible in soft X-rays is hard to reconcile with either reference example. Even 1% survives at one end of the two-pulse range. The bound weakens if the spin contributes only part of the drift. Reprocessed light, beaming, intermittent flow, contraction or acceleration along our line of sight could all evade this test. A rotating magnetic spot need not be powered by accretion at all. The timing and orbit weights are unchanged.

### Can the two periods be separated physically?

A separate calculation compares circular, detached white dwarfs. The short-period hypothesis must account for a missing secondary eclipse halfway between dips. The long-period hypothesis must reproduce both depths. Each has two masses uniform from 0.13 to 1.2 solar masses, [cold radii](https://academic.oup.com/mnras/article/478/1/899/4992343) enlarged by up to 22% or 65% below 0.35 solar masses, a uniform light ratio expressed as a fraction and a uniform impact parameter conditional on eclipse. Reject Roche overflow. Integrate uniform disks over each exposure, round folded offsets to 0.5 s, fit a constant level, add 3.5% noise and inflate each visit variance by 1 + 0.08(n − 1).

Shape alone gives nearly equal log evidences relative to a constant. For a circular binary the radiation prediction is dP/dt = −(96/5)(2π)⁸ᐟ³ [G Mchirp / (c³ P)]⁵ᐟ³. We allow 10% extra dispersion as an illustrative [tidal uncertainty](https://arxiv.org/abs/2011.04722). A second branch adds a Gaussian line-of-sight acceleration of width 6 × 10⁻⁶ m/s². Nominal period odds are equal with 10% prior on extra acceleration. The skeptical test gives the longer orbit only 1%, allows acceleration half the time and doubles the shape variance. The [two numerical integrations](evidence.json) use 131,072 and 262,144 draws per period before detachment cuts. Some disfavored cells have only a few effective samples. The weight ranges in the report are sensitivity checks. Pulse shape and timing come from the same Gaia measurements. **Do not multiply these weights by the forecast weights.**

**Convergence.** In the two original runs the isolated 6.36-minute case had effective sample sizes of only 4.1 and 1.9. We integrated the uniform light fraction analytically using the quadratic flux likelihood and a truncated normal integral. For 64 detached geometries per period and both noise levels we checked this against direct 256-node light-fraction quadrature at identical three-node exposure integration. The maximum absolute difference in log likelihood was below 2 × 10⁻¹². Four independent scrambled Sobol designs each used 524,288 proposals per period and five exposure nodes. For the shorter orbit half the proposals concentrate one mass in 0.13–0.21 and the other in 0.23–0.68 solar masses, swapping labels at random. Inverse mixture-density weights restore the original prior before conditioning on detachment. The minimum effective sample size rose to 80, with a 0.13 range in natural log evidence in that difficult cell. The longer-period weights span 99.940–99.942% nominally and 65.53–65.67% under skeptical assumptions. No numerical precision compensates for the assumed radius, light, acceleration or tidal distributions.

A third star could mimic all of the apparent drift with an acceleration of 5.81 × 10⁻⁶ m/s². For an edge-on circular outer orbit observed near maximum acceleration and a one-solar-mass inner pair, 0.1 solar masses at 10 AU gives a 31-year orbit. Its light-travel delay differs from a parabola by only 1.9 s at ±2.75 years. A solar mass at 32 AU gives about 128 years and 0.11 s. Rapid multicolor imaging, velocities and a later timing baseline are the decisive missing tests. A follow-up study with those data could suit *Monthly Notices of the Royal Astronomical Society*.

### Brightness and orbital motion

**Why add this test?** The preceding inference permits arbitrary fractions of the light for a given pair of masses. We asked whether actual model atmospheres can supply the light. This is a retrospective feasibility check. We had seen the optical means. We excluded far-ultraviolet measurements from the fit. Both checks reuse the timing solution. Neither changes its weights.

**Inputs.** Use the [Montréal grids](https://www.astro.umontreal.ca/~bergeron/CoolingModels/) of Bergeron and collaborators, including [Bédard et al.](https://www.astro.umontreal.ca/~bergeron/CoolingModels/Bedard2020.pdf) cooling tracks, [Holberg & Bergeron](https://www.astro.umontreal.ca/~bergeron/CoolingModels/Synthetic_Calibration.pdf) photometry and the [hydrogen](https://www.astro.umontreal.ca/~bergeron/CoolingModels/DA_models.pdf) and [helium](https://www.astro.umontreal.ca/~bergeron/CoolingModels/DB_models.pdf) atmosphere calculations. Interpolate in log temperature and log gravity, infer radius from mass and gravity and add the two fluxes in each band. Use the G light ratio implied by those stars in the same half-second grid of eclipse predictions, with five quadrature nodes per exposure. Allow 4,000–60,000 K, log gravity 7–9 in cgs units, any eclipsing inclination, parallax 0.4–2.4 mas and cooling ages under 13.8 billion years. Reject Roche overflow. The tables do not model the full range of extremely low mass helium cores, residual hydrogen burning, irradiation, distortion or prior mass exchange. Very cool companions in minute orbits may be particularly difficult to keep cold.

| Constraint | Value used | Uncertainty or stress test |
|---|---|---|
| Gaia EDR3 G, BP and RP in the grid system | 19.9805, 20.0152, 20.0624 | 0.05, 0.07, 0.09 mag including calibration and variability. Add 0.02 mag to the predicted survey means for eclipses. |
| Gaia DR4 parallax | 1.302 mas | 0.26 mas, comparable to the random error with the tentative 0.039 mas offset added in quadrature |
| Australian SkyMapper g and r | Mean of 19.734 and 19.896, then 20.111 | 0.10 and 0.08 mag. The table header ends in uvgriz. We assume SkyMapper and repeat without these bands because the website does not label that final set. |
| Visual extinction | 0.25 mag | Also 0.22 and 0.37 from [Gentile Fusillo et al.](https://arxiv.org/abs/2106.07669), plus free E(B−V) from zero to 0.1806 from [IRSA](https://irsa.ipac.caltech.edu/applications/DUST/). The historical distances differ from DR4. |

Adopt Aᵥ = 3.1 E(B−V), Gaia coefficients 0.835, 1.139, 0.650 times Aᵥ from equations 31–33 of Gentile Fusillo et al., and [SkyMapper coefficients](https://skymapper.anu.edu.au/filter-transformations/) 2.986 and 2.288 times E(B−V)/0.86. The extinction curve is uncertain, especially in the ultraviolet. Treat the diagonal errors as scales for comparison given correlated calibration and sampling.

**Comparison.** Minimize the sum of squared standardized brightness and parallax residuals minus the eclipse improvement over constant flux. Then repeat with the squared discrepancy in the dip derivative, allowing 10% of the predicted rate in quadrature with 0.37 × 10⁻¹². This is a penalty, without a probability interpretation. At fixed extinction 0.25 mag the lowest costs across the four ordered H/He pairs are −361.78 for the long orbit and −361.43 for the short one. Including the drift gives −360.56 and −331.96. The latter pushes one component to **both 4,000 K and log gravity 7**, so the size of the difference is model dependent. Across all five extinction and photometry choices the short orbit costs 0.27–0.42 more without the drift and 27.95–28.77 more with it. We ran differential evolution three times per case. Of 240 starts, 236 met its convergence criterion. The best in all 80 cases converged. The largest within-case cost spread was 0.044. The two stars can exchange labels near equal brightness. These checks address the optimizer only.

**One ultraviolet exposure.** [MAST](https://archive.stsci.edu/missions-and-data/galex) observation 40868 has 109 s of far-ultraviolet coverage and no near-ultraviolet measurement. The catalog source GALEX J095254.2−382705 lies 1.30″ away and has magnitude 19.97 ± 0.32. Measure at Gaia’s position without recentering. Proper motion since 2007 is under 0.02″ to the Gaia reference epoch. Divide each pixel count by the local response, subtract the sky rate and sum. Use the [18.82 zero point](https://doi.org/10.1086/520512) and subtract the [standard aperture corrections](https://galex.stsci.edu/doc/CTM/wiki/Public_documentation/Chapter_106.html). The star lies 0.51° off-axis. These are nested apertures on the same photons.

| Radius | Counts | Expected sky | Corrected AB mag ± statistical error | Nearby apertures as bright |
|---|---:|---:|---:|---:|
| 3.8″ | 20 | 3.5 | 20.09 ± 0.29 | 0/1,134 |
| 6″ | 28 | 8.2 | 19.99 ± 0.29 | 0/1,122 |
| 9″ | 44 | 18.7 | 19.75 ± 0.29 | 0/1,111 |
| 12.8″ | 66 | 38.9 | 19.70 ± 0.36 | 1/1,081 |

Translate by multiples of 30″ up to 10′ each way. Keep unflagged apertures with mean response within 20%. Do not exclude real sources. These are local checks, without a calibrated false-alarm probability. Use the larger of the Poisson error and the control scatter plus source noise in quadrature. At 6″ the response averages 63.8 effective seconds. Combine the 0.29 mag counting error with the largest aperture shift of 0.29 mag in quadrature. Nearby light and the varying point spread function may matter. The [far-ultraviolet coefficient](https://arxiv.org/abs/1909.02617) of 8 times E(B−V) is illustrative. The hydrogen examples in the report differ by 0.01 mag. Other atmospheres can be nearly a magnitude fainter. We allow any phase in 2007. Integrating the two uniform surface brightnesses over 109 s reduces the predicted flux by at most 0.113 mag across the examples.

**Could acceleration rescue the short example?** For the two hydrogen examples at Aᵥ = 0.25, fitting without a drift constraint gives dip derivatives −8.85 and −38.16 × 10⁻¹² for the long and short orbits. To offset the latter requires about 24 micrometers per second squared **away** from us. A dark solar-mass companion near maximum projected acceleration at 15.7 AU would leave 1.89 s weighted RMS on the fixed cycles after removing epoch and slope. At 0.1 solar mass, the required 4.95 AU orbit turns too fast and leaves 16.4 s. An ordinary luminous solar-mass star at this distance would alter the observed colors dramatically. This example needs specific geometry and an unseen source of gravity. It predicts no unique future time.

**An unsuccessful check between eclipses.** At each proposed period fit an offset and the first two sine and cosine pairs to fractional loss, integrating over each exposure. Exclude readings within 35 s of either conjunction. Use the largest of formal, observing-group and half-year deletion errors. On the longer orbit the coefficient of −sin(phase) is **1.46 ± 0.57%** (884 readings). It would be surprising as [Doppler beaming](https://arxiv.org/abs/1010.2203). The two stars largely cancel, leaving about 0.04% in the illustrated pair using a blackbody slope at 600 nm. Gaia’s separate sky mapper gives **−1.60 ± 1.74%**. The shorter orbit gives −0.18 ± 0.59% on the main detectors against an illustrative +0.46%. The twice-per-orbit cosine terms are 0.22 ± 0.72% and 0.53 ± 1.11% respectively. Neither resolves [tidal distortion](https://arxiv.org/abs/1202.4202). The two periods, harmonics, cuts, flags and detectors offer multiple chances for a fluctuation. We report all variants and claim no detection.

## Prior work check

On 21 December 2026 we searched by Gaia ID, 09:52:54.26 −38:27:06.6, decimal coordinates, J095254.26−382706, J0952−3827, the two possible periods and their aliases. The existing white dwarf identification and variable classification are credited in the [comparison table](README.md#prior-work-and-identification).

We also searched the exact designations WDJ095254.26−382706.60 and GALEX J095254.2−382705, and the GALEX object number. These searches did not turn up an earlier period. The CDS cross-match service timed out, so it could not replace SIMBAD.

- No match was found in the [Munday close double white dwarf compilation](https://github.com/JamesMunday98/CloseDWDbinaries/tree/71f9ad1bd5e0e8d8bd02a218c018d0665a87545b), the [ultracompact compilation](https://zenodo.org/records/18842123), [ZTF eclipsing white dwarfs](https://janvanroestel.github.io/eclipsingWD-explorer/), [Lin et al.](https://zenodo.org/records/21980866), [Ren et al.](https://arxiv.org/abs/2302.02802), [Steen et al.](https://arxiv.org/abs/2404.02201), [Jestin et al.](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/A+A/712/A243) or VSX through VizieR within 10″.
- We checked the scope of the [new Gaia search](https://arxiv.org/abs/2612.20959), [nine ZTF accretors](https://arxiv.org/abs/2610.40015) and [unreviewed Skydex work](https://skydex.org/white-dwarf-periodic-candidates-gaia-dr4-ztf-tess). The absence of a searchable report cannot exclude an unpublished lead or an object buried in an unindexed table. SIMBAD, the direct VSX endpoint and the Gaia variability summary query did not return usable results in this check. Repeat the cross-identifications before claiming priority.
- On 22 December we retrieved the Gaia DR4 region 9123 Parquet files directly from the [ESA bulk archive](https://cdn.gea.esac.esa.int/?prefix=Gaia/gdr4/Variability/). VariSummary, VariClassifierResult and VariClassifierFeature contain this source. It also appears in VariGvdClassifierFeature and VariUnsupervised, neither of which gives a period or frequency column. Its 122 selected G visits span 1,995.42 days, with a 0.323 mag range. No ID matched in VariEclipsingBinary, VariShortTimescale or VariRotationModulation. The direct [VSX query](https://vsx.aavso.org/index.php?view=api.list&ra=148.226079&dec=-38.451840&radius=0.002778&format=json) and the VizieR Harvard mirror returned no match within 10″. The direct search was also empty at 72″ and recovered Algol at its known location. We repeated the literature search by source number, sexagesimal and decimal position and period. We found no earlier report of this timing solution.
- [CDS reports a SIMBAD outage](https://simbad.cds.unistra.fr/). Strasbourg was unavailable. The [Harvard mirror](https://simbad.cfa.harvard.edu/simbad/) returned gateway errors for the 10″ cone, Gaia identifier and Algol control. South Africa timed out.
- On 22 December [CDS Sesame via the Harvard mirror](https://vizier.cfa.harvard.edu/viz-bin/nph-sesame/-ox/S?Gaia%20DR3%205432156408416880256) resolved the DR3 identifier through SIMBAD, as did [the DR2 identifier](https://vizier.cfa.harvard.edu/viz-bin/nph-sesame/-ox/S?Gaia%20DR2%205432156408416880256). Both give object 16184642, type `WD?`, position 148.22607257°, −38.45184023° and **two references**. The position is within 0.02″ of the DR4 position. The same service found Algol. The name resolver does not give those papers. The direct Harvard bibliography query failed, so we cannot yet say what those references report.
- The [ESO telescope bibliography](https://telbib.eso.org/api_v2.php?programid=084.D-0054) returned zero papers for 084.D-0054 with or without the run suffix. The [title search](https://telbib.eso.org/api_v2.php?title=%22rapid+temporal+survey%22) recovered the paper covering 2003–08, and the example programme 075.D-0210 returned two papers. These are limited checks for publications linked to the 2010 data. The observers could have found something without publishing it or citing the programme number.
