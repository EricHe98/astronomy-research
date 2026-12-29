# HE 1349−2305 · Research record

## Decision before spectra · 27 December 2026 UTC

The maintainer's standing goal permits autonomous selection. This decision uses literature, catalogue identities and archive metadata only. No spectral samples or derived velocities from the new visits have been opened.

* **Will a third star stop eclipses?** Time the last eclipses of TIC 233729038 and the three other continuously fading binaries in [the 2026 northern survey](https://arxiv.org/abs/2604.04004). Blind checks on TIC 236774836 and 420263614. A late grazing dip may be only a few mmag against mmag TESS dilution and detrending errors, worse from the ground. An independent season or ZTF would test it. MAST TESSCut for both 233729038 and 420263614 ends at sector 86, already studied.
* **Is a fragment still circling inside a broken planet's debris?** Seek the [123-minute feature](https://doi.org/10.1126/science.aat5330) in SDSS J1228+1040, calibrating on the published GTC sequence and using HE 1349−2305 as the short-period null. A few percent in total line strength competes with percent-level continuum errors. ESO has five public visible X-shooter integrations since 2022, each about 50 minutes long on a different night. An independent continuous night is needed for recurrence. Those five snapshots cannot resolve the orbit.
* **How fast does the bright side of a broken planet's gas ring turn?** One disc with two specific predictions. [Manser et al. 2021](https://doi.org/10.1093/mnras/stab2948) found 459 or 502 days from the moving centre of the calcium glow. The predicted orientations separate by roughly half a turn after seven years. The swing is about 240 km/s against tens of km/s per observation. ESO lists 19 additional public X-shooter spectra across 2022–25. Benchmark the historical HE 1349 spectra and J1228, test the published predictions against the new years and withhold a whole new programme. This could distinguish coherent precession from a changing pattern and constrain pressure or relativistic models.

## Freeze · one system and one primary comparison

**Roster.** Use all ESO pipeline X-shooter VIS spectra with full Ca II coverage at the SIMBAD position 208.18385°, −23.33483° released by 27 December 2026. The 32 metadata rows split into eight earlier observations, 15 from 2022–24, four new 2025 visits (programme 115.27XT.005) and five later proprietary observations. Do not retrieve the latter. Do not open any 2025 samples until the period search, numerical predictions and uncertainty model are committed. Independently check available public FORS2 data from March 2020, a different spectrograph between the baseline and extension. Exclude duplicates and do not count spectra on the same night as independent seasons. Check for other public, later coverage and prior uses by all names including WDJ1352−2320.

**Calibrate first.** Read historical X-shooter observations, with no phase or fitted clock supplied to extraction. Recover the known calcium triplet of J1228 and at least two of the three HE 1349 epochs in Table 2 at the 2011 May, 2018 May and 2019 June visits. Require net emission with integrated strength >4 formal errors for the stacked triplet, positive strength in ≥2 members and HE velocities within 75 km/s of the published centre or two combined errors. Record every failure. Check continuum placements without calcium and inject broad profiles with varying peak separation and asymmetry before choosing a systematic floor. Benchmark identities and literature are known. Blind here means the reduction takes wavelengths but no target velocities, phase or periods. Calibrate any extra floors or cuts and lock before later observations.

**Observable.** Use flux-weighted first moments relative to the rest wavelength of each triplet member in the barycentric or heliocentric frame. Fit local continuum away from emission. Start at ±850 km/s, check ±700 and ±1000 and use both wings and all lines. Record signed red minus blue area as an alternative less sensitive to the extreme wings. Retain wavelength and sky controls, raw masks, shot and continuum errors and inter-line scatter. No clipping by sign, strength or predicted phase. Mark failures of the emission gate and retain them in the ledger even when a centroid is meaningless.

**First test.** Use the published three-line velocities from [Table 2](https://arxiv.org/abs/2110.05533) through 2019 once per epoch. Average the lines and group adjacent observations by night. The 2011 observation is unusually influential, so show the fit without it too. Fit a constant and sine and cosine at **459 and 502 d**, propagating the reported ±3 d period widths and uncertainty in fitted coefficients coherently across all new dates. Use the same priors on period displacement and the same scoring for both forecasts. Separately check the Doppler-map periods 464 and 495 d. These are competing parameterizations, not four chances to pass. Include empirically calibrated model scatter and season-correlated errors. No extrapolation of a sinusoid is proof of rigid precession.

**Second test.** Fit 2022–24 alone, then both intervals, searching 200–1000 d with equal treatment of aliases. Check allowing offsets, changes in amplitude, a second harmonic and phase drift. Estimate detection and alias errors on real dates with injections and block nulls. Commit forecasts before using the 2025 series. Require the favored family to win the primary predictive comparison by ≥9 in twice log likelihood on new data, remain favored deleting whole observing seasons, and predict the direction and scale of the reserved sequence with acceptable residuals. Test centroid signs against resolved profiles. A failed 2025 forecast bars a claim of a stable period even if one old period is clearly worse. A physically supported change in the pattern would require independent evidence of that change, not simply bad χ².

**Physical checks.** Compare the measured period with the time for matter to circle, relativistic test-particle apsidal motion and coherent eccentric gas modes. Explicit alternatives are line blending, velocity zero-point drift, sky residuals, changes of emissivity and a non-stationary disc. Review the full publication history and data releases before claiming any priority. No claim that the gas period identifies a planet.

## Calibration lock before the 2020 and 2022–25 tests

**Measurement correction.** I expected a first moment. On the 2019 benchmark it gave −66 km/s against the reported −196. [Dennihy et al. 2018, §3](https://arxiv.org/abs/1801.05443) define their centre as the velocity bisecting integrated excess. These differ on a lopsided line. Use this half-area velocity (V50) averaged across positive-area members for comparisons to Table 2. Keep first moments and red-minus-blue area as independent summaries of the same photons. This correction was made on the historical data alone.

| Earlier X-shooter benchmark | Published V50 (km/s) | New reduction, V50 | First moment |
|---|---:|---:|---:|
| May 2011 | −7 | −44, +97 (noisy), −45 | −56, +46, −35 |
| May 2018 | +88 | +103 | +60 |
| June 2019 | −196 | −156 | −66 |

All eight J1228 spectra (2015–19) give strong emission. Three April 2011 HE spectra fail the strength gate. Empty triplets shifted to nine locations in the same 16 spectra give **26/144** apparent detections in regions including atmospheric structure. This is a poor blind emission search. Our question is the sign and evolution of a known emitter at fixed laboratory wavelengths. In 512 block-noise realizations based on actual sidebands, 11 passed without emission. Adding separated horns of random widths and strengths plus a central component produced 504 recoveries. Of 435 recoveries with true |V50| >90 km/s, 422 had the correct sign. Median absolute error 15 km/s, 68th percentile 30 and 95th percentile 126. These numbers include low-quality 2011 exposures.

Retain the nominal ±850 km/s integration, splitting any overlap at the nearest transition. Fit a quadratic continuum over 8380–8780 Å excluding ±1050 km/s at all three lines and the O I region. Interpolate missing interior samples in integrated weight space. Retain the pipeline's default quality-bit exceptions and test masking every bit. Mask errors over three times the local median. Use the largest of 30 km/s, adjacent-pixel-correlated noise plus continuum draws, line scatter divided by √N, and the largest shift over widths 700/1000, polynomial degrees one/three and strict flags. Add 10 km/s wavelength uncertainty in quadrature. Check Hα independently. Keep all failed fits in the record.

The table has 28 rows from 27 nights. Fit constant + sinusoid at 459, 502, 464 and 495 d using Table 2 only. Smooth each prediction over ±3 d Gaussian period uncertainty (also a sensitivity assumption at the map periods) and propagate the full joint coefficient covariance. The four training RMS values are 49, 36, 49 and 40 km/s. In addition to measurement errors allow 35 km/s independent and 30 km/s common to a calendar year (46 km/s total extra). Compute twice the difference in integrated log predictive density, including the log determinant. Use 2022–24 first, excluding same-night pseudoreplication. Separately score the 2020 FORS2 bridge (four target stacks, ignore offset extractions). Repeat for period spread 8 d, double scatter and excluding 2011. For the new-only period search keep all frequency modes, without enforcing either old candidate. The last four 2025 X-shooter observations are unopened.

The predictions point in opposite directions on all four reserved dates. The 459 d model gives −173, −203, −227, −217 km/s versus +161, +194, +229, +227 for 502 d. An intermediate period, drifting phase or loss of contrast can defeat both.

## Second lock · before any 2025 spectrum

The 2020 bridge shifts the old free-period minimum from 500.7 to 457.7 d. In 2022–24 the 459 d forecast wins over 502 d by 96.63 in twice log predictive density, remaining ahead by 14.0–146.5 on dropping any year. But the absolute fit is concerning. The 14 new nights alone prefer 381.5 d (local Δχ² ≤1 interval 369.7–394.6), close enough to an annual signal to worry about seasonal sampling. A joint sinusoid gives 95.93/40 at 438.8 d. A second harmonic gives 85.89/38. Allowing a full shape and phase reset at a common period gives 44.06/37. These are exploratory results. No 2025 spectrum has been retrieved.

**Reserved comparison.** Use all four nights together and their shared year covariance. The following predictions are in km/s. The dispersions in [reserve.json](reserve.json) cover the fitted mean before adding new measurement and pattern noise. Average over all frequency modes with profile likelihood weights on an evenly spaced frequency grid from 1/1000 to 1/200 per day. The locked older families retain their earlier weights.

| Training / rival | MJD 60797 | 60815 | 60854 | 60872 |
|---|---:|---:|---:|---:|
| 2022–24 alone | +230 | +235 | +184 | +136 |
| Exact year, 2022–24 | +223 | +190 | +60 | −13 |
| All through 2024, one clock | −70 | −22 | +82 | +124 |
| Through 2020 only | −190 | −215 | −227 | −211 |

To support continued modern recurrence require ≥9 twice-log predictive gain against both the old winner (459) and all-years single clock, then squared joint residual ≤9.49 using total predictive covariance. This last screen is approximate for a mixture. Compare explicitly against a year and 502 d even if the older test rejects that family. A seasonal tie precludes a unique rate. If fewer than four nights pass, report the measurements without a four-night pass. Compare the actual profiles and wavelength control. A failure cannot be rescued by choosing a new period after inspection.

**Interpretation.** To test different recurrence rates, compare one frequency allowing a phase, amplitude and offset reset in 2022 against independently fitted frequencies, repeating with two harmonics and omitting the lone 2011 and bridge seasons. Calibrate the period search with simulated common clocks at the real cadence and whole-year perturbations. Check individual lines and alternative reductions. A change in the light distribution does not itself establish changing apsidal motion.

## Opening the four reserved spectra · 27 December 2026 UTC

All four cleared the emission gate. They give +148, +92, −81 and −157 km/s over 74.80 days. Each line separately has the same sequence of signs in the pipeline extraction. The flux-weighted first moments are −3, −1, −53 and −101 km/s. The broad blue wing matters even in May. This is a reversal of **integrated side dominance**, not a positive-to-negative change of every velocity statistic.

| Model committed before 2025 extraction | Twice log predictive density, higher is better | Squared joint residual | Score with retrospective extraction floors |
|---|---:|---:|---:|
| 459 d | −58.78 | 21.95 | −56.24 |
| 502 d | −81.72 | 47.80 | −61.08 |
| 464 d | −50.24 | 9.50 | −51.43 |
| 495 d | −64.94 | 27.09 | −57.15 |
| Through 2020 | −60.14 | 28.79 | −58.11 |
| All through 2024 | −104.14 | 64.03 | −60.48 |
| 2022–24 only | −47.62 | 8.45 | −51.77 |
| One year | −47.07 | 7.11 | −49.00 |

The score integrates over frequency and the full fitted-coefficient covariance, including the determinant at each frequency. The residual uses the mean and total covariance of the mixture. It is a screen, not an exact χ² variate. The 2022–24 forecast clears the numerical thresholds only with the original errors. It fails the qualitative sign check and ties a year. The original 459-day winner fails the reserved-year check. **The stable-period claim stopped here.**

## Retrospective tests of a changing pattern

**Detector check.** The nominal reduction follows the [ESO X-shooter manual, p. 56 and Table 11.2](https://ftp.eso.org/pub/dfs/pipelines/instruments/xshooter/xshoo-pipeline-manual-3.8.3.pdf#page=56). In particular, 4,194,304 marks interpolated flux. That value occurs at 271, 267, 117 and 373 line samples on the four dates. Rejecting all bits loses three of four nights to the coverage cut, leaving only 28 June. The strict 14-night period is therefore an incomplete check. Pooling clean samples from the three lines in 45 km/s bins gives +99, +102, −66 and −102 with 1, 1, 0 and 3 of 33 bins missing and linearly filled. The signs survive 30–90 km/s widths. Matched, unflagged wing pairs alone are inconsistent on 20 May and in the weakest July line. All outcomes are in `wings` in [evidence.json](evidence.json).

**Direct detector measurement.** I retrieved both 1,485 s VIS frames for each reserved night. In these observations the telescope places the star at two positions along the slit, allowing each image to provide the sky estimate for the other. I tracked both traces in the calcium order in their difference, fitted the sky wavelengths separately for each trace, summed 5, 7, 9 and 11 spatial pixels, divided out a quartic continuum and integrated medians in 60 km/s bins. The 15 air-wavelength anchors from the [ESO UVES sky atlas](https://www.eso.org/observing/dfo/quality/UVES/pipeline/sky_spectrum.html) give 0.11–0.20 Å rms, roughly 4–7 km/s. I dropped two preliminary sky identifications near detector rows 1286 and 1297 after they missed by over 3 Å. This is an approximate sign check without a full flat-field, blaze or slit-illumination model. A spatial median across the narrow, moving trace gave unstable continua, even negative net line areas. The aperture sums preserve light across the trace.

Both nods and all three lines favor red on 2 May and blue on 16 July for every aperture sum. In the direct 60 km/s bins both 2 May nods peak around 19% above the continuum. The pipeline spectrum has a much taller, partly interpolated peak (about 40% in a 45 km/s bin). Do not infer luminosity evolution from the peak. On 20 May one nod loses a line altogether and the other is roughly balanced. The opposed sky estimates share the same pair of frames. All of these are reduction checks on the original photons.

**Conservative sensitivity.** After unblinding, increase each modern uncertainty to at least the largest V50 change from pooling unflagged pixels over the four widths. For the reserve also include the largest discrepancy of any three-valid-line nod mean, adding 10 km/s in quadrature to each candidate floor. This gives 91, 139, 163 and 95 km/s. Use the same enlarged errors to refit 2022–24, propagate predictions and evaluate the four nights. Keeping unrounded values, the two predictive gains fall to 4.47 and 8.71. The enlarged-error two-era fit gives a late 362.4 d and Δχ² = 32.5 for sharing the period. Removing 20 May too gives 362.9 d and 32.3. The unflagged-only stack gives 359.0 d and 44.2 with mask floors. None of these checks changes a frozen file.

**Seasonal alternative.** Earth's correction spans 59 km/s in 2022–24 and changes by 25 km/s between the 2025 endpoints. Omitting the correction entirely gives +149 to −129 in 2025. The Hα absorption control scatters by 4.9 km/s across 19 recent spectra. Its absolute position includes stellar gravitational redshift. Near the same time of year the disc has shown opposite signs, for example −249 on 23 April 2019 and +231 on 14 April 2023. One simple year cannot fit both eras (χ² = 214.9). The timing of the latest pattern remains seasonally ambiguous.

Two same-instrument comparisons illustrate the failure without extrapolating from 2011. On 7 May 2022 and 13 August 2023, 462.9 d apart, V50 goes from +215 to −59. On 12 February 2024 and 28 June 2025, 501.8 d apart, it goes from +109 to −81. These are retrospective examples, not two additional trials. The latter pair is weak under the large June uncertainty. The strongest recent spectral peak moved even though seasonal visibility remained similar.

**Stability.** The three separate lines prefer 357.9, 359.0 and 354.6 d. First moments give 355.7 d and red-minus-blue area 359.5 d. These use common weights for comparison of minima only. Integration widths and continua give 357.1–357.7 d. Local single-wave Δχ² ≤1 ranges are 455.0–460.5 and 352.9–361.5 d, far too narrow to summarize model and sampling choices. With no 2011 observation, early becomes 469.8 d. With no 2020 comparison, 500.7 d. With neither, 481.9 d. The shared-period penalty remains 73.2, 67.2 and 69.9 respectively. Doubling both extra noise terms gives 28.9 (one harmonic) or 17.2 (two). A single fitted shape and phase are unnecessary for this test.

**Search calibration.** Every simulation searches the whole 200–1,000 d range on 2,001 equally spaced frequencies with the real nights. Compare the best common frequency allowing two sets of coefficients against separate optima. Observed fits use a 0.1-day grid, and simulations recompute the observed statistic on their own grid. We did not search the date of the split. We cannot infer the precise history during the gap.

| Common-clock experiment | One harmonic at least as extreme | Two harmonics at least as extreme |
|---|---:|---:|
| Fitted common clock, Gaussian night and season terms | 0/2,048 | 0/2,048 |
| 459, 502 or 365.25 d as truth | 0/2,048 each | 0/2,048 each |
| Double both extra scatter terms, refit | 0/2,048 | 2/2,048 |
| Independent yearly phase offsets of 0.10 cycles rms | 0/2,048 | 8/2,048 |
| Independent yearly phase offsets of 0.20 cycles rms | 0/2,048 | 40/2,048 |
| All yearly residual sign combinations | 20/1,024 | 11/1,024 |

The Gaussian trials condition on fitted amplitudes and phases under each null. With 459 d injected, the late fit returns within 20 d of truth in 1,463/2,048 trials and within 20 d of a year in 3/2,048 for one harmonic. Zero exceedances have a simulation resolution of about 1/2,048. Sign flips preserve each year's entire residual pattern about the common-frequency fit. The fitted means and few years prevent an exact false-alarm interpretation. A smoothly wandering phase, varying excitation or several superposed modes remain viable. The two eras are descriptive fits. No instantaneous jump was measured.

## Archive, credit and priority · 27 December 2026 UTC

The measurements use ESO telescope data at La Silla Paranal Observatory. The principal observing teams are Farihi et al. (087.D-0858), Manser et al. (5100.C-0407, 0104.C-0424 and 109.2383) and Ramírez Ramírez et al. (115.27XT). The J1228 controls use 095.D-0802, 599.C-0420 and 1103.D-0763. The ESO TAP `dbo.raw` programme titles and investigator lists explicitly show continued monitoring for debris science. The four March 2020 stacks have disjoint provenance lists of 5, 29, 15 and 18 frames. The 19 other FORS2 rows are individual or offset extractions. No FORS2 measurement enters twice. ESO metadata also show incomplete sequences on 9 April 2022 and 12 April 2023 (MJD 59678 and 60046) without matching public pipeline spectra in our cut. They fall two days before retained visits. The sample is complete for the frozen products, not all attempts or all observatories.

* Searched HE 1349−2305, HE1349-2305, WD 1349-230, WDJ1352−2320, J135244.12−232005, Gaia DR3 6287259310145684608, programme IDs and the position in the first entry above. Checked [SIMBAD](https://simbad.idia.ac.za/simbad/sim-id?Ident=%402227054&Name=HE+1349-2305&submit=submit) via the IDIA record, VizieR Gaia DR3, 2MASS and AllWISE and a 10″ VSX cone via VizieR (18 October snapshot, no match). No outburst history was located. The direct SIMBAD mirrors and Gemini query were unavailable or incomplete.
* Reviewed the five name-query arXiv matches, including the discovery history, Dennihy's centroid definition, Manser's Table 2, Figs. 3 and 9 and Appendix A, and the eccentric-mode interpretation. OpenAlex returned 38 matches. Checked the [2025 sample tables](https://doi.org/10.22201/ia.01851101p.2025.61.03.04) and the [November Zenodo inventory calculation](https://doi.org/10.5281/zenodo.24211102) including its text, code and results. Those address disc properties or accretion inventory. Our [earlier infrared study](../../negative-results/spherex-wd-disks/ledger.csv) rejected this crowded field, so it supplies no timing confirmation.
* For 27 November–27 December 2026 we screened 97 arXiv stellar/planetary abstracts for debris, gas, planetesimal or white dwarf terms, 230 OpenAlex results for white dwarfs with debris, gas or precession and six Zenodo hits for gaseous debris or precession with white dwarfs. No matching new period study surfaced. Archive discovery tools can miss talks, unpublished work and alternate identifiers. **Priority unresolved.** We claim an archival test of the published predictions only.

## Future test

Five 2026 X-shooter products remained proprietary, with listed releases in March–July 2027. No spectra from that set were used. These retrospective forecasts use the 18 recent nights and original noise assumptions. They are an audit target, not confident ephemerides.

| Approximate MJD | Recent fit, km/s | Exact year, km/s |
|---:|---:|---:|
| 61116 | +212 ± 61 | +193 ± 61 |
| 61138 | +197 ± 63 | +212 ± 61 |
| 61153 | +167 ± 67 | +206 ± 61 |
| 61200 | +3 ± 78 | +91 ± 61 |
| 61234 | −134 ± 76 | −46 ± 62 |

Errors are marginal predictive standard deviations assuming 32 km/s measurement noise plus shared-year and independent terms. Even the last two dates give limited separation. A focused archival measurement note could suit RNAAS after an independent full reduction, a check against the observers' analyses and another season. A physical precession claim needs forward modeling of all three profiles, including changing excitation.

### Retrospective phase model

Integrate 1/P(t) with P linear around MJD 58000. Profile the mean, sine and cosine by generalized least squares at 55 starts, retaining the same annual kernel. The period bounds at that date are 280–720 d and the slope bounds ±0.065 d/d. The optimum lies near the lower slope boundary. Do not extrapolate that fit as an established ephemeris. An extra sensitivity imposes 95 km/s or the larger extraction envelope on all 18 modern nights. It gives χ² 12.52 for smooth drift and Δχ² 16.67 for forcing a common frequency across otherwise separate era fits. This cannot date a discontinuity. The earlier 91/139/163/95 envelope alone gives 2.3σ endpoint separation before additional annual and independent terms. Original locks stay untouched.

### Three smooth clocks

Post hoc for 2025 and prospective only for the unreleased 2026 season. We now vary the time dependence while keeping five fitted coefficients, the same slope and period bounds at MJD 58000, the same 55 starting points and the common 95 km/s minimum modern error. For u = (MJD−58000)/P₀ and s = dP/dt there, the three cycle counts are log(1+su)/s, (1−exp(−su))/s and u−su²/2. They share the same first two terms in a Taylor expansion. Their through-2025 fits give χ² = 12.52, 12.64 and 16.09 on 43 degrees of freedom. Such small costs reflect broad working errors. They cannot certify acceleration. Even the two-era fixed-period reset gives χ² = 37.13 / 41 at 457.8 d under the same floors.

| ESO obs_id | MJD rounded | Linear period | Linear log-period | Linear frequency |
|---:|---:|---:|---:|---:|
| 4449501 | 61116 | +173 ± 117 | +231 ± 108 | +215 ± 111 |
| 4449512 | 61138 | +89 ± 127 | +200 ± 112 | +232 ± 108 |
| 4449521 | 61153 | +18 ± 131 | +158 ± 117 | +223 ± 109 |
| 4779556 | 61200 | −193 ± 120 | −41 ± 127 | +95 ± 121 |
| 4779563 | 61234 | −259 ± 108 | −181 ± 118 | −49 ± 124 |

Only public metadata were used for these five exposures. Marginal working scales in km/s propagate the five-parameter local covariance without deflating the errors, plus an independent 35 km/s term, shared-year 30 km/s term and a 95 km/s extraction floor. These assume one mode and linearize near the best fit. Alias changes or larger systematics can widen them. The July and June signs alone will not decide the mechanism.

On release, apply the same extraction and assess all five nights together without refitting or choosing a subset. Raise each floor for larger measured mask or nod shifts. Report the joint χ² and χ² + log determinant of the predictive covariance for all three laws. Lower is better. Even an exact match to the linear-period central values would cost the log-period alternative only 2.66 in χ². Keep the earlier annual and recent-only forecasts above distinct. A missing night leaves the five-night comparison incomplete.
