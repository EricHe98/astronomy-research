# Can gravity turn a predicted eclipse of HD 49798 into a flash?

## Decision · 28 December 2026 UTC · before target and control photometry

Three opportunities checked against archive metadata and current literature.

- **A compact star crossing a hot star.** HD 49798 has a 13.2 s X-ray pulsar. The pulsar disappears behind the luminous star for 4,311 ± 52 s. Half an orbit later gravity should brighten the hot star as the pulsar crosses in front. Predict sign, time, width and strength from X-rays. MAST has 120 s TESS light curves in sectors 6, 7, 33 and 34, also 20 s in 33/34, plus later full-frame coverage in 61 and 87. Benchmark a real lens (TIC 382044802) and a small transit (HD 20329 b). A ~115 ppm pulse over ~60 short-cadence conjunctions gives a white noise scale of ~11 ppm at 500 ppm per point before baseline losses. Variable stellar structure may dominate at tens of ppm after stacking. Independent late visits can falsify the prediction. This would test light bending by a compact remnant on a very short orbit and potentially constrain its opaque radius.
- **How far do the visible jets of SS 433 extend?** Compare all Gaia DR4 transits with the precessing sky direction from radio imaging and the infrared jet displacement from [GRAVITY](https://arxiv.org/abs/1705.02359). DR4 lists 75 matched transits in 35 visibility periods for 4293406612283985024. A line carrying 1–3% of the broad flux at <0.5 mas gives at most 5–15 µas before cancellation between jets. Wavelength-dependent shifts of order 0.1 mas and unresolved variability can swamp this. The independent interferometry cannot fix the line fraction.
- **What powers the gamma rays in HESS J0632+057?** Compare the alternative radial-velocity orbits of its Be star with all Gaia transits and independent spectra. Benchmark PSR B1259−63 against [radio interferometry](https://arxiv.org/abs/2612.15999). HD 259440 has 85 matched transits in 31 visibility periods (3131822364779745536). A ~315 d orbit at ~1.4 kpc gives order 0.1–0.2 mas of stellar reflex motion, with parallax overlap and a variable disk. An [existing analysis](https://skydex.org/hd-259440-compact-companion-mass) has already addressed the mass question using these two velocity solutions. Little gain without a new independent orbit.

Choose HD 49798. A separate spin-up test has little new leverage. The HEASARC inventories within 0.11° (NICER) and 0.15° (XMM) stop at MJD 59261 and 58906, respectively. Use their published timing to predict optical data. Do not fit a pulse clock to TESS for the primary test.

## Fixed physical prediction

[Rigoselli et al. (2023), Table 2 and eq. 1](https://arxiv.org/abs/2305.15845) give t* = MJD 59186.406 ± 0.001 TDB, P = 1.547666 ± 0.000006 d and **X-ray eclipse at phase 0.75**. Use barycentric TESS times (BJD TDB − 2457000). Foreground at 2186.906 + (n + 0.25) P. Circular orbit, 4,311 s foreground width by symmetry. Report timing uncertainty including period propagation, light travel across the orbit and sensitivity to small eccentricity. Test the opposite conjunction for light from the compact source.

Projected orbital radii sum to 17.936 light-seconds. At 84.5° the relative separation is about 5.4 million km. For a 1.220 solar mass lens and a 1.08 solar radius source, [Agol (2003)](https://arxiv.org/abs/astro-ph/0303457) gives a uniform-interior excess (2 R_E² − R_lens²) / R_star². R_E ≈ 6,220 km. Expect about +115 ppm for a 3,580 km white dwarf or +137 ppm for a tiny neutron star. The difference is only ~23 ppm before accounting for limb darkening, dilution, radius and geometry. A detection alone cannot identify the remnant. [Jeffery & Ramsay (2026)](https://arxiv.org/abs/2609.02314) found a strong tidal wave and a forest of harmonics near 1.4038 d. Their brightenings are a serious confounder, not a lens detection.

## Split, controls and stopping rules

1. **Calibrate before HD 49798.** Use the TESS 120 s SPOC sectors 1–13 of [SLB6](https://arxiv.org/abs/2612.16695) and 42–43 of [HD 20329 b](https://doi.org/10.1051/0004-6361/202244459). Supply periods 21.705295 and 0.926118 d and approximate widths 0.25 and 0.0525 d. Search the full phase, brightening and dip respectively, without a supplied epoch. Compare with the published positive 302 ppm pulse and ~204 ppm dip. Require the strongest signed phase to repeat within half a width in two disjoint subsets, and the pooled signal to exceed 3 empirical scales. If a benchmark fails, resolve before scoring the target. Inject finite-source crossings in real quiet data with imposed tidal and drifting rotational waves. Include an injected no-lens population. Recheck sensitivity on real target backgrounds away from both conjunctions.
2. **Fixed TESS test.** All quality-zero, finite, positive 120 s PDCSAP measurements. Discovery S6/7, reserved S33/34, then independent later seasons S61 and S87 from full-frame images. Commit analysis and first-pair results before retrieving the second pair. Keep full frames separate. The 20 s data and SAP are reductions of the same photons. Do not count them as replication. For every predicted center require ≥60% of nominal in-pulse samples and ≥50% coverage in each flank out to 1.5 durations from center. No clipping of in-pulse values. Reject only on coverage or quality. Use an exposure-integrated box at the predicted duration. Project out a separate cubic in time per event and a shared harmonic series at 1.4038 d (orders 1–11) per sector, fitting simultaneously with the pulse. Estimate one amplitude per sector. Combine by usable event count. Compare to local baselines without rotation and longer-baseline orbital fits. Record every accepted and rejected crossing.
3. **Null and uncertainty.** Refit an evenly spaced grid of 200 other orbital phases, excluding centers within two durations of either conjunction. They are correlated trials. Use the larger of off-phase scatter and leave-block scatter (TESS spacecraft orbits or approximately 13 d), with sector deletion, ephemeris and extraction sensitivity. Use exact phase ranks and phase offsets independently randomized by sector for a pooled null. Keep whole events together. Stress-test the near commensurability of the 1.4 d variation and the orbit. Stress-test SAP, alternate masks, timing offsets, different widths and the phase opposite the lens. Neither optimize the headline nor treat flanking beats as white noise.
4. **Evidence.** A strong case requires the fixed foreground pulse positive in both pairs, ≥2 empirical scales in the reserve, ≥4 combined, a pooled null exceedance fraction ≤0.01 and a center within 15 minutes and width within ~25% in a diagnostic free fit. Check compatibility with physical height, ingress, known tide, changing surface structure and blended eclipsing stars via difference images and field controls. Test later data at the same forecast, with their own noise budget. A material contradiction blocks a strong claim. A stable marginal match merits independent follow-up, not tuned significance. If only a limit survives, state it and its sensitivity. Verify priority and all physical interpretations before any discovery claim.

## Calibration before retrieving HD 49798

TESS time series at the literature periods, scanned over the full phase at ≤0.1 duration resolution. The solver knew the sign and approximate width but did not receive either epoch. For the benchmarks we use the same local cubic, without a subdwarf rotation term. Exclude phases with fewer than 60% of the median event count, and centers within two durations of the best when computing the off-phase standard deviation.

The two phase benchmarks use no rotation terms (`rot=0`). They test recovery of the sign and phase. The injected variable-star trials test simultaneous rotation subtraction.

- TIC 382044802, 195,625 clean points. At 21.705295 d the first six sectors give +268 ppm from five pulses, the next seven +226 ppm from six. Times agree to 0.100 widths. All 13 give +235 ppm (6.76 off-phase scales) at BTJD mod P = 21.28068. This is an average over a rectangular window, compared to a published **peak** of 302 ± 18 ppm.
- HD 20329, 28,778 points. At 0.926118 d the two sectors yield −169 and −131 ppm (21 and 22 transits). Both peak at BTJD mod P = 0.33487 d, within one minute of the Murgas et al. epoch at 0.33427. Combined −149 ppm (6.63 scales) in the 1.26 h window. The limb and contact shape affect comparison to the ~204 ppm discovery depth.
- Numerically integrate image magnifications, occultation of the minor image, linear limb darkening u=0.2 and exposure integration. At impact parameter 0.690 a 3,580 km remnant gives a central +116 ppm and mean +111 ppm in 4,311 s, versus +139 and +133 ppm at 12 km.
- Across 256 artificial four-sector experiments on the noisier SLB6 background with its eclipses removed, add the measured tidal amplitudes and the published 2nd–16th rotational harmonics with random phases drifting at 0.02 cycle rms per five days per harmonic. Paired injection raises the estimated amplitude by a median +107.46 ppm. 250/256 injected estimates are positive, but even without a lens 10/256 exceed 100 ppm. The scatter of these null estimates is 55.5 ppm. One favorable pulse-shaped fold will not suffice.

For the target use cubic baselines and 11 rotational harmonics as designed. Use 200 uniformly spaced trial phases then veto both conjunctions. Randomize the surviving phases independently for each sector 32,768 times. For the block check delete each half-sector in turn and refit (halfway in elapsed time between surviving endpoints), using the finite jackknife factor. Report alternate nuisance fits and actual phase scatter before opening the reserve.

## S6 and S7 · discovery before retrieving S33 and S34

The fixed forecast gives +247 and +175 ppm (14 and 15 accepted, one rejection at cycle −442). Together **+210 ppm**, off-phase scatter 63.4 and half-sector jackknife 63.3 ppm. All 150 off-phase estimates are lower. The sector resamples also have no exceedance, but only two independent sectors and a bounded set of phases enter. There is no claim of a 1/32,768 false-alarm probability. SAP gives +206 and +191 ppm. Removing the rotation nuisance terms gives +238 and +180. The result is larger than either physical expectation. A synthetic white-dwarf pulse shifts the estimate by 108 ppm. The excess discrepancy needs validation.

A diagnostic scan of centers at 1 min steps over ±45 min and widths 42–104 min at 2 min steps gives maximum positive gain at **0 min offset and 72 min**. This scan was written after viewing the early series. Use exactly the same grid for the reserve and pooled comparisons. Keep all observations, coverage and nuisance columns fixed to the nominal windows when varying the pulse. The gain uses the neighboring-difference scale per sector, a common fitted amplitude and no extra adjustment for correlated errors. Its maximum serves to locate the shape, not to estimate detection significance.

The S33/34 prediction remains the original phase and duration with about 108 ppm recovered for the white dwarf or about 130 ppm for the neutron star. No adjustment to the larger early height. Report the same prescribed scores and retain both sectors regardless of outcome.

## S33/34 and the last two seasons · before retrieving full frames

S33 and S34 give +253 and +90 ppm over 15 events each. The pooled reserved signal is +171 ppm. Its off-phase scatter is 50 ppm, but its **110 ppm half-sector jackknife** makes it 1.55 scales. All 59 short-cadence events together give +190 ± 60 ppm (3.15 scales). Thus the original strong-case gate **failed** at both thresholds, even though the single highest pooled diagnostic gain is at 0 min and 72 min and no same-phase control is as large. The reserve free maximum alone is at −12 min and 48 min. Sector 34 changes sign without rotation terms. The observed early height may be inflated by noise or a surface wave.

Retrospective check on these data only so far. Fit each contact independently as a step plus a local slope, requiring 65% coverage on either side and retaining complete pairs. Across half-windows 10, 15, 20, 25 and 30 min the mean of the two signed jumps is +155, +130, +170, +186 and +168 ppm. At 25 min it is +200 ppm entering and +172 ppm leaving (sign reversed on exit). This is a check on sharp edges in the same photons. No additional detection count.

**Remaining independent prediction.** Use MAST TESSCut 15×15 fields for S61 and S87. Use a fixed 3.2 pixel circular aperture about the target WCS with the outer pixels (r ≥ 5.5) as a median sky estimate. Adopt quality zero, finite, positive total flux. If crowding or scattered light is severe report it. No choice by the pulse score. Check radii 2.5 and 4 pixels and fit source positions. Apply the original fixed analysis and 25 min edge check without tuning, no delay adjustment from earlier observations. At cycles ~500–1,000 the period error alone is ~4–9 minutes, so also report shifts about the ephemeris. Separately refit the 120 s and 20 s products and use S33/34 to test the extraction on known photometry. Positive confirmation strengthens a candidate. Neither those checks nor these follow-up sectors can reverse the original gate failure.

## Retrospective audit and disposition · 28 December 2026

**Suggestive lead.** The independent X-ray phase, repeat in the second pair and two sharp edges warrant a new observation. The two strength gates still fail. The positive rise in the reserved pair is compatible with a real pulse and with unlucky sampling of stellar structure. Every analysis below uses the original clock or is labeled as a sensitivity check.

### Coverage and timing

| Sector | Cycles with centers between retained endpoints | Rejected for coverage | Primary / SAP (ppm) |
|---|---|---|---:|
| 6 | −464 to −451 | none | +247 / +206 |
| 7 | −449 to −434 | −442 | +175 / +191 |
| 33 | 10 to 26 | 18, 26 | +253 / +254 |
| 34 | 28 to 43 | 35 | +90 / +111 |

The 63 centers exclude inter-sector gaps, including −450 and 27. The verifier prints before, inside and after counts and the disposition of each center. Omitting whole sectors gives 169–225 ppm. Adjacent differences imply 484–492 ppm single-cadence noise, but the uncertainty is governed by block scatter. The last reserved half-sector deletion leaves +272 ppm versus +101 dropping the latter half of S33. With few windows left, the rotation nuisance fit itself becomes less stable.

At elapsed cycle n the approximate timing scale in days is hypot(0.001, 0.000006 × (n + 0.25)), ignoring unknown covariance. About 4.3 min in S6, 1.5 min in S34, 12.5 min in January 2027. A contemporary X-ray epoch would help. Use several hours including baseline on both sides and extend the scheduled coverage by at least half an hour on each side of the predicted window. Orbital travel time is of order 18 s. Small eccentricity can shift conjunction relative to half an orbit by ~2 P e cos(ω)/π, or 1.4 min at e cos(ω) = 0.001. Perturbing the period by −6 or +6 microdays gives +174 or +156 ppm. Moving all centers by −10, −5, +5 and +10 min gives +67, +139, +137 and +75 ppm.

The reported X-ray totality is shorter than first-to-last contact. [Mereghetti et al.](https://arxiv.org/abs/1304.1653) discuss an extended emitter and [Krtička et al.](https://arxiv.org/abs/1909.12631) discuss wind absorption. Holding mass, projected axis and stellar radius fixed, using 4,311, 4,836 and 5,361 s for a point crossing implies inclinations 84.49°, 85.33° and 86.50°. A simulated white dwarf gives +108, +109 and +110 ppm in its corresponding box but +108, +71 and +31 ppm in the frozen short box. The predicted jumps at the frozen contacts are +102/−102, +52/−52 and +3/−3 ppm respectively for an ingress directed up and egress down. The 4,836 s case assumes a symmetric extended emitter. A wind can move absorption outside the optical limb. No unique optical crossing time follows.

### What the controls mean

Across the original 150 surviving phase offsets, no pooled amplitude exceeds +142 ppm. The same-phase rank is 1 of 151 including the target. With independent choices of offsets by sector the counts at or above the measurement are 0, 2 and 0 out of 32,768 for early, reserved and pooled data. Maximizing over each possible sector event count gives absolute upper bounds of +208.7, +184.6 and +196.2 ppm, respectively. The early zero count is mathematically forced. The pooled statistic approaches its support limit. Neither randomization samples an unknown coherent orbital feature. No quoted tail probability follows.

For each control phase, add the finite-source white-dwarf waveform at that phase to the actual four sectors, repeat every half-sector deletion and keep the unmodified phase scatter as a minimum uncertainty. Median estimator response +107.54 ppm (range +107.34 to +107.79). Of 150 trials, 149 are positive, seven reach the observed amplitude and seven pass the four-scale cut. Zero pass that cut before injection. The expected physical signal is therefore difficult to establish here even if present.

### Could a variable surface or irradiation do this?

The accepted local windows use 1,489, 1,583, 1,616 and 1,611 samples. Their 14 or 15 cubics and 11 sine/cosine pairs give 78 or 82 nuisance columns. Propagating a smooth −563 and −3,661 ppm cosine at one and two times the orbital frequency through exactly these windows returns +0.055 ppm. This rules out simple tidal leakage on the assumed waveform only.

The tenth rotation harmonic and eleventh orbital harmonic have frequencies of 7.124 and 7.107 cycles/d. The beat takes 62 d, longer than either pair. Replacing the cubic with degree 2 or 4 gives +183 or +191 ppm, allowing 16 rotation terms +188, and extending each window to ±2 durations +173. Omitting rotation gives +176 overall but the sign flips in S34. Jointly fitting the whole sector with independent two-day quadratics, a linearly evolving 16-harmonic rotation series, a finite-source pulse and 4, 8, 15, 20 and 30 orbital harmonics gives 1.71, 1.35, 1.67, 1.80 and 1.68 times the white-dwarf prediction. Off-phase scatter spans 0.44–0.50 in those units. At order 8 S34 alone is negative. A flexible stellar model can absorb real pulses or leave unmodeled harmonics.

The 25 min contact test uses 58 complete pairs. Entering and exiting signed jumps are +134/+266 ppm early and +263/+85 reserved. The largest two-edge mean away from conjunction is +104 ppm pooled, with 40 ppm scatter. Width was explored after seeing the data. The reserve free-fit gain of 19.94 at −12 min and 48 min barely improves on 17.87 at 0 and 72. These are nominal reductions in squared residuals scaled by adjacent differences, without a trials or covariance correction.

Rigoselli et al. give X-ray luminosity ~1.3 × 10³² erg/s. The star intercepts ~0.5%, or ~4 × 10⁻⁸ of its ~4,400 solar luminosities, for isotropic irradiation and complete absorption. This bolometric argument disfavors simple heating as the cause of a narrow jump. It does not model the optical spectrum, directed radiation, the accretion flow or rotating surface structures.

### Retrospective test with a matching view of the rotating star

A fixed harmonic series may miss an evolving spot. As a different control, subtract the mean light one surface rotation before and after each 120 s timestamp. This cancels any stable waveform as well as a linear evolution at fixed rotation phase. Each reference is displaced by 207 min from its own foreground crossing. Interpolate only across gaps shorter than 1.5 cadences, require both reference views and reapply the original coverage rule, local cubic and box, without harmonic regression. Repeat two surface turns away. All of these checks reuse the same four sectors.

| Turns each side | Accepted | S6 / 7 / 33 / 34 (ppm) | Early / late | Combined | Scatter across phases / delete half-sector / sector / season |
|---|---:|---|---|---:|---|
| 1 | 46 | +356 / +318 / +112 / +204 | +337 / +158 | +243 | 50 / 47 / 56 / 89 |
| 2 | 35 | +263 / +201 / +257 / +111 | +228 / +181 | +202 | 83 / 65 / 38 / 24 |

Half-sector deletions remove raw timestamps before rematching, including any use as a reference. The two-season jackknife has one degree of freedom. The fixed surface signal cancels, but curvature in its evolution, orbital variations and neighbor light can remain. Crucially, on the same 46 crossings **without** subtracting the comparison views we get +242 ppm without rotation terms or +186 ppm with 11 harmonics. The change from the headline therefore depends on sampling and modeling. White-dwarf and neutron-star templates give +111 and +133 ppm with either lag for a 4,311 s crossing. Neither the high measured rise nor the small phase scatter in this additional analysis replaces the failed original gates.

A repeat [TESSCut footprint query](https://mast.stsci.edu/tesscut/api/v0.1/sector?ra=102.01955&dec=-44.31620) for the optical coordinate returned only sectors 6, 7, 33, 34, 61 and 87. No newer covered sector was available in that service.

### Pixels and later visits

The 20 s S33/34 products give +196/+65 ppm, pooled +129 ± 76 over 31 windows, and +167/+57 ppm signed contact jumps. The 600 s full-frame extraction gives +218/+35 ppm. Both reuse earlier photons. In S61, the source center falls at CCD row 2049.95 beyond the active row 2048. The median aperture sees 3,416 electrons/s versus ~66,000 in S33/34. At 3.2 pixels the fit gives +53 ± 636 ppm, and apertures 2.5 and 4 give −370 and +184. Moving the center by ±10 min gives +910 and −289. Contacts give −87 and −517 ppm. In S87 the nominal center is at row 2055.16 and the aperture has no stellar data. These are failed coverage checks.

For the four 120 s target pixel products regress each pixel on quadratic pointing corrections and four orbital harmonics together. Remove the pointing part. Apply the original projected pulse weights pixel by pixel. Shift the positive map of the ellipsoidal term within 2.6 pixels as an empirical image template. Compare single-source models using the covariance of 150 off-phase maps, shrunk 20% toward its diagonal. Use a nonnegative amplitude common to all sectors or one per sector. The scores are reductions of a weighted sum of squares. The covariance and template are estimated from the data and the template can include a rotating or blended component.

| Template offset from target | Fitted ppm | Common gain | Free gain |
|---|---:|---:|---:|
| Target | 156 | 30.7 | 43.1 |
| 37.3″ variable | 1 | 0.01 | 3.6 |
| ~70″ | 29 | 10.2 | 17.6 |
| ~66″ | 8 | 1.7 | 9.3 |
| 23.0″ | 71 | 23.5 | 50.5 |
| 19.8″ | 44 | 8.2 | 18.0 |
| 6.1″ | 124 | 24.1 | 38.6 |
| 4.5″ | 146 | 30.7 | 41.7 |
| 3.8″ | 140 | 26.6 | 41.9 |

At 5% shrinkage even the common gains are 43.8 vs 42.9 for target and 23″ neighbor. Its Gaia DR3 RP magnitude is 15.07 vs 8.49. A 190 ppm total rise would take roughly an 8% intrinsic change if both stars contributed all their RP light. TESS has a different bandpass and aperture losses. These specific rival positions do not exhaust possible blends. The DR4 37″ variable and HD 49798 each have only one G transit inside the predicted foreground window. Gaia cannot verify this pulse. [Hipparcos 32602](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=I/239/hip_main&HD=49798) has 121 observations at 0.010 mag scatter. Uniform sampling would put just four inside totality, far short of sensitivity to 190 ppm.

### Priority is unresolved

Searched 28 December by HD 49798, HD49798, RX J0648.0−4418, RXJ0648, TIC 170203297, Gaia 5562023884304074240 and position 102.01955°, −44.31620°. VizieR [VSX 235261](https://www.aavso.org/vsx/index.php?view=detail.top&oid=235261) already lists HMXB+ELL and 1.54764 d. Use the newer X-ray ephemeris. Gaia DR4 lists variability, RUWE 0.772. Checked the [indexed SIMBAD identification](https://simbad.idia.ac.za/simbad/sim-id?Ident=%40934296&Name=HD++49798&submit=submit), but could not retrieve the full history. OpenAlex initially throttled requests. A successful retry for “HD 49798” OR “RX J0648.0-4418” across 29 November–29 December 2026 returned one record, [Gaia in Technicolor II](https://arxiv.org/abs/2611.41828). This metadata search alone cannot resolve priority for the TESS pulse test.

Mereghetti et al. (2011) also searched for optical pulsations at the spin period, a different test. The arXiv name search returned 28 records. Reviewed the X-ray [timing](https://arxiv.org/abs/1105.6227), [spin-up](https://arxiv.org/abs/1603.01505), eclipse and NICER papers, wind and atmosphere studies, 2024 review and [Jeffery & Ramsay](https://arxiv.org/abs/2609.02314), including the optical null and Schaffenroth et al. in preparation. The same TESS light was already studied. No comparable published narrow positive-pulse fit was identified in the material retrieved. The star is a persistent source with no reported major X-ray luminosity change across ~30 years in Rigoselli et al. A full optical outburst history remains unverified.

Repeated name and self-lensing searches over 28 November–28 December. Recent arXiv hits included [Kawahara et al.](https://arxiv.org/abs/2612.16695) and [Rowan](https://arxiv.org/abs/2612.19298) on other targets. The Zenodo name hit was an [evolution calculation](https://doi.org/10.5281/zenodo.2598588). Checked the 21 recent name or self-lensing results, with no direct match to this measurement. Unavailable work prevents any priority claim.

A short observational note would need an independent optical light curve through multiple predicted contacts and a better treatment of the wind and surface map. An accurate null below the predicted range with contemporaneous timing would challenge this interpretation. A variable signal tied to spin phase, wavelength or a different source would redirect it.
