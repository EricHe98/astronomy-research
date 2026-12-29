# TOI-1338 b · Four late crossings of a moving star

**Established measurements · probable timing offset · inconclusive planet mass**

A planet about eight times Earth's radius circles two stars. To predict when it will block the brighter one, you have to predict where **both** the planet and that star will be. A second planet tugs on the system too. In 2025 TESS saw four crossings. Their fitted centers came **34–58 minutes later** than [Wang & Liu’s 2024 forecast, Table 3](https://arxiv.org/pdf/2404.18415). June alone clears the timing threshold for that forecast, which adopted ESPRESSO velocities. Alternative velocity fits put the same crossing up to an hour and a half apart. September is sensitive to scattered light.

Other astronomers saw the delay first from the ground. Chris Stockdale reported a late March entry. Rick Schwarz reported late December entry and exit in South Africa and Chile. We recover those shifts in their public observations. Our contribution is the complete TESS season, a comparison with those independent edges, and a test of how much the timing can tell us about the planet’s mass. **Priority remains unresolved.**

The most useful result for an observer is a warning about scheduling. Missing an hour can lose most of the information at one edge of a crossing. Extending every future prediction by an hour is unsafe too. The rival orbits disagree about how the delay should evolve.

![Four TESS crossings, timing residuals against the published forecast, and the two December contacts from Las Cumbres](transits.png)

*In A, the dashed curve has the published time and duration at the measured depth. In B, the dots carry measurement errors and the shaded bars show the separate forecast errors. Crosses mark primary stellar eclipse residuals against our earlier ESPRESSO-based fit. C uses the supplied regressors (comparison-star counts in South Africa, air mass in Chile), Δχ² = 50.34. For each clock the sites share a fitted depth. The simpler time slopes used for the main comparison give 9.43. The two sites did not see the whole transit individually.*

## What TESS timed

Times are BJD TDB minus 2,457,000 (BTJD). The original Table 3 subtracts **2,455,000**. Our midpoint is the instant of closest projected approach in a moving-star template. The moving star accelerates. Averaging first and last contact instead shifts the four fitted centers by −2.7, +2.8, −3.3 and +1.0 min, far short of an hour. The uncertainties in the last column combine the forecast and measurement in quadrature. One part per thousand (ppt) is 0.1% of the light.

| 2025 sector | Published BTJD ± min | TESS BTJD ± min | Duration, predicted → measured (h) | Depth (ppt) | Minutes late |
|---|---:|---:|---:|---:|---:|
| Mar · 89 | 3744.4534 ± 15.0 | 3744.47735 ± 9.3 | 7.84 → 8.03 ± 0.39 | 3.18 | +34 ± 18 |
| Jun · 93 | 3836.9195 ± 19.0 | 3836.95974 ± 9.3 | 7.39 → 7.39 ± 0.39 | 2.91 | **+58 ± 21** |
| Sep · 96 | 3932.7322 ± 26.4 | 3932.76431 ± 32.7 | 10.00 → 8.92 ± 0.70 | 3.27 | +46 ± 42 |
| Dec · 98, separate test | 4025.5927 ± 22.9 | 4025.63130 ± 9.3 | 6.31 → 6.49 ± 0.39 | 3.06 | +56 ± 25 |

We [froze three predictions](https://github.com/EricHe98/astronomy-research/commit/3833fb606f4685665e689ebe4bab14ab8ba5657f) before opening the season. An initial 35-day product filter missed two unusually long sectors. We [registered December separately](https://github.com/EricHe98/astronomy-research/commit/7c3bc62a2d64c339bb1e9255310bfaf8410b4504) after seeing the first three outcomes and checking December coverage, before inspecting its flux. The December center was 56 minutes late with less than one minute of spread across accepted extractions. Its two-sided marginal probability under the forecast is 0.025, or 0.098 counting four opportunities.

June gives 2.74 standard errors, two-sided Bonferroni-adjusted *p* = 0.0185 over the three original tests or 0.0247 over all four. This tests only the internal marginal errors of Table 3, treated as Gaussian. Wang & Liu adopt their ESPRESSO-only velocity solution in §3. With the same early observations, June forecasts span **92 minutes** across the three velocity choices below. The June result cannot reject the wider family of orbits. Adding another 12 minutes of unmodeled uncertainty would lose the three-test threshold. The common forecast covariance is unavailable. **Four positive signs do not give four independent detections.** The March-to-June interval is 23.5 minutes longer than predicted, with uncertainty up to 36 minutes allowing arbitrary correlation of the two published predictions.

**Does the delay depend on the transit model?** We let the start and end of each dip move separately, without specifying the planet’s speed or the brightness pattern on the star. Averaging those two edge times gives delays of **31, 57 and 56 minutes** in March, June and December. All 18 choices of light curve, local baseline length and transition width give 56–60 minutes in June. The September entry hits the search boundary. This retrospective check uses the same photons. Only the ground observations below change telescope.

## Independent ground check

[Las Cumbres Observatory data on ExoFOP](https://exofop.ipac.caltech.edu/tess/target.php?id=260128333) were tested after [recording the comparison](https://github.com/EricHe98/astronomy-research/commit/cd801ea19ead9b68a318f503af304a7055ba9f72). Positive Δχ² below means the published clock fits worse than the TESS clock. Depth is free and nonnegative. Each site gets its own linear baseline and a 0.5 ppt noise term shared within 30-minute blocks.

| Visit | Original observer’s report | Our check |
|---|---|---|
| Dec 2024 · SAAO + CTIO | [Schwarz](https://exofop.ipac.caltech.edu/tess/get_file.php?id=1014585) reported entry ~43 min late. [Chile](https://exofop.ipac.caltech.edu/tess/get_file.php?id=1014596) missed the exit. | No TESS coverage. Nominal-duration profile peaks at +42 min, but a quadratic baseline changes the optimum to −38 min. Inconclusive. |
| Mar 2025 · SAAO | [Stockdale](https://exofop.ipac.caltech.edu/tess/get_file.php?id=1029137) reported entry 32 min late. | Δχ² = 6.66 for the TESS time and duration, 8.78 at equal durations. |
| Dec 2025 · SAAO | [Schwarz](https://exofop.ipac.caltech.edu/tess/get_file.php?id=1082530) reported entry ~46 min late. | Δχ² = 7.74. |
| Dec 2025 · CTIO | [Schwarz](https://exofop.ipac.caltech.edu/tess/get_file.php?id=1082541) reported exit ~85 min late with little baseline after exit. | Δχ² = 3.10. The exit alone constrains the center poorly. |

Both December sites prefer the later clock. In the joint linear fit the published-time dip reaches the zero-depth boundary. Its best fit is just a line at each site, versus a 1.42 ppt dip at the TESS time. With a shared depth the joint gain is **9.43**, or 8.17 at equal durations. It ranges from 2.50 doubling the correlated floor to 50.34 using the observers’ auxiliary regressors. The direction is more credible than any particular significance. These are comparisons of two fixed predictions, not a χ² detection test with one degree of freedom. A single contact by itself cannot measure a duration and midpoint separately.

## Can the timing weigh the planet?

**Inconclusive.** We refit three published orbital families using the same earlier light-curve procedure and the corresponding spectrograph data. They fit those past crossings almost equally well. The numbers below compare each forecast with the first three new events, in sector order. The last column is a retrospective fit adding all four TESS events.

| Velocities used | [Wang & Liu](https://doi.org/10.3847/1538-3881/ad4a60) mass of b (Earths) | Our frozen forecast relative to Table 3 (min) | Predictive χ², 3 times | Updated local mass of b (Earths) |
|---|---:|---:|---:|---:|
| Combined | 6.5 ± 1.9 | +24, +84, +96 | 7.44 | 6.6 ± 1.5 |
| ESPRESSO | 11.3 ± 2.1 | −9, −9, −10 | 7.54 | 11.2 ± 1.8 |
| HARPS | 3.3 (+2.8/−2.1) | −58, −6, −14 | 15.37 | 4.0 ± 2.1 |

The full predictive score includes the log determinant, which accounts for forecast width. ESPRESSO edges out the combined fit by only 0.80 in −2 log density. Drop March or use formal velocity errors and the combined fit wins. Tripling the regularization scales brings the three timing χ² values to 4.63, 4.12 and 4.37 after convergence checks. The updated mass errors are conditional local curvature scales. They do not include the disagreement between solutions or constitute an independent mass determination.

| Physical quantity | Prior work | What the timing adds |
|---|---|---|
| Two stars · 14.61 d, ~1,320 light-years from inverse Gaia DR3 parallax (2.475 mas, no binary correction) | [Sebastian et al.](https://arxiv.org/abs/2402.06449) measured 1.098 ± 0.017 and 0.307 ± 0.003 solar masses. [Maxted et al.](https://arxiv.org/abs/2406.04204) give radii 1.32 and 0.309 solar, primary temperature ~6,030 K. | Seven later primary eclipses agree with the earlier ESPRESSO-based clock within 1.1 min. The mass measurements also favor its stellar parameters, using overlapping spectra. |
| Transiting planet b | [Kostov et al.](https://doi.org/10.3847/1538-3881/ab8a48) discovered the planet. Wang & Liu give ~7.7 Earth radii and an osculating period near 95.4 d. | Moving-star crossings lasting ~6.5–9 h in 2025. A constant 95.4-day interval is inappropriate. |
| Outer planet c | [Standing et al.](https://arxiv.org/abs/2301.10794) found a ~215 d velocity signal, minimum mass ~65 Earths. | Local updated periods 211–216 d. A refit with zero outer mass leaves timing χ² ≥56 for 13 crossings versus 2–15 with both planets. Fits have different constraints. This is a stress test, not new discovery evidence for c. |

## Methods and strongest objections

* **Could TESS itself be late?** The stellar eclipses argue against an hour-scale clock error. Pixel difference patterns for the four transits align with the stellar eclipses within 0.21 TESS pixel. Weighting pixels by the eclipse image moves the June center by 2.4 min. This uses the same transit photons. The two ground sites change telescope, band and extraction.
* **Could scattered light move an edge?** Yes, especially in September. We measure 8.92 h against 10.00 h predicted. The sky-regressed depth of 4.53 ppt narrowly fails the 4.5 ppt cut. The corrected light curve moves that center by 32.5 min, and one of ten nearby stars passes the broad screen 237 min after our target. We include that extraction spread. June and December have no flagged points in the accepted fits. No June or December field control passes.
* **How are times measured?** Search a fixed ±0.32 d grid, then fit a limb-darkened transit plus quadratic continuum with a robust loss, free time, depth and width. Integrate the exposure, allowing the projected speed to change. The nine published crossings were recovered without supplying individual times to the optimizer. Of 135 injected transits in real blank intervals, 114 passed. Use the larger of calibrated scatter, inflated formal error and accepted extraction shifts, then add common seasonal errors. [Journal](JOURNAL.md) gives cuts, failures and the S30 rejection.
* **Could a different orbit explain the shift?** Yes. We integrate Newtonian four-body motion from the published Jacobi elements, correct for light travel and fit 161 unflagged velocities, primary eclipse times, planet times and durations. Each solution is regularized around published marginal values that reuse old data. We lack the original joint posterior. Heavy-tailed forecast errors, a change of waveform or a solution outside these neighborhoods could weaken the timing discrepancy. A new jointly fitted velocity and light-curve solution is needed before revising the mass.

## Provisional observing windows

These are **midpoints only**, in BTJD (BJD TDB minus 2,457,000). The wider range spans the local ±2 standard errors of all six updated fits and has no guaranteed coverage. For each site convert the barycentric time to local observing time, allow half the transit duration on both sides and add baseline. Wang & Liu supply the durations. The December 2026 row preserves an elapsed forecast for comparison with any later data release.

| Date | Published center | Range of updated centers | Wider planning range | Duration |
|---|---:|---:|---:|---:|
| 2026 Dec 28 | 4403.1374 | 4403.106–4403.204 | 4403.046–4403.255 | 6.7 h |
| 2027 Mar 31 | 4495.8436 | 4495.855–4496.000 | 4495.715–4496.059 | 10.0 h |
| 2027 Jul 5 | 4591.6908 | 4591.752–4591.840 | 4591.674–4591.939 | 7.9 h |
| 2027 Oct 5 | 4684.1435 | 4684.204–4684.342 | 4684.124–4684.473 | 7.3 h |

[Reproduce the measurements and figure](REPRODUCE.md) · [Frozen forecasts](prediction.json.gz) · [Measurements and controls](test.json.gz) · [TESS windows](windows.npz)

## External Handoff

1. Mu-Tian Wang and Hui-Gen Liu could compare the four centers with their joint posterior samples.
2. Veselin Kostov’s NASA Goddard team could refit the individual crossings with the full binary light curve.
3. The BEBOP team at Birmingham could test whether new velocities separate the competing mass solutions.
4. Rick Schwarz and Chris Stockdale could check the LCO baseline choices against their original reductions.
5. The TESS Follow-up Observing Program could prioritize both edges of a future crossing. A return to the old clock would weaken a persistent-delay interpretation.
