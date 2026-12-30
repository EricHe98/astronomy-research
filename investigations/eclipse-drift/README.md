# RR Cae’s eclipses arrived 46 seconds late

Every seven hours a red dwarf hides the white dwarf beside it. When we used the 2018–20 TESS eclipses to predict the 2025 ones, **133 eclipses arrived an average of 46.1 ± 4.4 seconds late**. The early clock ran fast by a tiny amount each orbit. Over thousands of orbits those milliseconds added up.

**Established** · The mean interval between eclipses increased by about **8 milliseconds** between the two spans. Timing each edge of the eclipse separately gives nearly the same change. Ground observers had already seen the clock wander. Their measurements through April 2025 and the later TESS eclipses agree on the direction of the change.

**Inconclusive** · The orbit could have changed, or the pair could have moved farther from us so its light took longer to arrive. The new timings alone cannot tell us which, identify a planet or establish a permanent trend. Priority remains unresolved.

**Comparison only** · Our two-star sample also includes DE CVn. [PR #104](https://github.com/EricHe98/astronomy-research/pull/104) already analyzed all five of its TESS sectors and the disputed ground timing. The apparent shortening is **Suggestive** given the earlier analysis’s larger errors. This repeat analysis uses the same photons and provides no further blind test.

![First halves of the late eclipses compared with predictions, timing residuals with the discordant ground date retained, and changes of interval versus published models.](eclipses.png)

**Reading the figure.** The orange line carries the early clock forward. In A and B the small dwarf is disappearing. Each point summarizes 20 seconds of eclipse phase across many different orbits observed with 120-second integrations. Bars show median scatter errors for display. Fits use the unbinned data. The diagram is schematic. C and D show the timing residuals on a common scale. The triangle marks an off-scale ground observation, the open diamond a lower-cadence extension. Ground points are individual published times from 2019 onward, including only the four available rows from Pulley’s 2025 appendix. E and F compare changes of interval, which remove any constant timing offset or constant period error. Blue ranges vary the printed coefficients within their quoted errors. These envelopes show sensitivity only. The open squares repeat the comparison with the earlier DE measurement or larger RR timing errors.

## What changed compared with prior work?

| Earlier result | What this comparison adds |
|---|---|
| [Earlier DE CVn analysis, PR #104](https://github.com/EricHe98/astronomy-research/blob/2616902460b4ee11d142ea30b1247f877aa27bce/investigations/de-cvn/README.md) timed 103 eclipses. Its three season centers give −11.3 ± 7.0 ms on our cycles, or −12.0 ms with curved baselines. | Our wider selection timed 258. The estimates agree within their errors. We retain the larger uncertainty for interpretation and do not combine the two results. |
| [Şimşir et al. 2026, Table 1](https://doi.org/10.55064/tjaa.1937418) give three 2023–24 ground timings for DE CVn. | The June 2023 point is within 6 s of the local TESS trend. Just 13 days later a BAV timing differs from that trend by 426 s. The two 2024 Turkish timings are within 13 s. |
| [Parsons et al. 2010](https://arxiv.org/abs/1005.3958) measured periods of 0.3641393156 d and 0.3037036366 d. [Han et al. 2018](https://arxiv.org/abs/1811.08625) proposed steady shortening at −3.35 × 10⁻¹¹ s/s plus a 28.08 s, 11.22 yr delay in DE CVn. | The **change** between mean intervals is −13.3 ± 3.3 ms under the working error model. Han’s decay alone gives −2.36 ms. With the sinusoid it gives −6.50 ms and the coefficient range spans −18.2 to +3.7 ms. |
| [Pulley et al. 2022](https://arxiv.org/abs/2206.06919) found 17 new DE CVn timings at odds with Han. Their own quadratic coefficient is −1.74 × 10⁻¹¹ d/cycle². | Their quadratic gives −6.74 ms here. Fitting a straight line only to their 17 ground times gives a 2024 forecast about 29 s later than TESS, with an 11 s working prediction error. |
| [Qian et al. 2012](https://arxiv.org/abs/1201.4205) proposed an 11.9 yr signal in RR Cae. [Rattanamala et al. 2023](https://arxiv.org/abs/2109.09397) proposed one 16.6 yr orbit or two orbits of 15 and 39 yr. Their fits include early TESS data. | The primary timing change is +7.76 ± 0.73 ms. Qian’s original equation gives −5.95 ms. The later one- and two-planet fits give +3.98 and +2.04 ms. Varying the latter’s printed coefficients reaches +6.14 ms. |
| [Pulley et al. 2025](https://arxiv.org/abs/2507.06748) already found the RR Cae predictions missed 35 ground timings. They omitted TESS and fitted a quadratic through April 2025. | The later TESS eclipses are 29.5 s later than their printed quadratic. Their ground trend points the same way as TESS. Its late slope is about +8 ms per orbit relative to our reference, compared with +6.82 ms averaged over 2020–25. |
| [Yates et al. 2026](https://arxiv.org/abs/2602.17800), systems 27 and 14, report magnetic energy tests and characteristic scales of 23.1 and 16.4 yr. For DE CVn the first is a baseline estimate. | We measure a local change without assuming either modulation repeats. The short TESS baselines cannot measure those cycles. |
| [Hustad](https://doi.org/10.5281/zenodo.25337517) reported a 0.84 mas ceiling at 11.22 yr. [Wallner](https://doi.org/10.5281/zenodo.24774007) reported RR Cae acceleration of 0.065 ± 0.023 mas/yr². Both are unreviewed. | We ask how large an interval change the sky motion can support at the proposed periods. With correlated errors, Gaia alone does not settle either interpretation here. |

## Methods and results

The denominator is both binaries inside 40 pc in [Baycroft, Triaud & Sahlmann’s Table 4](https://doi.org/10.1093/mnras/stag450). In our recorded commit sequence, [the design](https://github.com/EricHe98/astronomy-research/commit/7fbb0a0) preceded this branch’s measurements and [the numerical predictions](https://github.com/EricHe98/astronomy-research/commit/cb9da31) preceded this branch’s late-sector fits. We recognized the earlier DE CVn overlap after opening this report. All references to reserved data describe this branch’s split only. This tests two named systems. It cannot estimate how often published planets are real.

Use barycentric dynamical days (BJD TDB). A residual is observed time minus the integer-cycle reference, in seconds. DE uses 2452784.554043 + 0.3641393156 E. RR uses 2451523.0485 + 0.303703648 E. In each sector, fit a common center and depth to both contacts, integrating the trapezoidal profile over each exposure. Fix widths from the early data. Fit the local light outside each eclipse separately and downweight large residuals. Count a window if at least one quality-zero measurement lands within 3,860 s. Require both flanks and both inner halves for timing. Data gaps with no coverage do not enter that denominator.

| TESS two-minute sectors in time order | Eclipses timed / windows | Residuals (s) | Working errors (s) |
|---|---|---|---|
| DE CVn 16, 22, 23, 49, **76** | 54/54, 62/63, 49/52, 50/51, **43/45** | −234.27, −244.03, −247.61, −291.52, **−364.44** | 2.97, 3.28, 2.92, 2.97, 3.01 |
| RR Cae 3, 4, 5, 30, 32, **97** | 60/61, 68/68, 79/79, 74/75, 80/81, **133/140** | −0.33, −0.67, −0.82, −2.99, −2.78, **+37.62** | 1.00 each |

The planned DE S16–76 change is **−130.2 ± 4.2 s** and the RR 2020–S97 change **+40.5 ± 1.4 s** against those references. A constant but slightly incorrect period could cause either. So we also compare to a constant period learned from early seasons, with both intercept and slope free. The table below gives the predictions at the actual held cycles. The adjusted column refits only those same two terms for each model. Costs are squared misses in units of combined working variance, conditional on the printed curve. They share observations.

| Target and model | Printed (s) | Adjusted (s) | Adjusted cost |
|---|---:|---:|---:|
| DE constant period | — | −337.8 | 16.4 |
| DE Han decay only | −93.6 | −342.4 | 11.2 |
| DE Han with planet | −57.4 | −351.0 | 4.2 |
| DE doubled curvature with planet¹ | −286.8 | −355.7 | 1.8 |
| RR constant period | — | −8.5 | 112.0 |
| RR one planet | +9.1 | +15.1 | 26.6 |
| RR two planets | −8.2 | +3.6 | 60.9 |
| RR Pulley 2025 | +8.1 | −9.0 | 114.3 |

¹ Han’s printed coefficient also misses the authors’ own table. Doubling it is a retrospective diagnostic, recorded here before refitting S76, also tested in #104. It makes the miss much smaller. The difference between two printed predictions cannot alone disprove the underlying mechanism.

**Error budget.** The constant-period misses are −26.7 ± 6.6 s and +46.1 ± 4.4 s. Each sector uses the largest of contact-fit error, injection floor, four-day and half-sector deletion scatter, reduction and contact shifts. Neighboring sectors in a season share the largest sector error. A shared absolute epoch uncertainty of 1.5 s cancels in interval differences. Treating it as independent each season and allowing a 2.22 s discrepancy in RR’s second extraction raises the interval errors to **3.7 and 1.4 ms**. Injecting into other phases of the same stars shifts DE by +1.3 to +5.4 ms, RR by −0.08 to +0.17 ms. The earlier DE analysis gives an even larger **7 ms** scale. These checks share photons.

## Physical scale

| Quantity | DE CVn | RR Cae |
|---|---:|---:|
| Distance from DR4 parallax | 99.5 light-years | 69.2 light-years |
| White dwarf + red dwarf masses adopted from Han and Pulley | 0.51 + 0.41 Suns | 0.453 + 0.168 Suns |
| Separation for a circular orbit | 2.09 solar radii | 1.62 solar radii |
| Reference interval | 31,461.637 s | 26,239.995 s |
| Early → late interval relative to reference | −23.10 → −36.39 ms | −0.94 → +6.82 ms |
| Apparent constant derivative over the sampled span, in 10⁻¹¹ s/s | −18.9 ± 4.7 | +7.1 ± 0.7 |
| Change in orbital angular momentum if intrinsic, circular and fixed mass | −2.68 × 10³⁷ kg m²/s | +7.33 × 10³⁶ kg m²/s |

The derivative is the equivalent curvature of three seasons, using the working errors. Gravitational radiation would give roughly −2.5 and −1.4 × 10⁻¹⁴ s/s respectively. A steady loss of angular momentum cannot explain RR’s positive change. A magnetic redistribution of the red dwarf’s mass can change the gravitational field, and a moving pair can change light travel time. The [journal](JOURNAL.md) tests the sky motion required, including the unfavorable orientations.

## What would overturn this?

1. **An eclipse shape that fools the clock.** Ingress and egress separately give −15.0 and −11.4 ms for DE, +7.76 and +7.66 ms for RR. Four 2024 ground timings of DE from two teams agree locally. One [2023 measurement](https://www.bav-astro.eu/images/Up_Journal/BAVJ_0096_8_final.pdf) misses the early clock by +408 s. If verified in raw frames, it would challenge a smooth drift through that year.
2. **A change of light path instead of orbit.** A single circular delay at the proposed periods would need at least about 22 light-seconds of projected motion in each system to explain the entire change. Longer or eccentric orbits, multiple companions and variable torques remain open. A reliable secondary eclipse moving oppositely would point toward changing orbital orientation.
3. **A longer cycle turning back.** Further timings could reverse the inferred trends. Neither the disk torque nor the planet interpretation is established. See the [offline replay](REPRODUCE.md) for all tests.

## External Handoff

1. Steven Parsons and the Sheffield ULTRACAM team could time both white-dwarf contacts in several colors.
2. David Pulley and collaborators could compare their full RR Cae time series to the late TESS clock.
3. The BAV Journal observers could check the 2023 DE CVn time against the original exposures.
4. A joint timing and astrometry fit should allow both magnetic variations and an eccentric orbit.
5. Independent seasonal timings accurate to a second would test whether both changes persist.
