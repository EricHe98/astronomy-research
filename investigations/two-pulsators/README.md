# Weighing two stars that both keep time

In one point of light about 3,340 light-years away, one set of pulses arrives early while another runs late. Four years of Kepler measurements show the two stars taking turns on the near side of their orbit. Gaia measured the tiny sideways motion of their combined light. **Together the two observations put the stars in KIC 9598448 at about 1.7 and 1.5 times the Sun’s mass.**

Years later, **TESS saw the same five pulses run early or late as predicted for KIC 9598448**. In 2019 one set arrived about half an hour ahead of the other, relative to their average timing. In 2021 the order reversed. That test failed for the second pair.

**Probable · KIC 9598448.** Allowing the full working noise floor gives 1.54–1.89 and 1.35–1.65 solar masses (central 68% of a sensitivity experiment). **Suggestive · KIC 4471379.** The same method gives about 1.9 and 1.8, but a shallower tilt could make both much heavier. Those ranges depend on two stars supplying the clocks and the light. No spectrum here separates both sets of absorption lines.

Murphy and colleagues discovered the timing signals. Gaia DR4 already reports both sky orbits. The contribution here is to combine the two projected sizes with the orbit’s tilt, measure both masses without choosing a primary mass from a stellar model, and test when that works. **Priority unresolved.** This is a measurement of known binaries.

![For each binary, Kepler pulse delays move in opposite directions. Later Gaia positions follow the early binary prediction more closely than the single-star prediction. Projected orbits show the center of light moving much less than either star. TESS later recovered the opposing delays for only the first pair.](orbits.png)

**Reading the figure.** Each dot in A measures one oscillation mode over 12 days. Straight clock drifts are removed. The curves use the published orbit. In B, each purple point is a later Gaia visit excluded from the early fit. The diagonal predicts its motion along Gaia’s particular scan direction. A single star would sit on the dashed line. C shows one possible orientation with the published periastron argument fixed. The plus sign marks the center of mass. The dashed ellipse is the much smaller path that Gaia sees. In D, each dot compares one mode in one TESS sector with the older Kepler prediction, after subtracting separate means. A clock that keeps perfect time without orbital motion would sit at zero.

## What the measurements add

| Source | KIC 9598448 | KIC 4471379 |
|---|---:|---:|
| [Murphy et al. 2014, Fig. 7](https://arxiv.org/abs/1404.5649) | — | Two pulsators, 961 ± 12 d |
| [Murphy et al. 2018, Table 3](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/MNRAS/474/4322/orbits2) · period, projected light times | 1,471 +20/−18 d, 832.8 and 952.6 s | 965.2 ± 2.5 d, 589.0 and 632.6 s |
| [Gaia DR4 orbit](published.csv) · period, inclination | 1,437 ± 53 d, 73.57 ± 1.85° | 966.2 ± 5.2 d, 124.86 ± 1.82° |
| Gaia DR4 `nss_masses` · adopted primary, allowed secondary (M☉) | 1.81, 0.17–2.23 | 1.96, 0.45–2.46 |
| **Our sky fit** · inclination, axis of the light centroid | 74.93°, 0.302 mas | 124.04°, 0.318 mas |
| **Our masses** · primary, secondary (M☉) | **1.67, 1.46** | **1.91, 1.78** |
| Same clocks with Gaia’s published tilt (M☉) | 1.71, 1.49 | 1.97, 1.83 |

Gaia’s `ORBITAL_M1` entries give no single secondary mass. The allowed catalog bounds and our error experiments have different meanings. Both Gaia fits use the same scans. Their agreement checks the reduction. The independent measurement is Kepler’s timing. Inclinations of 124° and 56° give the same mass.

## Physical interpretation

| Quantity | KIC 9598448 | KIC 4471379 |
|---|---:|---:|
| Mass ratio, secondary / primary | 0.874 | 0.931 |
| Minimum masses if edge-on (M☉) | 1.51 + 1.32 | 1.09 + 1.01 |
| Relative semimajor axis, Earth–Sun distances | 3.71 | 2.95 |
| Fitted parallax, raw inverse distance (no zero-point or distance-prior correction) | 0.977 mas, 3,340 ly | 0.598 mas, 5,450 ly |
| Combined absolute G, ignoring extinction | 1.43 | 1.16 |
| Secondary share of G light, two possible signs | 38% or 55% | 30% or 66% |
| Component velocity semiamplitudes (km/s) | 12.4 and 14.2 | 13.7 and 14.7 |

The clocks give the mass ratio even when the two stars look equally bright. The more massive star travels the smaller orbit. Knowing the masses lets stellar modelers test whether two stars of a common age can make the observed pulses and share of the light. For example, simple light proportional to mass to the fourth power gives secondary fractions of 37% and 43%. That works better for the first pair. Evolution, color and extra light could all change it. This scaling never enters the mass solution.

## Methods and error budget

We used **all 24** published double pulsators and 1,986 usable Gaia rows for 23 matches. Of 13 primary periods ≤1,500 days, four passed the sky prediction. The 11 longer orbits cover less than a cycle in Kepler. One passed the numerical gates but failed the physical orientation check. [Every decision](decisions.csv) includes misses. A [retrospective catalog comparison](published.csv) covers the full roster, including one unmapped star. Gaia gives seven main-table orbits, one multiple-orbit entry and two acceleration fits. The fraction passing measures neither binary prevalence nor the fraction with reliable published clocks.

1. **Predict the sky.** Fit position, proper motion and parallax to the first three quarters of Gaia crossings. Add four sky coefficients multiplying the two Kepler orbital coordinates at the published period, eccentricity and periastron time. Predict the final quarter [without refitting](forecast.csv). Gain is the reduction in weighted squared errors compared with one star. Require >25 early, >0 later and >40 across all dates. Each crossing gets its internal error plus 0.15 milliarcsecond (mas) in quadrature.
2. **Recover the tilt.** The ratio of singular values of the sky coefficient matrix is |cos i|. A separate fit fixes the published periastron direction. The absolute node and which side is brighter remain ambiguous. If the two projected orbital sizes in light-seconds are x₁ and x₂, the true relative size in AU is (x₁ + x₂)/(499.005 sin i). Cube this and divide by the period in years squared for total solar masses. Split that mass with q = x₁/x₂. The light centroid moves through the relative orbit multiplied by |secondary light fraction − q/(1+q)|.
3. **Check both clocks.** Remeasure Kepler mode phases, including possible reflections above the sampling limit. For the figure require residual scatter below 0.15 radians, a retrospective display choice. Using median delays at thresholds from 0.12 to 0.25 changes the first pair to 1.65–1.71 and 1.42–1.55 M☉ and the second to 1.93–1.98 and 1.76–1.86. These checks share Kepler photons. We retain the published axes. In KIC 4471379 even the two clean positive-delay modes span 539–626 s.
4. **Propagate errors.** Vary all six timing inputs using their asymmetric errors and refit the full sky model in 2,048 draws. Compare 91-day residual blocks with a more pessimistic experiment adding the entire independent crossing error. We lack Murphy’s joint timing posterior and do not propagate a full Gaia calibration covariance. Neither experiment covers every correlated error. [Calibration and sensitivity tests](JOURNAL.md) include correlated orbital inputs, semester deletions, scan harmonics, extra acceleration and a forced annual orbit.

| Test | KIC 9598448 | KIC 4471379 |
|---|---:|---:|
| Early / later / total gain | 49.5 / 33.2 / 69.7 | 81.8 / 37.4 / 112.3 |
| Cost of fixing periastron direction | 0.01 | 0.03 |
| Advantage over acceleration / annual orbit | 66.8 / 62.3 | 105.1 / 107.4 |
| Residual cost / degrees of freedom | 4.09 / 81 | 4.48 / 82 |
| Mass ranges with observed block scatter (M☉) | 1.61–1.74, 1.41–1.52 | 1.75–2.11, 1.61–1.99 |
| **Full noise floor, 16th–84th percentiles** | **1.54–1.89, 1.35–1.65** | **1.45–2.64, 1.34–2.46** |
| Full floor, 2.5th–97.5th percentiles | 1.48–2.31, 1.29–2.03 | 1.25–5.29, 1.16–5.01 |

The adopted floor is large compared with the residuals. The 0.15 mas allowance was chosen before fitting, not inferred from the stars. Actual residual RMS is 0.034 and 0.035 mas. Keeping just the internal errors changes the residual costs to 62.4/81 and 75.7/82 and changes the folded tilts by less than 0.4°. Gains are screening scores, not formal significance. Doubling that floor puts both below the full-sample threshold. The first pair meets the goal of better than 25% typical precision under the working floor. The other misses. For mock orbits at the measured sizes, actual dates and rounded tilts, the nominal 68% intervals captured the tilt in 164/256 and 175/256 trials. This checks the tilt conditional on exact timing orbits over only 1.29 and 1.96 Gaia cycles. Near face-on tests on benchmarks failed badly. The upper tails deserve particular caution.

## Could all five pulses come from one star?

Before retrieving TESS brightnesses, we [specified a second-spacecraft test](JOURNAL.md#new-cross-instrument-test-specified-before-tess-flux-retrieval). Each star should carry all its oscillations along the same path. Subtracting the two groups’ delays should therefore erase the orbital signal if the pulses all come from one star. We kept the Kepler frequencies, signs and published orbits, allowing a different constant phase for each mode.

| TESS timing check | KIC 9598448 | KIC 4471379 |
|---|---:|---:|
| Pipeline sectors / observing campaigns | 7 / 4 | 6 / 3 |
| Typical timing miss, two clocks vs no delay (RMS minutes) | **2.2 vs 11.8** | 6.7 vs 6.6 |
| Difference between groups, two clocks vs one light path (RMS minutes, additional check) | **1.5 vs 23.3** | 6.4 vs 3.7 |
| Best signed orbital sizes in seconds, fixing orbit shape | −910 and +954 | −812 and −684 |
| Signs and sizes predicted from Kepler | −833 and +953 | −633 and +589 |

**KIC 9598448 passes.** All five modes prefer the predicted changes. The two signs survive dropping any observing campaign, allowing slow drifts and adding two more sectors from TESS images. **KIC 4471379 fails.** Its predicted delay swing is only nine minutes per mode over the sampled dates, versus about thirty for the first pair. The TESS data actually fit better with all five pulses on one path. Intrinsic pulse changes, crowding or a wrong mode assignment could explain the disagreement. We use neither TESS fit to revise the masses.

## What could overturn this

**First, the wrong clocks.** Beating modes can mimic orbital delays. A single star with reflected sampling frequencies can even appear to supply two clocks. That risk costs us a mass for KIC 2571868. The two featured pairs retain multiple modes with each sign after explicitly testing the reflected frequencies. A common light path should cancel when we subtract the two sets of delays. Instead the remaining scatter is 1,238 and 761 seconds. Subtracting the published two-star prediction leaves just 68 and 76 seconds. Grouping by sign was retrospective, so this is a consistency check. A resolved velocity orbit contradicting either projected size would supersede these masses.

**Second, a third source of light.** A stationary companion or unrelated star can dilute the motion. Variable contamination or another orbit can also change its shape. Neither featured pair has a second Gaia DR3 source within 4″, and dropping semesters or adding scan terms moves the tilts by at most 2.2°. The Gaia spectra do not establish two moving line systems. If absorption strength traced G light and the measured velocity were a simple light-weighted average, its slope against relative velocity would have magnitude 0.083 and 0.180 respectively. The measured slopes are −0.36 and −0.54 (54 and 637 of 4,096 block flips as extreme). Neither clears a five-target correction. Different line strengths, template selection and blending prevent a clean velocity confirmation.

**Third, weak or misleading predictions.** KIC 6509175 has strong velocity support for an orbit but fails the astrometric residual test. KIC 8264543 shows how the error allowance affects selection. The combined gain is 34.5 against a required 40, but 628 with internal errors alone. Gaia reports a 314.06 d orbit at 69.72 ± 2.84°, close to our 68.28°. We preserve the miss without rejecting the binary. The [journal](JOURNAL.md) keeps both. The strongest practical follow-up is high-resolution spectroscopy at opposite velocity extrema for KIC 9598448.

[Offline replay and data sources](REPRODUCE.md) · [Selection, nulls and prior work](JOURNAL.md)

## External Handoff

1. Simon Murphy’s pulsation-timing group could check the mode assignments and supply the full timing covariances.
2. The Gaia non-single-star team could test the sky solutions with CCD covariances and the rejected joint-fit diagnostics.
3. The Mercator/HERMES team could obtain spectra near opposite velocity extrema for both pairs.
4. Look for two sets of lines moving in opposite directions with the amplitudes tabulated above.
5. Agreement would test both masses. A different ratio or a drifting third set of lines would require a new model.
