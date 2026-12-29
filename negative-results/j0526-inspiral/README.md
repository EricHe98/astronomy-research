> **Why this stopped** — The pre-registered Pan-STARRS test could not separate orbital shrinkage from a 15-year wobble.<br>
> Precise timings could test a pure wobble. Distinguishing shrinkage plus a wobble needs a longer record.

# J0526+5934 · Probable apparent speedup if the brightness pattern stays stable

Two stars orbit each other in 20½ minutes. Gravity stretches the bright one, so we see its broad side twice per orbit. **Its brightness peaks show a gradual shift in timing.** With ground telescopes alone, the apparent orbital period shortens by about **0.16–0.21 milliseconds per year** across our two main timing models. Small shifts accumulate into minutes over a decade.

[David Jiménez Alba](https://doi.org/10.5281/zenodo.25387193) already reported this effect in Gaia and ZTF. Here, **46 measurements on 20 nights in 2010–2015** recover a wave predicted before we opened those Pan-STARRS data. Only 36 predate the first Gaia visit at BMJD 56904.32. The other ten overlap Gaia in time. The ground surveys let us take Gaia out of the timing fit entirely. The two analyses still share ZTF. That makes a mismatch between Gaia and ZTF alone an unlikely explanation. Priority for this extension remains unresolved.

**The original test failed.** The early light could not decide whether gravitational radiation is shrinking the orbit or motion around another body changes the distance the light travels. The ground-only rate is a separate retrospective measurement. Letting the surveys differ in phase almost doubles its uncertainty. Aperture photometry with independent phases gives only weak support.

![The early brightness wave, ground timing residuals, independent velocities and sensitivity of the measured rate](timing.png)

*A uses the frozen forecast, with data and predictions averaged at the same observation times. B–D use later fits. The broadest error bar in B belongs to the sparse, mostly far-red first eight measurements. The blue and dotted purple curves overlap for much of the record. C uses [Lin et al.'s released measurements](https://doi.org/10.5281/zenodo.8074854), with exposure smearing removed for display. The velocities distinguish the two halves of the orbit, which look nearly alike in brightness. They cover too little time to measure the speedup by themselves.*

## What the observations decide

| Question | Evidence | Assessment |
|---|---|---|
| Was the wave visible before Gaia? | The 36 strictly earlier points recover 0.925 times the forecast. None of 32,768 nightly randomizations matched their projection of 4.71. | **Established** recovery at the predicted phase, retrospective date cut |
| Does the apparent period change without Gaia? | With one common phase, allowing a rate lowers χ² by 39.4. With separate phases the improvement is 17.7. Removing each observing season in turn keeps the rate negative in both fits. | **Probable** under a stable waveform within each survey |
| Can we weigh the stars from that change? | A 15-year wobble alone comes within 2.3 χ² of the ground quadratic. A smaller wobble together with gravitational radiation also fits. | **Inconclusive** physical decomposition |

This matters for a future comparison with the space gravitational-wave observatory LISA. A period change driven by gravitational waves measures a specific combination of the two stellar masses. Published estimates disagree enough that their predicted changes differ by almost a factor of two. Assigning every second of the observed drift to gravity could give a precise but misleading mass.

## What was known

Rates below are orbital period derivatives in **10⁻¹² seconds per second**. Negative means shorter. The orbit lasts twice as long as the dominant brightness cycle.

| Work | Reported result | Comparison here |
|---|---|---|
| [Ren et al. 2023](https://doi.org/10.3847/1538-4365/aca09e) | ZTF short-period variable and candidate compact binary | Known target throughout |
| [Lin et al. 2023, TMTS §4.5](https://arxiv.org/abs/2303.18050) | A 10.3-minute light cycle on 18 Dec 2020, with Keck and GTC supporting a 20.5-minute orbit | We use the velocity crossings to test phase. The discovery predates this work. |
| [Kosakowski et al. 2023](https://doi.org/10.3847/1538-4357/ad0ce9) | 1,230.37467 ± 0.00007 s. Predicted −8.25 ± 2.88 from radiation and −8.66 ± 3.03 with tides | The [first preprint](https://arxiv.org/abs/2307.00645v1) quoted −11.6 ± 2.3. The published paper deferred a measurement. |
| [Lin et al. 2024](https://doi.org/10.1038/s41550-023-02188-2) | 20.5062426 min, hot subdwarf interpretation | Their 0.36 + 0.735 solar-mass fit gives −6.69 for point masses |
| [Rebassa-Mansergas et al. 2024](https://doi.org/10.1051/0004-6361/202449519) | Visible mass 0.26 ± 0.05 solar masses, favoring an extremely low-mass white dwarf | 0.26 + 0.71 predicts −4.86. Their ULTRASPEC epoch agrees with our ground clock within 2.2 s. |
| [Jiménez Alba, 18 Dec 2026](https://skydex.org/gaia-ztf-j0526-5934-moderate-chirp), unreviewed | Gaia + ZTF over 11.07 years, −7.001 ± 0.474, seasonal scatter estimate 0.926. Relative drift gives −3.96 ± 1.34. | Our Gaia + ZTF refit gives −6.84 ± 0.92. The new comparison is Pan-STARRS + ZTF over 15.64 years. |

## Methods and the failed prediction

We searched three benchmark binaries without supplying their periods. All three recovered an orbital frequency or its double and transferred from ZTF to Pan-STARRS within 10 s on a fixed-lag scan. The target's period and previous rate were known. We fitted 93 Gaia DR4 G visits and 1,033 clean ZTF DR24 g/r exposures, then [locked five forecasts and the scoring code](https://github.com/EricHe98/astronomy-research/commit/547a84bcbe71cc7029bd42420ea462dbadd5e9ee). There was one target and one withheld dataset.

We modelled exposure-integrated sinusoids at one and two cycles per orbit, with separate brightness zero points and amplitudes. For each forecast we averaged likelihood over 8,192 joint timing and shape draws including a 10 s transfer allowance. We fitted one nonnegative strength outside that average and one constant per Pan-STARRS filter. **Gain** is twice the log of this average likelihood relative to constant brightness. Bigger is better. These values include prediction uncertainty and differ from the χ² improvements after refitting.

| Forecast | Gaia + ZTF χ² | Pan-STARRS gain | Fitted scale |
|---|---:|---:|---:|
| Changing period, fitted | 931.59 | 48.59 | 1.02 |
| Steady orbit | 1,087.02 | 40.84 | 1.13 |
| Steady orbit plus 15-year light delay | 929.98 | 47.52 | 1.07 |
| Rate fixed at −4.86 | 945.47 | 49.93 | 1.05 |
| Rate fixed at −8.14 | 937.61 | 45.49 | 0.98 |

The changing period needed to beat **both** main rivals by at least 9 and keep the same advantage after deleting each season. It gained **7.75 and 1.07**. Removing one season reversed the latter comparison. Even when a changing clock generated the data, only 320 of 1,024 simulations cleared both numerical thresholds before the deletion test. The two fixed rates were physical comparisons, never extra chances to pass.

## Retrospective ground measurement and errors

We estimated offsets and scatter on each early exposure with 131 other stars of comparable brightness. We refitted individual measurements in barycentric time, never the plotted timing bins. A quadratic phase term permits either sign of period change. One fit requires the main brightness wave to line up across surveys. The second lets Pan-STARRS, ZTF g and ZTF r each have their own phase. Both fit the weaker once-per-orbit wave freely. The quoted errors combine local fit covariance and the full delete-one-season covariance in quadrature. This measures sampling sensitivity and can count some noise twice. Model choice is a further uncertainty.

| Data or assumption | Apparent rate | What changes |
|---|---:|---|
| ZTF alone | −4.59 ± 3.21 | Weak constraint before adding the old light |
| **Pan-STARRS + ZTF, shared phase** | **−6.65 ± 0.98** | χ² 864.68 / 1,058 degrees of freedom versus 904.08 / 1,059 at zero rate |
| **Separate survey and ZTF filter phases** | **−5.14 ± 1.81** | χ² 862.06 / 1,056 versus 879.71 / 1,057 |
| Every Pan-STARRS filter also free | −5.20 ± 2.20 | Each early filter has only 6–17 readings |
| Omit Pan-STARRS z, y / earliest eight | −6.63 ± 1.05 / −6.50 ± 1.24 | Shared phase. Earliest six are all y |
| Aperture flux, shared / separate phases | −6.25 ± 1.28 / −4.10 ± 2.44 | Larger empirical scatter, same photons |
| Ground, separate phases + linear ZTF drift | −4.56 ± 3.33 | Relaxing waveform stability weakens the inference |
| Ground, all filters free + linear ZTF drift | −4.59 ± 3.32 | Consistent with zero |
| All three surveys, shared phase | −6.85 ± 0.83 | Includes Gaia again |
| All three, free phases and linear ZTF drift | −4.07 ± 2.69 | Time-variable survey offsets can erode the measurement |

With separate phases the Pan-STARRS wave leads the mean of ZTF g and r by **60 ± 43 s** (aperture photometry, 99 ± 46 s). The benchmark shifts were +5, +10 and −1 s, arguing against a global clock error. In the shared-phase fit Pan-STARRS contributes only χ² = 7.19 for 38 conditional degrees of freedom. Its errors appear conservative. The red steady curve in B actually fits a **reversed**, nearly absent Pan-STARRS double wave (−0.0039 mag), so its early timing has little physical meaning.

In the separate-phase test, 80 of 32,768 sign flips of whole seasons under the steady model matched the observed improvement after refitting both clocks on a grid. This is a conditional check of symmetric seasonal residuals at the known period. It gives no search-wide probability. A local slope test gave weak evidence with tied phases because the steady solution almost erased the early double wave. [The journal](JOURNAL.md) reports both results.

## Physical scales and an independent check

| Quantity | Value and assumption |
|---|---|
| Gaia DR4 source | 282679289838317184, G = 17.584. Parallax 1.0064 ± 0.0642 mas gives roughly 3,240 light-years by inversion. |
| Ground orbital period | 1,230.374753 ± 0.000062 s near BJD(TDB) 2459000.5. The fitted double-wave minimum is 194.6 ± 5.6 s before that reference. |
| Visible star and separation | Literature fits span 25,480–27,330 K and 0.065–0.070 solar radii. The three mass pairs imply separations of 170,000–186,000 km. |
| Velocity mass function | 0.257 ± 0.007 solar masses from the published 558.3 ± 4.8 km/s semi-amplitude for a circular orbit |
| Chirp mass if radiation alone drives the shared-phase rate | 0.441 (0.401–0.479) solar masses at ±1 quoted error. A 5% tidal enhancement would give 0.428. This inference fails if the clock includes an appreciable light delay. |

Neither proposed stellar pair includes an ordinary magnetically active cool star capable of driving a standard Applegate cycle. Galactic acceleration of order 2 × 10⁻¹⁰ m/s² gives a period derivative of order 10⁻¹⁵ s/s, far below the apparent trend.

Using only the ground solution to predict the phases, the measured velocity crossings differ by −2.4 ± 4.0 s in seven GTC spectra and +1.6 ± 21.7 s in six Keck spectra, with another ≈4.4 s of shared prediction error. The two Lijiang brightness offsets are −3.1 ± 11.2 s and +7.5 ± 8.1 s. These independent observations check phase near 2022–23. **No velocity measurement here reaches back to 2010.**

## What could overturn this?

The largest risk is a slowly moving brightness pattern. The independent spectra anchor one part of the baseline, while the old light is sparse and has no simultaneous velocity anchor. A disagreement between fresh velocity crossings and brightness minima would call the orbital interpretation into question. Repeated, precise timings could also show the bend changing direction. Around January 2029 the ground quadratic and the pure 15-year delay predict offsets of −180 ± 25 and +21 ± 51 s from the same reference. That 201-second gap is an optimistic comparison. A detached pair should radiate even if it also has a third companion.

### What an observer could distinguish

The table gives the predicted time of the **same double-wave minimum** under each model, in barycentric modified Julian days (TDB), on 1 January 2027 and 1 January 2029. Errors are one standard deviation in seconds within each model. These are times at the Solar System barycenter. Convert to the telescope’s clock before scheduling and cover multiple cycles.

| Ground fit, intrinsic rate in 10⁻¹² s/s | 2027 BMJD ± seconds | 2029 BMJD ± seconds | Ground χ² |
|---|---:|---:|---:|
| Shortening alone, fitted | 61406.012737 ± 14 | 62137.009614 ± 25 | 864.68 |
| Pure 15-year delay, zero rate | 61406.013598 ± 32 | 62137.011940 ± 51 | 866.96 |
| −4.86 plus delay | 61406.013105 ± 25 | 62137.010498 ± 41 | 863.23 |
| −6.69 plus delay | 61406.012926 ± 24 | 62137.009966 ± 40 | 863.23 |
| −8.14 plus delay | 61406.012786 ± 23 | 62137.009547 ± 40 | 863.74 |

Allowing a 15-year delay alongside the three mass-based rates leaves the 2029 predictions **76 seconds later, 30 seconds later or 6 seconds earlier** than shortening alone. The last two are well inside forecast uncertainty. The mixed models have an extra fitted parameter, and these predictions share data. Agreement with the shortening forecast could reject this particular pure wobble without establishing a chirp mass.

[Offline replay and data dictionary](REPRODUCE.md) · [Methods, controls and priority record](JOURNAL.md) · [Numerical evidence](evidence.json)

## External Handoff

Thomas Kupfer’s LISA verification-binary group could assess the timing model for J0526+5934.<br>
The ULTRACAM and HiPERCAM teams could time both minima through several consecutive orbits.<br>
Pair rapid photometry with phase-resolved spectra on the same nights.<br>
Record absolute exposure midpoints and report arrivals in BJD(TDB), with a goal of 5 s precision.<br>
Repeat in a second season to test the bend and the phase of the velocity crossings.
