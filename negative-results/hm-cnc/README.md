> **Why this stopped** — None of three forecasts for a changing orbital speedup passed all the timing tests. The 2024 X-ray pulse still came early against both published cubic clocks.<br>
> Simultaneous helium-line velocities and optical and X-ray timing over several seasons could tell a moving hot spot from a changing orbit.

# HM Cancri · The 2024 X-ray pulses arrived ahead of two published forecasts

Two white dwarfs circle each other every 5 minutes and 22 seconds. Their orbit is getting faster. The harder question is whether the speedup is easing as one star feeds the other.

**Established pulse timing.** In late 2024 NASA's NICER telescope saw the pulse **20 seconds early** compared with a forecast from earlier X-rays and **7 seconds early** compared with a forecast from visible light. Both comparisons use cubic phase models, which allow the speedup to change. We align the clocks on earlier NICER data. With our early-data errors, those differences are about two prediction errors and one, respectively. The first could approach four using the published clock precision, whose full covariance is unavailable. November and December agree within half a second. They share one telescope and count as one campaign.

**Suggestive long-term trend, inconclusive cause.** The timing record still leans toward a decline in the rate of acceleration. But **none of the three changing-acceleration forecasts passed all the planned tests**. They did better in 2022–23 than in 2024. Munday’s models predict the slowdown of the speedup should intensify near turnaround. That would put pulses later than a continuation of the same trend. The 2024 discrepancy points the other way.

The X-ray pulse peaks when the patch of hot gas comes into view. If the impact spot moves just 12° around the star, its light can peak 11 seconds earlier with the same orbital clock. That is the scale of the **10.8 ± 5.3 s** shift between April 2022 and late 2024 relative to the optical forecast. The uncertainty includes both the X-ray measurements (3.9 s) and uncertainty in how the optical clock evolves (3.5 s). A third star could also change the light travel time. Measuring the helium lines from the two stars alongside the pulses would help separate the explanations.

![Two white dwarfs with an illustrative gas stream, the two NICER pulse profiles, four later timing tests, the combined timing record and the independent ZTF optical check.](pulse.png)

*The gas stream is schematic. A uses the same fold for both campaigns and shows photon errors. B shows the published clocks after an early X-ray alignment, with approximate one-standard-error bands for each forecast. Points include campaign scatter. In C each series has its own fitted zero, and the shaded bend includes year-deletion uncertainty. D compares fixed predictions aligned on the early ground observations. Its horizontal bars give coverage, including gaps. Errors are per interval, with a common early zero uncertain by 4.7 s.*

## What the observations add

| Earlier work | Prior measurement | This test |
|---|---|---|
| [Roelofs et al. 2010](https://arxiv.org/abs/1003.0658) | Keck helium lines establish the 5.4-minute orbit. | Use the pulse as an orbital tracer, with a possible moving light source. |
| [Strohmayer 2021, Table 1](https://doi.org/10.3847/2041-8213/abf3cc) | Chandra and NICER through 2020 gave a frequency second derivative of −8.95 ± 1.40. | Applying a similar seven-harmonic statistic to our ACIS and NICER profiles gives −8.27 through 2020. Extending it through 2024 gives +0.92, extremely sensitive to the endpoints. |
| [Munday et al. 2023, Tables 2, 3 and C1](https://arxiv.org/abs/2211.09834) | Optical timing gave −5.38 ± 2.10. Their separate digitization of earlier X-ray timings gave −9.41 ± 1.42. | Regrouping the optical timings by night gives −5.06 ± 2.08. A new X-ray reduction with instrument offsets gives −3.45 ± 3.14, using the larger year-deletion uncertainty. |
| [Seto 2023](https://arxiv.org/abs/2307.09739) | A wide companion can mimic the bend. | A 100-year light-travel orbit fits the combined data as well as a cubic. |
| [Aldred 2026](https://doi.org/10.5281/zenodo.24270632) | A budget based on adopted masses and published decay. | The test here uses later photon arrival times. |

Frequency second derivatives are in 10⁻²⁷ Hz/s². A negative value means the orbit is gaining frequency more slowly. **Priority unresolved.** This is an extension of a known effect. See the [history and search limitations](JOURNAL.md#history-and-priority).

## Timing test

We used 43 positive-exposure Chandra and NICER visits from 2001–24. A search from 150 to 700 seconds [recovered the pulse](JOURNAL.md) at 321.49 s. In our recorded commit sequence, [the design](https://github.com/EricHe98/astronomy-research/commit/d3333d78d469d4777b6c31576a2fd57942e41f82) and [numerical forecasts](https://github.com/EricHe98/astronomy-research/commit/b3a11dd4aa4d86c9383e2c10ab2629cd1ee19cd5) precede the 13 later NICER visits in the analysis. The optical observations used for comparison end about 44 days before the first reserved campaign.

We converted spacecraft time to barycentric TDB, accounted for uneven exposure in 64 phase bins, and timed the first Fourier component. This times the crest of a fitted sinusoid. In 2024 it falls at 88.7 s on the optical fold, versus 80.5 s for the maximum with a second harmonic and 59.8 s with seven. Visits separated by gaps over 30 days count as separate campaigns. The clock with a steady rate of frequency increase gives a quadratic phase. Letting the rate change gives a cubic. Each printed model gets just a constant X-ray offset from early NICER. The new X-ray models fit all 16 early campaigns with a shared ACIS, HRC and NICER phase zero. Below, seconds are measured from the aligned optical cubic. Negative means early.

| Reserved campaign | Measured ± total error | Old X-ray quadratic / cubic | Optical quadratic / cubic | New early X-ray quadratic / cubic |
|---|---:|---:|---:|---:|
| April 2022 | +4.17 ± 2.79 | −1.27 / +5.10 | −4.52 / 0 | −4.36 / +2.32 |
| October 2022 | +2.23 ± 2.81 | −1.81 / +6.32 | −5.72 / 0 | −5.55 / +2.86 |
| April 2023 | +1.47 ± 2.80 | −2.50 / +7.75 | −7.16 / 0 | −6.96 / +3.48 |
| Nov–Dec 2024 | −6.63 ± 2.78 | −5.56 / +13.23 | −12.88 / 0 | −12.51 / +5.84 |

The planned rule required a better fit in **both** time blocks, a total gain of at least 9 in squared residuals divided by measurement variance, and acceptable prediction errors. All three cubics lost in 2024. Taking the four dates together, even a constant delay relative to the optical cubic remains compatible with the data (χ² 4.58 on 3 degrees of freedom with correlated clock errors). For the published X-ray pair the cubic also lost overall.

| Quadratic → cubic | Common-error score | With forecast covariance | Including log determinant |
|---|---:|---:|---:|
| Published X-ray | 8.05 → 58.29 | 5.58 → 10.04 | 15.49 → 21.45 |
| Published optical | 32.30 → 8.84 | 12.71 → 7.66 | 22.10 → 18.07 |
| Our early X-ray fit | 30.59 → 21.13 | 8.66 → 7.92 | 18.66 → 19.35 |

Lower is better. The last column penalizes broad forecasts. The papers do not provide full clock covariances. We approximated them from the corresponding early measurements, so these are sensitivity tests. The late-2024 X-ray cubic has 9.8 s of forecast error plus 2.8 s measurement error. Scaling the forecast shape to Strohmayer’s tighter precision gives 4.5 s plus the same 2.8 s. Rounding the printed frequency derivatives can shift the two published cubic predictions by another 1.7 and 0.9 s respectively.

## Independent checks

**An October warning.** October 2022 had nine times the late-2024 X-ray count rate outside the pulse. Our hard-background screen missed it. Dropping October leaves all three forecasts failing the last block. Repeating the full analysis with that screen changes the final residuals from −19.9 and −6.6 s to −20.5 and −7.3 s.

The Zwicky Transient Facility (ZTF) independently sees the pulse in visible light. We [specified this check](https://github.com/EricHe98/astronomy-research/commit/63831cbd434460feb188d8a770f660f681d5fcd9) after the X-ray tests, before requesting the images. All 891 selected cutouts were recovered. Three edge frames failed. Fitting both stars and a local sky on the remaining 888 gives a **13.8 ± 1.0%** semi-amplitude on HM Cnc and less than 1% at both comparison positions.

Against the published optical cubic, the pulse moved **25 ± 14 s earlier** from 2022–23 to 2024–26. That agrees in direction with the X-rays. It also allows no change within two standard errors. The intervals cover different dates and the last includes two years beyond NICER. All three [ground score comparisons](JOURNAL.md#optical-image-check) cross zero when we resample whole nights. The fitted g minus r delays are −12, +21 and −6 s in the three eras. The two bands sample different nights. That spread further limits any inference about the hot spot.

**Did the optical and X-ray pulses move together?** Restricting the comparison to ZTF images within 60 days of a late NICER campaign gives 115 images in 2022–23 and 59 in 2024. The optical fundamental led the X-ray fundamental by 80 ± 11 s, then 82 ± 19 s. The change, **2 ± 22 s**, is too uncertain to distinguish a shared shift from the X-ray spot moving by 11 s. These observations are close in time but not simultaneous.

Five XMM-Newton observations from 2002–16 provide a separate timing record. Allowing one unknown lag for that instrument gives χ² of 7.86 for the new full-span quadratic and 2.76 for the cubic on four degrees of freedom. Both are compatible. These observations test the long gap between instruments and cannot verify the 2024 shift by themselves.

## What the pulse can tell us about the orbit

| Quantity | Measurement or interpretation |
|---|---|
| Identity | HM Cnc, RX J0806.3+1527, Gaia DR3 654879021108862464. G = 20.92. Munday et al. estimate about 1.7 ± 0.5 kpc, roughly 5,500 light-years, assuming a transverse speed of 30 km/s. Their models include a 42,500 K accretor. |
| Period and change | At BMJD(TDB) 55849 the joint fit gives 321.520 s and about 1.15 milliseconds less per year. The strongest gravitational waves would be near 6.22 mHz. |
| Scale | At a total mass of one Sun the centers are about 70,300 km apart, less than a fifth of the Earth–Moon distance. The measured speedup corresponds to a chirp mass of 0.32 Suns **if** gravitational radiation acts alone. Mass transfer changes that inference. |
| Change in the speedup | Combining 62 literature optical nights and 25 X-ray campaigns with five separate phase zeros gives **−4.2 ± 2.1** in 10⁻²⁷ Hz/s². The error comes from removing whole years. The formal fit alone gives ±1.1. |
| Alternatives | With those same zeros, a quadratic gives χ² 97.65 / 80 degrees of freedom, a cubic 83.20 / 79 and a 100-year wobble 83.01 / 79. For an edge-on outer orbit with its phase chosen to maximize the changing acceleration, a 0.017-solar-mass companion would suffice. This is a counterexample, with no evidence for that specific object. |

The joint fit is retrospective and excludes ZTF. A detached pair evolving only through gravitational radiation would have a small **positive** frequency second derivative, about +0.15 in the same units. Growing mass transfer could oppose that acceleration. The similar fits above prevent a unique interpretation.

## What could overturn this?

1. **The pulse moves on the star.** A separate offset for the last campaign fits a −10.5 ± 3.9 s step and takes the inferred derivative from −4.2 to −6.0. Two subdivisions of the same campaign cannot decide between that step and a change in the orbit. Follow the stars directly in spectroscopy.
2. **The instruments time different parts of a changing pulse.** Both halves of NICER's energy range, both detector pools and twice the pulse frequency show shifts between 10.5 and 11.1 s. Sliding the whole April 2022 profile by 11.2 s and changing only its height and baseline fits the 2024 shape (χ² 60.7 / 61). Using individual photon phases in a wider band and only stretches longer than one cycle gives 10.3 s. This supports the measured displacement. It cannot exclude a hot spot moving as a unit.
3. **Early epochs carry too much weight.** Giving ACIS, HRC and NICER separate offsets without XMM or optical data gives +1.2 ± 3.0 instead of −3.4 ± 1.5 with one zero. The sign of that X-ray-only estimate is fragile. [The journal](JOURNAL.md) records the background flare, endpoint leverage and all failed gates.

[Offline replay and archive provenance](REPRODUCE.md) · [Pointing ledger](visits.csv) · [Ground photometry](ztf.csv)

## External Handoff

1. James Munday and the ULTRACAM/HiPERCAM team could test the optical phase with absolute timing through several full orbits.
2. Tod Strohmayer and the NICER team could compare independent event screening with the 2024 timing residuals.
3. The XMM-Newton EPIC team could test both clocks in a long soft X-ray visit with simultaneous fast optical coverage.
4. A Keck/LRIS team could repeat Roelofs’ helium-line experiment. An 11 s phase slip corresponds to about 56–84 km/s near velocity zero crossings for their 260–390 km/s semiamplitudes. Check for changes in the line shapes.
5. A shared shift in the lines and both light curves would support orbital evolution. An X-ray-only shift would favor a moving impact site.
