# A neutron star came back into view a minute later than expected

**Established · The X-ray eclipses of AX J1745.6−2901 drifted relative to the published timetable.** In spring 2024 the neutron star emerged from behind its companion about ten seconds early. By late 2025 it was about a minute late. XMM-Newton measured a 77-second shift. We then predicted what a second telescope should see. NuSTAR measured 67 seconds on different eclipses.

**Inconclusive · Is the orbit still shrinking at the published rate?** The original test failed. Two telescopes can time the same physical change accurately and still be fooled about its cause. Both see the stars through gas that can move the apparent edge of an eclipse. The strongest evidence against a simple replacement period comes from seven earlier eclipses. Extend the recent pattern back to 2019–20 and it misses every one by more than three minutes.

Why it matters · If the published shortening were steady, this binary would be losing orbital period hundreds of times faster than gravitational radiation alone predicts. The [38 measured reappearances and all rejected windows](contacts.csv) give observers a way to test that inference across separate episodes of mass transfer. They also show why a narrow exposure scheduled from either clock can miss the transition.

![Two telescopes track a shift from early to late eclipses. The changing X-rays are centered on AX J1745.6−2901. Seven earlier eclipses still follow the published prediction.](eclipses.png)

*Read A from left to right. Zero means on time by the published shrinking-orbit prediction. The orange line uses only XMM-Newton in 2024–25. B subtracts the sky before emergence from the sky after it, averaged over 21 NuSTAR events. The circle is the 30″ aperture, the cross a nearby transient. C shows two of those returns in ten-second bins. D changes the reference to the 2015 period held fixed so the long-term curvature is visible. Recent points there are half-year medians. Bands and error bars are defined below.*

## What the second telescope had to predict

The test concerned the **change in arrival time**, not a minute added to each 8.35-hour orbit. Positive numbers mean the end of an eclipse arrived late. The two calendar ranges were chosen from XMM before timing NuSTAR. We required two NuSTAR eclipses per endpoint, both medians within 30 s of −10 and +65 s respectively, and a rise above 30 s.

| Observatory | March–April 2024 | August–October 2025 | Change | One vote per observation |
|---|---:|---:|---:|---:|
| XMM-Newton pn, discovery | −9.3 s (5) | +68.1 s (3) | +77.4 s | +71.9 s |
| NuSTAR A+B, independent | −11.9 s (2) | +55.1 s (7) | +67.0 s | +66.5 s |

A 15 s shared seasonal offset and a 5 s timing allowance at each endpoint give a **22 s** scale for a difference, rising to **43 s** for 30 s seasonal shifts. These are sensitivity scales for interpreting the measured drift as orbital motion. The two telescopes share the possible astrophysical offset. Combining their errors as independent would exaggerate the evidence for an orbital change.

Across **31 distinct eclipses in 24 observations** from 5 July 2023 to 7 October 2025, the five half-year medians run −17, −10, +5, +39, +56 s (2, 8, 3, 8, 10 eclipses). For 21 with a clear disappearance too, the disappearance shifted +74 s and the midpoint +70 s between the same endpoints. Widening a symmetric eclipse alone would move its two edges in opposite directions.

## What was known and what changed

| Source | Earlier result | Comparison here |
|---|---|---|
| Maeda et al. (1996), ASCA discovery, and [Hyodo et al. (2009)](https://arxiv.org/abs/0809.1278) | 30,082 ± 29 s in 1994, then 30,063.76 ± 0.14 s with Suzaku and Chandra | The same eclipsing X-ray binary. The 1994 point still has exceptional leverage. |
| [Ponti et al. (2017), Tables 1–2](https://arxiv.org/pdf/1511.02855) | 30 eclipses through 2015. Period 30,063.6292 ± 0.0006 s in 2015, derivative −4.03 ± 0.27 × 10⁻¹¹ s/s. Hard-state returns averaged ~29 s early. | 7/7 accepted returns in 2019–20 within 27 s of their clock. In 2023–25, 17/31 outside ±30 s. |
| [Schaefer (2025)](https://doi.org/10.3847/1538-4357/add925) | Historical measurements concentrated in three groups | Two later episodes added. A quadratic fit still depends on the single ASCA epoch. |
| [Tanaka et al. (2026)](https://doi.org/10.1093/pasj/psag027) and [Matsunaga et al. (2026)](https://doi.org/10.3847/2041-8213/ae8907) | XRISM saw four returns in February 2024, period 30,063 ± 2 s. The later absorption study used 30,063 s. | A local period that precise cannot resolve a shift of ~0.04 s per orbit. The multi-season timing baseline can. |

**Priority unresolved.** This is an independent archival measurement. The eclipses, outbursts, gas and state-dependent jitter were known. The [research record](JOURNAL.md) gives the searches, chronology, failed Chandra check and retrospective tests.

## Methods and error budget

**Selection.** We took every public XMM, Chandra and NuSTAR pointing in the [defined Galactic-centre cone](roster.csv) from 2023 to the 29 December 2026 cutoff. The source is CXOGC J174535.6−290133 at 17h45m35.64s, −29°01′33.89″. The earlier extension was targeted separately. Repeated cameras never add independent eclipses.

| Sample | Coverage | Retained |
|---|---|---:|
| XMM pn | 9 observations, 11 windows. One March 2025 window misses the bright core. | 10 |
| Chandra ACIS | 14 observations, 14 windows. Narrow subarrays missed the active source. | 0 |
| NuSTAR | 44 observations. Of 60 possible windows in 36 observations, [25 in 19](intervals.csv) had sufficient good time around the forecast in both modules. Two faint and two truncated returns failed. | 21 |
| XMM MOS | 22 simultaneous camera windows, 12 pass. A check on pn. | 0 added |
| September 2019–December 2020 | 6 targeted pn and 2 qualifying NuSTAR contacts, plus 2 partial NuSTAR windows logged. | 5 + 2 |

**Timing.** Starting at BMJD 57114.66871 TDB we predicted return number N after P N + ½ P Ṗ N² seconds using Ponti's values. We converted spacecraft TT to TDB and applied the Earth's projected light travel time. Omitting the spacecraft orbit leaves <0.6 s, below the one-second grid and the 5 s floor. We used 2–10 keV pn/MOS in 40″, 2–8 keV ACIS in 8″ and 3–10 keV NuSTAR in 30″ with simultaneous good time. In each 1,300 s window the [estimator](clocks.py) scans ±360 s for a sustained upward step in the Poisson count rate. It requires ≥180 s exposure each side, ≥36 of the central 40 s, a doubling of rate, twice-log-likelihood gain ≥50 and a near-peak timing span ≤80 s. The downward step is sought separately 1,419 s earlier.

**Calibration.** With the approximate phase known and search centres deliberately displaced, all five benchmark pn events matched published returns within 3.6 s. Of 1,092 injected transitions per brightness, 1,062 at full rate, 1,026 at a tenth and 635 at a fortieth passed within 20 s. The complete rule accepted 0/91 displaced historical windows, 0/177 modern pn and 0/261 NuSTAR controls. Repeated windows share observations. These counts measure performance in the sampled conditions, not a universal false-alarm probability.

**Uncertainty.** Panel A uses the largest of 5 s, a quarter of the span within four likelihood-score units and the shift with half the aperture radius. The fits add one shared 15 s offset per calendar half-year and one across the current episode, then repeat at 30 s. The orange band propagates the fitted period and epoch together. D includes the 15 s seasonal allowance in the bars. The gray band adds Ponti's marginal parameter errors linearly because their joint covariance is unknown. It excludes future gas motion. The straight historical band propagates the historical measurement and season errors. C uses approximate Poisson bars on rates normalized by each fitted jump.

## Why the original clock test failed

The question was whether the published shrinking orbit predicted the modern returns better than a steady orbit fitted to the same earlier timings. The required improvement was 9. Both predictions use the same covariance within a row, including both clocks' extrapolation uncertainties. The score is a weighted sum of squared timing mismatches. Smaller is better. The final column doubles the assumed seasonal and episode shifts.

| Steady comparison, fixed before the new data | Shrinking score | Steady score | Steady − shrinking | At 30 s |
|---|---:|---:|---:|---:|
| All 30 historical returns, quoted weights | 48.03 | 47.54 | −0.49 | −4.92 |
| Same, extra 15 s in historical weights | 48.37 | 58.74 | +10.37 | −2.12 |
| Historical XMM only, quoted weights | 47.82 | 40.85 | −6.97 | −6.25 |
| Historical XMM only, extra 15 s | 47.86 | 38.61 | −9.25 | −6.85 |
| Period held at its 2015 value | 48.84 | 39.12 | −9.73 | −7.43 |

One alternative weighting clears 9 only under the smaller error allowance. None supplies robust evidence for continued shortening. The scores compare forecasts, not odds for competing physical mechanisms.

| Physical quantity | Result and limits |
|---|---|
| Recent apparent period | 30,063.657 ± 0.007 s using all 31. Half-year medians give 30,063.658 ± 0.012 s or 30,063.655 ± 0.020 s under the larger allowance. About 40 ms longer than the instantaneous forecast near the mean cycle. |
| Long-term derivative, exploratory | All 68 returns give (−3.13 ± 0.36) × 10⁻¹¹ s/s, χ² 90.95 on 65 degrees of freedom. Omit the 1994 ASCA point and it becomes (−0.77 ± 0.96) × 10⁻¹¹. With 30 s offsets and no ASCA it becomes (+1.01 ± 1.75) × 10⁻¹¹. |
| Binary scale | At an assumed Galactic-centre distance of 8 kpc (~26,000 light-years), take a 1.4 solar-mass neutron star and a 0.4–0.8 solar-mass companion. A circular orbit gives separation 2.53–2.71 solar radii and relative speed 368–394 km/s. A 70 s shift corresponds to 26,000–28,000 km of travel. |
| Orbital energy loss | For those masses gravitational waves alone give Ṗ from −0.58 to −1.09 × 10⁻¹³ s/s, versus the published −1.27 milliseconds per year. Mass transfer and [magnetic braking](https://arxiv.org/abs/2206.04025) matter if the larger change is secular. |

## What could overturn the interpretation?

1. **Moving gas or a changing X-ray source is the strongest rival.** The 2025 September pn jump was fainter and harder. But by April 2025, when its spectrum and count rate still resembled spring 2024, the median return had already moved 50 s. Both edges move together. Gas can still displace them together. [Dust scattering](https://doi.org/10.1093/mnras/sty869) also alters the light curve.
2. **Confusion or timing bias.** Eleven NuSTAR outer rings show a step too. In the difference images every aperture centroid falls within 8.3″ of the target. The mean rise is 2.56 counts/s there versus 0.12 at MAXI J1744−294. Selecting harder photons moves individual returns by ≤6 s. A 45 s camera disagreement in September is real and documented in the journal. Reprocessing the spacecraft timing and images should precede precision orbital inference.
3. **A temporary period change.** Fitting only 2024–25 pn predicts the independent NuSTAR events to 10.9 s RMS versus 38.8 s for the published curve. That line fails the earlier episode by 194–226 s. A period step, a longer wobble or a source-state displacement could imitate a short stretch of drift. Another outburst with both limbs and spectra through a state transition could separate them.

[Reproduce the analysis and figure](REPRODUCE.md) · [Timing ledger](contacts.csv) · [Calibration and decisions](JOURNAL.md)

## External Handoff

1. Gabriele Ponti and the INAF Brera XMM-Newton team could compare the 38 returns with their original event-level timing procedure.
2. Kaya Mori and the NuSTAR Galactic Center team could check the clock corrections, point-spread wings and MAXI contamination.
3. Kojiro Tanaka and Kai Matsunaga's XRISM teams could time the 2024 and 2025 contacts alongside absorption-line changes.
4. Nathalie Degenaar's Swift Galactic Center monitoring team could place the shifts against outburst states and identify the next bright interval.
5. A continuous sequence through a state change is decisive. A prompt reversible shift would favor gas. A common, persistent drift in both limbs across states would strengthen the orbital case.
