# WD 1054−226 · The 23-minute dimming persists but loses step

**Established timing mismatch.** A white dwarf about 118 light-years away shines through a moving screen of debris. In February 2026 the regular part of its dimming still stood out in space telescope data. Its minimum arrived **7.8 ± 0.9 minutes early** on a 23.1-minute cycle, relative to a forecast built from 2019 and 2021. We measure the timing of a repeating wave. No one has identified the same grain of dust in two eclipses.

Could a slightly different period fix the forecast? Two revised clocks were almost tied before we looked at 2026. One predicted the minimum within 14 seconds. The other missed by nearly half a cycle. **The apparent winner then missed ground observations by 9–10 minutes** in March 2024 and June 2025. Letting the wave grow and fade, trying other cycle counts and even allowing a constant delay between telescopes still leaves a poor fit.

**Probable** evolution of the shadow pattern. A model in which a small orbiting body organizes the dust now has two things to explain. Why does the spacing survive seven years? Why can the darkest part of that pattern move so far relative to a fixed timetable? A change in the orbit of the underlying body remains **inconclusive**. Different parts of a stable ring could simply take turns blocking more light. Even when we let the clock change smoothly, models with opposite directions of drift fit almost equally well.

![WD 1054−226 and a schematic dust crossing. The 2026 trough is early. January and March 2024 ground observations peak at different phases. Neither forecast follows all nine timing measurements.](shadows.png)

*The top panels fold light on the same published interval, with zero at BJD 2459000 TDB. Curves show the fitted wave and, in A, the unchanged early mean wave. Bars include dispersion between groups of two long cycles or between ground nights. C shows the nearest minimum, so +11.55 and −11.55 minutes join. Crosses mark the four-sector runner-up at campaign midpoints. D compares retrospective fits, with every campaign allowed its own strength in the single-clock models.*

## What the archives add

| Prior work | What was measured | Test here |
|---|---|---|
| [Farihi et al. 2022, §3.2](https://doi.org/10.1093/mnras/stab3475) | Discovered the complex shadows. ULTRACAM and early TESS gave 25.0213147 ± 0.0000051 h using the 65th harmonic, with a warning about competing cycle counts. | Divide by 65 for 1,385.79589 s. We set the **phase** from early TESS ourselves. All three subsequent TESS sectors miss it. |
| [Robert et al. 2024, Fig. 3](https://doi.org/10.1093/mnras/stae1859) | Recovered the long period in TESS through sector 63. | The long pattern is still visible in sector 100. The decisive test is when its fast component reaches minimum light. |
| [Korth et al. 2026, Table 2 and §5](https://doi.org/10.1051/0004-6361/202558102) | TESS through sector 90. Persistent 23.1 min signal, unusual sector 36. January–March 2024 ground fit 1,385.682 ± 0.018 s, coherence time >170 d in that model. | Our reduction of overlapping ground data gives **1,385.679 ± 0.016 s** on the nearest cycle branch. That agreement covers 54 days. The longer record challenges a single forcing phase in the light. |

The contribution is a forecast test through TESS sector 100 and a ground-based test of the competing clocks. The earlier work already established the recurring spacing. Our Tenerife comparison reuses Korth’s published observations and overlaps two LCO nights. **Priority unresolved** for an equivalent timing analysis. See the [search and design record](JOURNAL.md).

## Methods and timing evidence

We fit the strength and timing of a sinusoid, the simplest regular part of the complicated dimming. A positive cosine coefficient means the star is dimmer at phase zero. Write the fractional loss as *a* cos(2πft) + *b* sin(2πft), with *t* in days after BJD 2459000 TDB. At *f*₀ = 62.3468438291 cycles/day the early vector points to maximum loss at phase 0.33493 ± 0.02204. In our recorded commit sequence, this prediction precedes the three later TESS results. Only sector 100 extends beyond the four published TESS sectors.

| Telescope and epoch | Readings used | Semi-amplitude, parts per thousand | Phase at *f*₀ | Minutes from early prediction |
|---|---:|---:|---:|---:|
| TESS 9 · Mar 2019 | 15,528 | 5.68 ± 1.00 | +0.294 | training |
| TESS 36 · Mar–Apr 2021 | 14,992 | 3.31 ± 0.65 | +0.364 | training |
| LCO · Dec 2022–Jan 2023 | 759 | 6.02 ± 1.41 | +0.308 | −0.6 ± 1.0 |
| TESS 63 · Mar–Apr 2023 | 16,779 | 4.61 ± 0.79 | +0.124 | −4.9 ± 0.9 |
| LCO · Jan 2024 | 3,476 | 4.25 ± 0.67 | −0.010 | −8.0 ± 0.9 |
| LCO · Mar 2024 | 2,241 | 3.89 ± 0.71 | −0.294 | +8.6 ± 0.9 |
| TESS 90 · Mar–Apr 2025 | 16,492 | 4.22 ± 1.04 | +0.014 | −7.4 ± 1.2 |
| LCO · Jun 2025 | 655 | 3.54 ± 0.67 | −0.387 | +6.4 ± 1.0 |
| TESS 100 · Feb 2026 | 15,695 | 7.08 ± 0.67 | −0.002 | **−7.8 ± 0.9** |

**Space.** Of 94,529 two-minute SPOC rows, 80,273 passed individual quality checks. We dropped 787 more from short cycles and fitted **79,486** readings with separate offsets and slopes per quarter of a 25 h cycle. We integrated the wave over each exposure. We used the largest uncertainty from measurement noise and scatter grouped by one, two or three long cycles. The forecast adds phase uncertainty and the published period allowance in quadrature. These terms are shared across dates. They are conditional on a cycle count and do not include alternative clocks. The timing discrepancy in 100 is 8.9 times this combined scale. The simple-aperture and pipeline-corrected phases agree to 0.003 cycle. On the same long cycles, the 20 s streams agree within 0.045 cycle. Both tests reuse photons.

**Ground.** Of 8,036 public Las Cumbres Observatory (LCO) Sinistro images, 7,131 yielded usable differential measurements from 36 visits at five sites. We matched proper-motion-corrected Gaia positions, used 6″ diameter apertures and removed separate quadratic trends per visit. Errors take the largest of formal noise, visit and night scatter. All four campaigns have amplitudes above four such errors. None of 32 comparison-star tests reaches 2.16. Changing to 4″ moves phase by <0.006 cycle. These are independent telescopes from TESS, with no simultaneous spacecraft coverage.

**A different camera in Tenerife.** We measured the timing again from the white-light points published by [Korth et al., Fig. B.1](https://arxiv.org/abs/2603.07677). In March 2024 the MuSCAT2 minimum missed the clock that worked in 2026 by **7.0 minutes**. Even shifting every plotted time by 159 seconds in the most favourable direction leaves a 4.3-minute miss. The exact agreement with LCO depends on which hours we compare. Across the two simultaneous stretches, both telescopes put the minimum near phase −0.202. Across the full campaigns they differ by 2.3 minutes. This [retrospective check](JOURNAL.md#tenerife-results) supports a real timing problem across instruments. It cannot identify a single moving clump.

**Why the two estimates of the local period agree.** From January to March 2024 the minimum advanced 0.284 ± 0.038 cycles, or 6.6 ± 0.9 min on the Farihi fold. Using the Korth interval instead leaves only 0.004 cycle between those campaigns. Restricting both months to the same 50 of 65 sections of the long pattern and weighting them equally still gives a 0.302 ± 0.033 cycle advance on the original fold. The quoted local period assumes no extra turn over the gap.

## What could overturn this

* **An overlooked clock.** The TESS runner-up hit 2026 but passed only one of four ground phase windows. The four-sector leader passed two ground windows and failed the other two plus 2026. We searched ±0.05 cycles/day around the published rate. Allowing each campaign its own phase gains 92.0 weighted score units over the best single phase, or 77.2 after allowing a constant colour delay. Removing any campaign leaves at least 48.3. None of 4,096 simulated intact clocks at 1.5 times the adopted noise shows as large a gain. Those simulations preserve short-range scatter. They do not cover persistent seasonal changes in shape. [Details and failed checks](JOURNAL.md).
* **A steadily changing period.** A smooth drift in frequency improves the fit, but two almost equally good solutions make the 23-minute cycle **shorter by 17 milliseconds/year** or **longer by 37 milliseconds/year**. In a retrospective test using only dates before sector 100, the highest-scoring drift model put the 2026 minimum almost exactly where the star was brightest in this wave. We cannot infer whether the period lengthened or shortened.
* **Blending or timing errors.** The nearest Gaia neighbour brighter than G = 20.5 lies 15.6″ away, unresolved in TESS. LCO isolates the target. South Africa alone reproduces the January–March change. Korth et al. found no significant color dependence of the dip depths. This leaves room for differences in timing between broad-band and red light. A season-dependent delay remains possible. A constant delay fails.
* **A changing profile.** Gaps can let other features of the 25 h light curve leak into the 23-minute measurement. Fitting its first 130 harmonics together moves the TESS phases by less than 0.012 cycle, much smaller than the 0.337-cycle discrepancy. Ground coverage is patchier. Passing the other 129 measured harmonics from each TESS season through the actual January and March sampling shifts their phase difference by −0.103 to +0.027 cycle. All five cases preserve the advance, but the quoted ±0.038 cycle covers measurement scatter alone. March spans only 2.6 days, shorter than the roughly 10 days over which Korth’s model preserves the long pattern. A changing shape remains a serious rival. Two fixed sinusoidal waves also fit poorly. Multiple evolving waves, changes in the relative depths of irregular dips, or a drifting dust concentration can all move the minimum. Simultaneous high-speed observations in two colours tracking the same sharp structures across nights could separate these effects. We do not infer a changing orbital period, count 65 objects or rule out resonant forcing.

## Physical scale

| Quantity | Value and interpretation |
|---|---|
| Distance | 36.3 pc (118 light-years) from Gaia DR4 parallax 27.557 ± 0.031 mas, before zero-point correction |
| Star | Hydrogen-rich, metal-polluted white dwarf, 7,910 ± 120 K, 0.62 ± 0.05 solar masses and 0.012 ± 0.001 solar radii (Farihi et al., Table 1) |
| Putative circular orbit | 25 h gives ~3.69 solar radii from the star, ~320 K for blackbody grains. The short wave is a harmonic, not a separate inferred orbit. |
| Scale of the 2026 discrepancy | 0.337 of one short cycle is just **1.9°** around a 65-part pattern. At that radius it corresponds to ~84,000 km in azimuth. This is a pattern displacement relative to a prediction. |

[Reproduce the measurements and figure](REPRODUCE.md) · [Research journal](JOURNAL.md)

## External Handoff

1. Jay Farihi’s UCL group could test the early absolute phase with the original ULTRACAM times.
2. Judith Korth and the LCO campaign team could compare the January and March timings across their other instruments.
3. The ULTRACAM team could resolve the same sharp features in simultaneous colours over several consecutive 25 h cycles.
4. Repeat after two months with overlapping long phases and publish shutter times on a barycentric TDB scale.
5. If individual features keep time while the mean moves, model changing opacity first. Common motion across features would favour a moving pattern.
