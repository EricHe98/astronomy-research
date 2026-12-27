# KL Dra · Established 25.5-minute wave in two reserved eruptions

A white dwarf in KL Dra pulls helium from a companion into a disk. When the disk flares, its brightness also pulses. **In two eruptions set aside for testing, the pulse stood out 18–36 hours after the rise.** We could have seen a wave that strong before the rise. This gives observers a specific time to look for the rhythm.

A third eruption matters. A changing source near the corner of the image spoiled our position check. The star really did brighten, and a longer analysis recovered the same rhythm. Here the wave was comparable in the first and second 18 hours. A universal delay is **inconclusive**. Growth beyond what a brighter disk alone would produce is **suggestive**.

[Wood et al.](https://adsabs.harvard.edu/pdf/2002MNRAS.334...87W) found the 25.5-minute wave. [Salazar Manzano et al.](https://arxiv.org/abs/2601.04323) found it on bright plateaus. We ask how early a wave of the later strength could have hidden in the observations. We do not claim priority for the period or the timing analysis.

![Three rises, the amplitude comparison, competing frequencies and difference images](eruption.png)

**A** shows two-hour averages with standard errors. Zero marks the last crossing of half the sustained brightening. It can fall partway through a two-step rise. **B** compares fitted wave amplitudes in 18-hour intervals. Open diamonds scale the later amplitude by the ratio of median excess light, with the late amplitude error scaled likewise. Horizontal offsets separate points. **C** compares the lead-in with the blue-shaded time window. **D** shows real TESS fields. Circles mark KL Dra. Red means positive change, blue negative. The columns use different symmetric limits (10 and 0.45 electrons/s per pixel) held fixed by row comparison. The blue corner in sector 85 is why we kept it separate.

## What the observations decide

| KL Dra sector | Half rise, BJD TDB − 2457000 | Last 18 h before | First 18 h after | 18–36 h after | Pre-rise injections recovered | 18–54 h period |
|---|---:|---:|---:|---:|---:|---:|
| 81, withheld | 3522.15 | 2.2 | 10.7 | **74.0** | 256/256 | 25.505 ± 0.020 min |
| 83, withheld | 3577.50 | 2.9 | 6.0 | **61.8** | 256/256 | 25.494 ± 0.020 min |
| 85, image check failed | 3630.60 | 8.0 | 16.7 | 18.3 | 126/256 | 25.498 ± 0.025 min |

The three middle columns give a **wave score**. It measures how much a sinusoid improves the fit over a smooth brightness trend, in units of the remaining variance. Our frozen threshold was 20 with a higher score after the rise. It is a screening choice. The last column is a retrospective longer fit. Its errors describe within-eruption stability. Across all nine eligible eruptions, including training, fitted periods range from 25.46 to 25.58 minutes.

| Earlier work or physical quantity | Value | What we can add |
|---|---|---|
| Wood et al. (2002) | 25.51 min superhump, possible 25.03 min orbital modulation | Over 18–54 h the two fixed clocks score 86 vs 3 and 90 vs 1 in the reserved events |
| Salazar Manzano et al. (2026) | Precursors and plateau superhumps, detailed timing in preparation | Seven training events and two separate validation events. One training event and the third later eruption miss 20 |
| [Ultracompact binary catalogue](https://zenodo.org/records/18842123) | KL Dra at about 908 pc, or 2,960 light-years | If the shorter clock is orbital, a 25.50 min wave is about 1.9% longer. Their beat is roughly 23 hours |
| [Mendoza et al., COPAS](https://arxiv.org/abs/2609.21150) | 30.94 min at ZTF18aaxuusk and 29.73 min at ASASSN-21in | Late scores 28.3 and 3.5. Only the first passes. The test cannot be generalized across helium binaries |

## Method and limits

We located eruptions from the rise in TESS full-frame images, without using the short-wave score to choose their dates. A difference image had to resemble a star at the right position. We fitted sine and cosine terms plus a cubic trend per 18-hour window. The KL Dra band spanned 55–58 cycles/day. We put waves of the measured late strength back into the earlier data with 256 different phases. Half-strength recovery fell to 164/256 and 103/256. A weaker early wave could easily have escaped.

Moving the time origin by 3.6 hours either way keeps both late scores above 55, but moves one early score above 20. Four nearby frequency bands and off-target pixels all score below 8 on the two reserved late windows. ZTF independently shows the brightening in all three eruptions. It samples too slowly to confirm the pulse. TESS reductions share photons.

**The strongest objection is that a brighter disk makes the same fractional wave easier to detect.** In a retrospective fit allowing amplitude to follow the changing excess light, the wave rises from 2.1 ± 1.2% to 5.4 ± 0.6% and from 3.1 ± 1.7% to 5.4 ± 0.8%. For sector 85 it falls from 3.7 ± 0.6% to 3.0 ± 0.8%. Allowing the frequency to move also narrows the first contrast. Neither a fixed physical onset nor a common growth rate follows. Measuring the early wave in additional eruptions with simultaneous fast, resolved photometry would decide this.

[Selection, controls and failed checks](JOURNAL.md) · [Reproduce](REPRODUCE.md) · [All timing tests](measurements.csv) · [Every rise](rises.csv)

## External Handoff

Luis Salazar Manzano and Liliana Rivera Sandoval's team could compare the timing with their high-cadence analysis.<br>
The Center for Backyard Astrophysics could cover the rise from different longitudes.<br>
Use KL Dra, also known as SN 1998di, near a neighboring galaxy.<br>
Obtain continuous, resolved exposures shorter than two minutes from the precursor through at least 54 hours after the rise.<br>
Compare the first and second 18-hour intervals while allowing for changing disk light and a drifting period.
