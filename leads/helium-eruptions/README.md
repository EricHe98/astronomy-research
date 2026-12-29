# KL Dra · Suggestive wave growth and a chance to measure stage-A superhumps

A white dwarf pulls helium from a companion into a disk. In two eruptions, 200-second images suggest that a regular pulse grew from about 2–3% to 5% of the extra light. Faster measurements of one rise put the early value closer to 4%. That could mean the disk was changing shape. But the pulse is much easier to see once the disk brightens, and a third eruption showed no such growth.

**The observations do not establish a delay.** In both reserved eruptions, adding a wave of constant strength (about 2 electrons/s, roughly 40–60% of the quiet light depending on the assumed brightness) made it visible before the rise in 256 of 256 trials. Adding a wave that followed the disk’s excess light at a constant 5.3% gave **0 of 256** in each. The first experiment tests a large fixed signal. It cannot date the birth of the wave.

[Wood et al.](https://adsabs.harvard.edu/pdf/2002MNRAS.334...87W) identified the 25.5-minute wave, called a superhump. [Salazar Manzano et al.](https://arxiv.org/abs/2601.04323) already reported plateau superhumps in sectors 81, 83 and 85. During **stage A**, the early growth of a superhump, its period and the orbital period can constrain the stars’ mass ratio ([Kato & Osaki 2013](https://arxiv.org/abs/1307.5588), [Isogai et al. 2016 on CR Boo](https://arxiv.org/abs/1605.05408)). KL Dra still needs a securely identified growth stage and orbital clock. Our question is whether the wave strengthens *relative to the growing disk light*. The evidence is **suggestive**. Precursor shape and the sensitivity of 200-second TESS images limit the comparison. A common physical onset time is **inconclusive**.

![Three rises, the amplitude comparison, competing frequencies and difference images](eruption.png)

**A** shows two-hour averages with standard errors. Zero marks the last crossing of half the sustained brightening. The shaded break marks 5.28 h missing in sector 83. The halfway point can fall on either step of a two-step rise. **B** compares fitted wave amplitudes in 18-hour intervals. Open diamonds scale the later amplitude by the ratio of median excess light, with the late amplitude error scaled likewise. Horizontal offsets separate points. **C** compares the lead-in with the blue-shaded time window. **D** shows real TESS fields. Circles mark KL Dra. Red means positive change, blue negative. The columns use different symmetric limits (10 and 0.45 electrons/s per pixel) shared across rows within each column. The blue corner in sector 85 is why we kept it separate.

## What the observations decide

| KL Dra sector | Half rise, BJD TDB − 2457000 | Last 18 h before | First 18 h after | 18–36 h after | Fixed-strength recoveries | 18–54 h period |
|---|---:|---:|---:|---:|---:|---:|
| 81, withheld | 3522.15 | 2.2 | 10.7 | **74.0** | 256/256 | 25.505 ± 0.020 min |
| 83, withheld | 3577.50 | 2.9 | 6.0 | **61.8** | 256/256 | 25.494 ± 0.020 min |
| 85, image check failed | 3630.60 | 8.0 | 16.7 | 18.3 | 126/256 | 25.498 ± 0.025 min |

The three score columns give a **wave score**. It measures how much a sinusoid improves the fit over a smooth brightness trend, in units of the remaining variance. Our frozen threshold was 20 with a higher score after the rise. It is a screening choice. The last column is a retrospective longer fit. Its errors describe within-eruption stability. Across all nine eligible eruptions, including training, fitted periods range from 25.46 to 25.58 minutes.

| Earlier work or physical quantity | Value | What we can add |
|---|---|---|
| Wood et al. (2002) | 25.51 min superhump, possible 25.03 min orbital modulation | Over 18–54 h the two fixed clocks score 86 vs 3 and 90 vs 1 in the reserved events |
| Salazar Manzano et al. (2026) | Precursors and plateau superhumps, detailed timing in preparation | Seven training events and two separate validation events. One training event and the third later eruption miss 20 |
| [Ultracompact binary catalogue](https://zenodo.org/records/18842123) | KL Dra at about 908 pc, or 2,960 light-years | If the shorter clock is orbital, a 25.50 min wave is about 1.9% longer. Their beat is roughly 23 hours |
| [Kára et al.](https://arxiv.org/abs/2610.19105), [Ramsay](https://arxiv.org/abs/2511.18008) | Kára et al. analyze the same ZTF18aaxuusk sector 83 event and a KL Dra sector 53 superhump. Ramsay reviews eruptions in this class | These are checks on known events |
| [Mendoza et al., COPAS](https://arxiv.org/abs/2609.21150) | 30.94 min at ZTF18aaxuusk and 29.73 min at ASASSN-21in | Late scores 28.3 and 3.5. Only the first passes. At ASASSN-21in’s fitted late strength (0.60 electrons/s), pre-rise recovery is 0/256. The miss cannot exclude a weak wave. The test cannot be generalized across helium binaries |

## Method and limits

We located eruptions from the rise in TESS full-frame images, without using the short-wave score to choose their dates. A difference image had to resemble a star at the right position. We fitted sine and cosine terms plus a cubic trend per 18-hour window. The KL Dra band spanned 55–58 cycles/day. We put waves of the measured late strength back into the earlier data with 256 different phases. Half-strength recovery fell to 164/256 and 103/256. A weaker early wave could easily have escaped.

**Which rise starts the clock?** The frozen halfway point falls on the initial flare in sectors 81 and 83 but after that precursor in 47, 59 and 85. Starting instead when the light reaches 85% of the plateau, 10 of 11 measurable KL Dra eruptions already score ≥20 in the next 18 hours. Those windows overlap the original late windows. This retrospective comparison includes two events that failed the image check. It cannot restore them to the reserved sample. Across all 11, median growth is −0.07 percentage points when the plateau comes within 9 h (six) versus +3.27 when it takes at least 12.6 h (five). The alignment itself can mimic growth.

Moving the time origin 3.6 hours later raises the first scores to 23.8 and 19.8. Both late scores stay above 55 for either shift. Sector 83 has only 230 of 324 possible first-window cadences, with a gap from +7.58 to +12.85 h. In sector 85, masking the upper-left 2 × 2 pixels changes the late score from 18.29 to 22.03. The masked fractional amplitude falls from 3.92% to 3.53%. Its pre-rise gap ends 15.07 h before the anchor. Sector 83’s pipeline aperture scores 13.21 in the first window, with amplitudes of 4.26% then 5.33%. The original decisions stand.

Four nearby frequency bands and off-target pixels all score below 8 on the two reserved late windows. ZTF caught brighter light in all three events, but its last nearby sector 83 point was at +6.86 h, before the plateau. This analysis has no ATLAS data. A galaxy 5.7″ away is unresolved in TESS. TESS reductions share photons.

**The strongest objection is that a brighter disk makes the same fractional wave easier to detect.** In a retrospective fit allowing amplitude to follow the changing excess light, the wave rises from 2.1 ± 1.2% to 5.4 ± 0.6% and from 3.1 ± 1.7% to 5.4 ± 0.8%. For sector 85 it falls from 3.7 ± 0.6% to 3.0 ± 0.8%. Allowing the frequency to move also narrows the first contrast. Neither a fixed physical onset nor a common growth rate follows. Injecting the same 5.3% fractional signal into the first 18 hours gives 174/256 and 176/256 recoveries. Sector 81 has only 200 s full frames, sector 85 has 120 s pixels, and even the 20 s sector 83 pixels miss the downlink gap. Continuous, spatially resolved fast photometry is needed to measure stage A.

**What did the fastest images catch?** We went back to TESS’s public 20-second light curve for sector 83. The wave measured 4.3 ± 1.5% over the first 18 hours and 5.6 ± 0.4% over the next 18. Split at the downlink and the early average hides an important difference. Before the gap we find 1.1 ± 1.5%, and from the first data after it through hour 18 we find 5.8 ± 1.4%. The missing five hours could hide growth or a change in the light used to measure it. These are the same eruption and telescope, with finer sampling.

[Selection, controls and failed checks](JOURNAL.md) · [Reproduce](REPRODUCE.md) · [All timing tests](measurements.csv) · [Every rise](rises.csv)

## External Handoff

Luis Salazar Manzano and Liliana Rivera Sandoval’s team could measure the early period and its evolution.<br>
The Center for Backyard Astrophysics could cover the rise from different longitudes.<br>
Resolve KL Dra (SN 1998di) from the galaxy 5.7″ away.<br>
Obtain continuous, resolved exposures shorter than two minutes from the precursor through at least 54 hours after the rise.<br>
Growth with a distinct early period would support stage A. Constant fractional amplitude would favor a visibility effect.
