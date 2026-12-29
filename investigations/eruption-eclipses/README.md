# Z Chamaeleontis · Five wider eclipses as the disk brightened

In a dwarf nova eruption, gas swirling around a white dwarf lights up. In Z Chamaeleontis a companion crosses that light every 107 minutes. We compared eclipses at the **same brightness** on the way up and back down. In five well-covered short eruptions, the companion blocked less light at mid-eclipse on the rise but more near both edges. The dip was shallower and its effective width grew by **98–163 seconds**.

**Established in these five TESS events.** One is [Court et al.’s published example](https://arxiv.org/abs/1907.08458). Three later two-minute records and a March 2023 eruption in full-frame images reproduce the sign. Only four new comparisons qualified, one short of our five-event rule. They cannot establish how often the pattern recurs. A longer eruption and a partial one resist the same simple description.

**Probable redistribution of the eclipsed light.** The amount missing over the entire eclipse changed much less than the central depth. A compact source fading uniformly, even with a timing shift, fits poorly. The result constrains where optical light comes from. The gas disk's physical edge could stay put while its brightness pattern changes.

**Inconclusive primary test.** We started with EX Draconis, where we expected the opposite effect. The predicted sign won in eight of nine later sectors, but the signal was small and a comparison away from eclipse failed. The Z Cha measurement is a separate comparison. The numerical broadening model below is retrospective. Priority remains unresolved.

![A March 2023 eruption and paired eclipses, width changes for five short events plus the long and incomplete cases, and opposite core contrasts in the two binaries.](eclipses.png)

*In B, the dotted curve spreads the fading profile by the amount fitted to the old example. The dashed curve can change depth and arrival time. Bars describe variation across the five shared levels. The levels reuse orbits. In C, whiskers show method sensitivity. In D, a point is one measured peak, with the extreme partial S50 value marked above the axis. S means TESS sector.*

## What the measurements add

| Evidence | Prior result | This comparison |
|---|---|---|
| Z Cha | [Court et al. 2019](https://arxiv.org/abs/1907.08458) found a shallower eclipse on the rise in S6, plus a complex loop in the S3 superoutburst. | Across the five short events the central change is 7.3–13.5% of the outburst amplitude. We measure the compensating light at entry and exit. |
| Later studies | [Sun et al. 2026](https://doi.org/10.3847/1538-4357/aeaa54) studied eclipse timing, depth and superhumps. [Kirpluk & Bąkowska](https://arxiv.org/abs/2612.12928) report five ordinary and two superoutbursts in 17 sectors, with a hot spot contributing about 5% in outburst. | Same 273,341 selected two-minute readings. Additional 200 s images give a short March 2023 event in S63 and a long May event in S65. We make no discovery claim for either eruption. |
| EX Dra | [Court et al. 2020](https://arxiv.org/abs/2004.06802) found deeper rising eclipses in two outbursts. [Liu et al. 2024](https://doi.org/10.3847/1538-4357/ad6f97) report 20 complete events and a 4.42 d modulation. | Outside the two benchmarks, 24 comparisons in 22 sectors give a median +1.23% change by sector. Some peaks sample only part of an eruption. |
| Independent telescope | [Baptista & Catalán 2001](https://arxiv.org/abs/astro-ph/0012488) mapped asymmetric emission from ground-based EX Dra eclipses. | The two rise composites, matched to declining R-band light, give opposite central signs (+0.28%, −0.24%). Both exit wings are deeper on the rise. No independent confirmation of a consistent central sign. |

## Z Cha at matched brightness

Width is the area of the dip divided by its depth, expressed as the duration of an equally deep rectangular eclipse. It is **not a change in orbital period or in the time between first and last contact**. Each line summarizes one eruption. The last two rows show why coverage and eruption type matter.

| Sector | Peak BTJD | Core change H | Extra width on rise, s (sensitivity range) | Integrated deficit, rise / fall | Profile RMS, shift + scale → fixed spreading |
|---|---:|---:|---:|---:|---:|
| 6 · original | 1483.56 | −10.4% | 153 (122–189) | 1.012 | 4.71 → 0.98% |
| 30 | 2130.88 | −13.5% | 163 (134–175) | 1.010 | 4.74 → 0.75% |
| 33 | 2204.78 | −8.4% | 144 (129–172) | 1.001 | 3.94 → 0.71% |
| 39 | 2381.72 | −8.8% | 141 (101–187) | 1.002 | 4.04 → 0.81% |
| 63 · full frames | 3023.08 | −7.3% | 98 (80–162) | 0.967 | 2.06 → 1.13% |
| 65 · long | 3079.11 | +0.3% | 126 (−11–126) | 1.112 | 0.84 → 2.26% |
| 93 · cut short | 3854.27 | −11.5% | 82 (64–109) | 1.120 | 12.34 → 21.76% |

The strongest objection is mathematical. Divide the same area by a smaller depth and **width increases automatically**. So we tested measurements outside the core that never divide by depth. Across all five short events the mean light blocked on the rise increased separately at entry and exit, at phases 0.055–0.100 from center. The March 2023 check is weakest. At one of its five brightness levels the summed outer change reversed.

The comparison curve spreads the fading profile by a Gaussian with standard deviation 0.025 orbit (161 s), rounded from S6. It has no adjustable scale or shift in the other events. It beats even a freely translated and rescaled dip in all four other short eruptions. It loses in the long S65 event and the truncated S93 event. This is a test of shape, devised after seeing the profiles. RMS is in percent of peak rise, with correlated phase samples. It is not a significance test.

## Methods and error budget

* **Selection.** Two literature examples chosen for opposite behavior. Among 52 two-minute sectors, 825,643 of 1,005,522 readings passed the quality and uncertainty cuts. Of nine additional 200 s footprints, five missed the active detector and four added 45,022 readings. We found 43 peaks and could compare 33. The [replay](REPRODUCE.md) exports all sectors, rejected peaks and alternative reductions.
* **Matching.** One phase zero per sector. For each orbit, average median fluxes at phases ±0.14–0.22 to get F. Subtract the core median within ±0.020 for depth D. Match D on both sides at 35–75% of the rise above the higher neighboring minimum. H is the median rising minus fading D divided by that peak rise. Require ≥3 of 5 levels, crossing gaps ≤0.65 d and steps ≤45% of the excursion. BTJD is BJD on the TDB time scale minus 2,457,000.
* **Shape.** Integrate deficits from −0.12 to +0.12 orbit relative to a line through the shoulders. Compare widths measured before stacking. The integral ratio uses the mean profiles over paired levels. Preserving the observed integrations avoids deconvolution. Changing the two shoulders, the core width or the phase zero produces the ranges above. Changing shoulders and integration limits gives ratios 0.959–1.016 in S6/30/33/39 and 0.936–1.102 in S63. Exact conservation is unwarranted.
* **Independence.** A short Z event requires under four days above 35%, both troughs within 1.35 times quiescence and no central gap above 0.65 d. Four of four nonbenchmark short events give negative H (one-sided sign tail 1/16 assuming independent fair signs). Three were development events. Only S63 was a fresh complete check after specifying this extra test. S93 ended while bright. Including a flagged tail moves H to −3.3%, and reselecting levels on full frames gives −1.6%. Neither is a fifth qualifying event.
* **Blends and noise.** Eclipse and eruption difference centroids agree to 0.009 TESS pixel or better in all five. On the same photons, smaller apertures preserve the two-minute signs and a wider aperture gives −7.0% in S63. Synthetic fixed disks and compact-source alternatives on the actual cadences test correlated noise and time averaging. The [journal](JOURNAL.md) gives the failures and limits.
* **EX Dra.** The later median H of +1.40% (8/9 positive, sign tail 0.0195) becomes −2.01% after subtracting the opposite-phase comparison. That phase can include real orbital variability. Only 4 of 22 sector medians outside the benchmarks show both negative wing changes as expected for simple spreading on decline. The median width difference there is effectively zero in the 20 measurable sectors.

## Physical scale and what could overturn it

| Quantity | Z Cha | EX Dra |
|---|---:|---:|
| Period used | 107.28 min | 302.31 min |
| White dwarf + donor, solar masses | 0.803 + 0.152 | 0.75 + 0.54 |
| Separation, solar radii | 0.734 | 1.61 |
| Inclination | 80.44° | 85° |
| Gaia DR3 parallax, mas | 8.280 ± 0.074 | 4.147 ± 0.022 |
| Approximate distance | 394 light-years | 787 light-years |

Binary parameters are reference models from [McAllister et al. via Court, Table 1](https://arxiv.org/abs/1907.08458) and [Baptista et al.](https://arxiv.org/abs/astro-ph/0002382). At Z Cha’s relative speed of about 498 km/s, the fitted smoothing scales correspond to 65,000–84,000 km along the path if interpreted spatially. They do not measure an outer radius. A changing stream impact, a tilted disk or a shifting distribution of hot gas can alter the eclipsed light. One red passband cannot identify the trigger or discriminate between a heating front and changing mass supply.

## External Handoff

1. [Sheffield’s high-speed photometry group](https://sheffield.ac.uk/mps/people/all-academic-staff/vik-dhillon) and the [AAVSO Cataclysmic Variables Section](https://aavso.org/group/cataclysmic-variables/) could coordinate a southern trigger.
2. For Z Cha, obtain simultaneous blue and red photometry at ≤20 s cadence from the rise through the first two nights of decline.
3. Match five brightness levels per color and compare both wings, the central deficit and the integrated light.
4. A wider rise in both colors with nearly unchanged integrated deficit would favor spatial redistribution.
5. A sharp color-dependent feature tied to stream ingress, or a successful scale-only fit, would weaken that interpretation.
