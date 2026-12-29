# HD 37776 · A magnetic star’s dips kept time over eight years

Every 37 hours, the light of this hot magnetic star traces a distinctive series of little dips. Astronomers watching it for decades found that its rotation had begun to speed up. We used the timing of the dips in 2018–19 and 2025–26 to make two predictions, then opened a fresh month of TESS observations.

**Established for the light pattern.** From 2018 to 2026 the mean interval between repeats was **1.5387584 days**. In November 2026 the dips arrived **0.22 ± 1.27 minutes early** against a steady clock. Extending the published spin-up formula predicted **7.86 minutes early**. The same fine detail was still recognizable after nearly 1,871 turns. **Suggestive** tension with continued spin-up. That forecast uses an approximation with unknown extrapolation error.

**Probable** that the pattern still tracks rotation. The broad wave associated with patches on the star also arrived close to schedule. **Inconclusive** whether the surface stopped speeding up, changed rate twice between visits, or moved in an orbit that partly hid its acceleration. We have only one independent measurement of timing curvature. Priority remains unresolved.

![TESS recorded the same fine structure in 2018 and 2026. At the steepest slope, the 2026 measurements follow the steady forecast. The variable light is centered close to HD 37776.](spin.png)

*The image in B is made from the varying part of the light in the TESS aperture. The close-up in C was chosen from the first visit. Its two forecasts have separate fitted heights and fixed arrival times. The error bars in D include changes in shape. D shows observed minus calculated arrival times. Negative means early. The three model points are offset slightly to show their overlap at the last visit. The first two visits define the clock.*

## Why the missing minutes matter

A magnetic wind carries angular momentum away. A surface that speeds up despite that loss might be exchanging angular momentum with the interior. One proposal is twisting waves inside the star. [Krtička et al.](https://arxiv.org/abs/1609.07914) matched CU Vir’s cycle, but their predicted cycle for HD 37776 was too short. [Takahashi & Langer (2025)](https://doi.org/10.1051/0004-6361/202452850) explored standing torsional Alfvén waves as a possible explanation. The new timing gives models a constraint between 2018 and 2026. They must explain how the fine pattern could stay so stable while accumulating much less advance than a continuation of the earlier trend. Three visits cannot date a turning point or measure the rotation of the interior.

## What was known

| Earlier measurement | This test |
|---|---|
| [Mikulášek et al. 2008](https://arxiv.org/abs/0712.0524) documented braking. [Their 2011 analysis](https://arxiv.org/abs/1110.1104) found a reversal, with a mean period of 1.538756(3) days and a maximum near 2002.8. | The 2018–26 mean, **1.5387584 d** (about 0.04 s timing sensitivity per turn), is close to that old mean. Its numerical value alone says little about acceleration. |
| [Pyper & Adelman (2020)](https://doi.org/10.1088/1538-3873/ab6279) updated magnetic-star period changes. [Shen et al. (2023)](https://arxiv.org/abs/2308.15687) list rotation plus low-frequency variability for HD 37776. | Here the comparison uses fine structure in three TESS sectors, separately from the broad rotational wave. |
| [Mikulášek et al.](https://arxiv.org/abs/1912.04121) revised the reversal to 2005.8 ± 0.4 and identified structure through harmonic 30 in TESS sector 6. [Their 2024 presentation](https://doi.org/10.5281/zenodo.13929287) discussed dips from trapped plasma. | Sector 110 repeats the high-frequency pattern with correlation 0.99881 after alignment. This measures the long-term stability of the pattern. The individual gas parcels can change. |
| [Krtička et al. 2022, §4.2 and footnote 1](https://doi.org/10.1051/0004-6361/202141997) gave an approximate cubic phase law with period 1.538736 d at JD 2459580.715. | We extrapolated that law after recalibrating phase and mean frequency on the first two visits. The third visit misses by **7.64 min**. Its timing favors much less curvature. |
| [VSX](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=B/vsx/vsx&OID=23964) lists V0901 Ori at 1.5385 d. Gaia DR4 gives a periodogram frequency of 0.6498699 cycles/day (1.53877 d). | Gaia independently supports the number of turns. Its earlier data barely distinguish the two timing laws. |

## Measuring the difference

The [design](https://github.com/EricHe98/astronomy-research/commit/ba6c6902a9bf5497112da72c06fc45dde14803d8) specified a test on one star. In our recorded commit sequence the [numerical forecasts](https://github.com/EricHe98/astronomy-research/commit/b8e2dbc048fb2e3d361636fed16c1e46d1cca873) follow the first two visits and precede the sector 110 comparison. The acceleration test **failed**. The test for a measurable discrepancy, added at the forecast step, passed. The unadjusted 2022 approximation already missed sector 98 by **61.49 min** relative to sector 6. Fitting the first two visits removes that large offset and leaves one independent timing comparison.

| TESS sector | Mean date, TDB | Two-minute points fitted / available | Fine pattern, min | Broad wave, min |
|---|---|---:|---:|---:|
| 6 | 26 Dec 2018 | 14,676 / 15,678 | reference | reference |
| 98 | 10 Dec 2025 | 27,185 / 41,332 | −53.37 | −52.59 |
| 110 | 13 Nov 2026 | 15,855 / 18,129 | −60.26 | −60.29 |
| 110, steady forecast | | | −60.48 | −59.59 |
| 110, continued spin-up | | | −52.61 | −51.73 |
| **Observed advance over steady** | | | **+0.22 ± 1.27** | **−0.69 ± 3.64** |

The first three rows give shifts relative to a fixed 1.538736 d period anchored in sector 6. The 60-minute delay mostly reflects the small error in that reference period. The final row subtracts this effect. [Timing table](timings.csv) · [Input ledger](products.csv) · [Replay](REPRODUCE.md)

We summed the two-minute target pixels with good quality flags, using each archived aperture. A 30-harmonic Fourier fit includes exposure integration and separate quadratic backgrounds every five days or so. We aligned the repeated fine detail (harmonics 5–25) over a full turn, fitting the amplitude separately. The much smoother variation (harmonics 1–3) used its own alignment. Those measurements share photons, spacecraft and possible changes on the star. The residual mismatch in the fine pattern was **36 parts per million** for the steady forecast versus **161** for the faster one.

Deleting rotations and spacecraft intervals gave small errors, so we used larger floors fixed from early tests. They give 0.91 min for the fine-pattern comparison. Different parts of the pattern gave a scatter up to **1.27 min**, which we used without dividing by the number of parts. This **1.27 min is a stress scale on the measurement**. We lack defensible error bars for extrapolating the historical trend. After fitting the same two anchors, the [2011 cubic](https://arxiv.org/abs/1110.1104) predicts 15.53 min early and the [2016 quartic](https://arxiv.org/abs/1702.07569) predicts 6.59 min early. Changing the latter’s least certain term by its published error shifts its prediction by **5.33 min**. None of the three formulas establishes how accurately it predicts rotation in 2026.

## Physical scale and strongest objections

| Quantity | Value and origin |
|---|---|
| Star | Helium-rich magnetic B star, about 22,000 K, 8.3 solar masses and 3.5 solar radii ([Biswas et al., Table 1](https://arxiv.org/abs/2605.23768)) |
| Distance and brightness | About 1,280 light-years by direct inversion of [Gaia DR3](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=I/355/gaiadr3&Source=3217413606922372992) parallax 2.546 ± 0.052 mas, G = 6.96. Our simple DR4 scan fit gives about 1,340 light-years. |
| Equivalent period change | **−0.015 ± 0.088 seconds per year** for a constant period derivative over this baseline, versus −0.545 for the extrapolation. A negative value means faster rotation. |

1. **Could the dips drift across the star?** Yes. A common drift of about 1.24° could hide the predicted advance. The broad wave differs from the dips by only 0.91 min but has a 3.64 min error. It provides a weaker check. A magnetic or chemical-line phase measurement would test the surface directly.
2. **Could an orbit delay all the light?** Possibly. A five-year dark circular companion hiding the full discrepancy needs at least 0.78 AU of projected motion at a particular orbital phase. That would also move the star on the sky. Fitting its distance and sky motion together limits the delay to **3.9 minutes** at five years, even dropping any half-year of Gaia data. This depends on a 0.25 milliarcsecond allowance for extra noise. Doubling that allowance permits 7.8 minutes. At ten years the comparison becomes inconclusive. Eccentric or luminous companions remain open. [Calculation and limits](JOURNAL.md#can-a-companion-hide-the-advance)
3. **Could we have counted the turns incorrectly?** One extra or missing turn predicts over 36 minutes of drift within sector 98. We measure about one minute. Fitting the four stretches within that sector alone gives a period 2.09 s above the reference with a 1.73 s sensitivity scale. This cannot by itself distinguish steady rotation (+1.94 s) from the faster forecast (+0.08 s). The TESS pattern also follows Gaia’s earlier measurements at the adopted count, with correlation 0.82 versus less than 0.08 in absolute value at either neighboring count.

## External Handoff

1. Zdeněk Mikulášek and Jiří Krtička at Masaryk University could compare the timings with their full historical phase solution.
2. The MOBSTER collaboration could test the broad and narrow signals in further TESS seasons.
3. Measure magnetic extrema and helium or silicon line strengths through at least two complete rotations.
4. A shared delay in the spectra and the dips would favor a common clock. A relative shift would favor pattern drift.
5. Repeated systemic velocities over several years could test the remaining light-travel-time alternatives.
