# WR 140 · Can you recognize a dust shell a year later?

Every eight years two massive stars swing close together. Their winds collide, carbon dust forms, and another arc expands into space. The broad arcs look remarkably alike. **The small bright patches let us pick out six of seven individual shells in a second Webb image**, without using their distance from the stars to choose a match.

**Established image result.** We saved the pattern along each arc in 2022 and compared it with every arc in 2023. On a correlation scale where 1 is a perfect match and 0 means no linear resemblance, the average was **0.73 for the same shell and 0.13 for different shells**. Shell 5 was the exception. It narrowly preferred shell 8. Remeasuring all 24 camera exposures gives the same result. Requiring stronger detector coverage removes six samples from shell 5 and changes its best match to itself. At a longer wavelength, all five shells with enough coverage matched themselves.

**Probable physical interpretation.** The southwest dust has a distinguishable pattern on one flank of the arc. Over 205–220° all seven match themselves, but over 225–235° only three do. These are retrospective splits. A model that puts the same small knots in the same directions every orbit struggles to reproduce the images. The strongest alternative is that a similar pattern forms each time and later changes shape, brightness or viewing geometry. The shells differ in age by up to 47.6 years. Small changes in orientation, including precession, could alter the match. We cannot watch those decades unfold in 408 days.

![Two Webb views of the seven arcs, all 49 matches, profiles of shells 8 and 5 and a comparison of moving and stationary patterns.](shells.png)

*Read across each row in B. The box marks the closest match. Shell 5 resembles shell 8 slightly more than itself. In D, the orange curve shows why a good brightness match alone is insufficient. A compact spot in shell 10 barely moved at 7.7 µm. D compares two-dimensional patches including the radial shape. B asks whether the finer angular variations distinguish shells.*

## What this adds

| Earlier evidence | What we tested |
|---|---|
| [Williams et al. (2009)](https://arxiv.org/abs/0902.4540) traced orbital dust production. [Peatt & Richardson (2022)](https://arxiv.org/abs/2201.04670) proposed random clumps to explain differences in three optical cycles despite the repeating infrared light curve. | Compare resolved patterns across seven consecutive cycles, along the same sky directions. |
| [Lau et al. (2022)](https://arxiv.org/abs/2210.06452) resolved at least 17 nested shells spaced by 2.67″, with repeating bright features. [Han et al. (2022)](https://arxiv.org/abs/2210.06556) measured inner acceleration. | We recover 2.66″ spacing near position angle 220° and remove the broad outline before testing the fine structure. |
| [Lieb et al. (2025)](https://doi.org/10.3847/2041-8213/ad9aa9) already showed moving clumps in these visits. Their §4.1 and Table 1 give 332 ± 20 mas/yr along the bright southwest feature C1 at 7.7 µm. | Median texture match peaks at 0.35″ in 1.118 yr, about 313 mas/yr. The grid step alone is 45 mas/yr. This checks our identification, with no gain in velocity precision. |
| [Lieb et al. (14 December 2026)](https://arxiv.org/abs/2612.23269) visually selected clumps in shells 4–8, four in shell 5, and found no significant color-temperature contrast with nearby shell material. | We test whether a whole fine profile predicts a **different** orbit as well as its own. Every pairing enters the comparison, including the miss in shell 5. |

[Taniguchi et al.](https://arxiv.org/abs/2509.01026) detected a 7.7 µm aromatic emission band in the two innermost shells and off them. An image at this wavelength need not trace pure dust continuum. Their spectra do not measure this contribution in shells 4–10. [Richardson et al.](https://arxiv.org/abs/2505.11616) show long-lived dust around other carbon-rich binaries. Grains can persist while their spatial patterns change.

The distinction matters for models of colliding winds. Reproducing shell spacing and the bright southwest arc leaves a second observable to explain, the poor transfer of small-scale structure between orbits. [Cooling instabilities](https://arxiv.org/abs/2204.12354) are one possible origin. **Inconclusive** on the cause, dust yield and any precise fraction that recurs. Priority remains unresolved. The [search record](JOURNAL.md) includes unavailable catalogue history.

## Measurements and physical scale

| Quantity | Value and scope |
|---|---|
| Stars, distance and orbit | Carbon-rich Wolf–Rayet star and hot O star, 1.64 kpc (about 5,350 light-years), 7.93 yr, eccentricity ≈0.90, following the studies above |
| Material sampled | Shells 4–10 at 220° extend from 9.56″ to 25.51″ in 2022, about 15,700–41,800 au in projection. Nominal formation dates range from about 1993 back to 1946. |
| Resolved scales | Nominal angular smoothing FWHM 1.93° around the star spans about 530–1,410 au along these arcs. Broader instrumental beams set the limit at longer wavelengths. |
| Radial motion | The forecast was +0.371″. A shift of +0.35″ corresponds to about 2,430 km/s in the plane of the sky at the adopted distance. The distance alone is uncertain by about 5%. |

| Shell | 2022 radius at 220° | Usable angles¹ | Correlation with itself | Best 2023 shell | Texture shift | Lieb et al. shift² |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 9.56″ | 93 | 0.77 | 4 | +0.35″ | 368 ± 22 mas |
| 5 | 12.25″ | 108 | 0.33 | **8** (0.36) | +0.40″ | 370 ± 19 mas |
| 6 | 14.86″ | 117 | 0.79 | 6 | +0.35″ | 353 ± 32 mas |
| 7 | 17.51″ | 123 | 0.77 | 7 | +0.35″ | 371 ± 22 mas |
| 8 | 20.10″ | 126 | 0.94 | 8 | +0.35″ | 399 ± 20 mas |
| 9 | 22.84″ | 130 | 0.80 | 9 | +0.40″ | 346 ± 22 mas |
| 10 | 25.51″ | 132 | 0.70 | 10 | **+0.05″** | 373 ± 40 mas |

¹ Common samples out of 151 at 7.7 µm. Adjacent samples are correlated. ² Published C1 radial brightness shifts in Table 1, compared here with filtered texture over a wider angle. They need not follow the same part of a shell.

## Methods and error budget

We used [public JWST/MIRI images](https://doi.org/10.17909/z8rb-ns85) from 27 July 2022 and 9 September 2023. The second visit has a 47° change in telescope roll. We registered each mosaic against Gaia DR3 field stars, traced smooth ridges in the earlier image and shifted them radially at the published rate. In our recorded commit sequence, the [profiles](forecast.npz) preceded the second-visit analysis. The earlier literature and the 2022 cross-filter agreement were known. This is an out-of-visit prediction with a known target.

We fitted the radial path as a cubic over 211–232° and extended it to score 205–235° east of north, clipping at ±1.068″ from the nominal shell radius. Restricting the match to the fitted range alone still gives 6/7. At each angle subtract the mean of the two radial flanks 0.94″ away, match angular resolution, then remove the smooth envelope twice and normalize locally. Mask stars and diffraction spikes independently of the brightness agreement. Require 60% common angular coverage for each shell and 35% overlap for individual correlations. Compare Pearson correlations without shifting angles. For motion, filter the two-dimensional images before tracing, then compare radial displacements from −0.40″ to +0.90″. The [journal](JOURNAL.md) specifies the filters, calibrations and rejected cases.

| Wavelength | Retained | Same / different | Difference | Drop one shell | Best correctly identified |
|---|---|---|---:|---|---:|
| 7.7 µm | 4–10 | 0.729 / 0.127 | 0.601 | 0.581–0.633 | 6/7 |
| 15 µm | 6–10 | 0.859 / 0.202 | 0.657 | 0.561–0.723 | 5/5 |
| 21 µm | 7–10 | Too few for the test | — | — | 3/4 |

Only the correct assignment scored as highly among 5,040 whole-shell permutations at 7.7 µm and 120 at 15 µm. These are **label comparisons**. Age, beam size and signal strength vary with radius, so the counts do not give odds for a physical theory. The same dust appears in all filters. Comparing different visits **and** filters gave five of five correct in each direction.

## What could fool us?

1. **A stationary source or telescope artifact.** Six 7.7 µm textures favor shifts of 0.35–0.40″. Shell 10 contains a compact patch at 224.7°, radius 25.4″. Removing ±2° around it after inspection shifts that shell’s peak to 0.35″. At 15 µm it peaks at 0.40″ without that edit. Its identity remains uncertain. Omitting the whole shell still gives a 0.582 correlation advantage. Immediately outside the 2023 spike mask near 221.6°, shells 4 and 5 show +10.3% and +9.4% filtered excursions on the high-angle side. Diffraction wings and MIRI’s cruciform detector response could contribute. The opposite sector also has structure (advantage 0.380) and includes moving features. It is a demanding comparison, not blank sky.
2. **Did we put the answer into the extraction?** The original test traced the 2022 curves and reused them in 2023. We therefore traced each visit separately and remeasured the light on the detectors, rejecting all flagged pixels. Same-shell and other-shell correlations are **0.720 vs 0.126**. With simulated identical knots passed through each detector’s footprint they are **0.913 vs 0.914**. Thus sampling alone did not produce this contrast in that test. Shell 5’s identity is sensitive to coverage. The [detector replay](REPRODUCE.md) is retrospective and shares the original photons.
3. **Backgrounds and registration.** The 7.7 µm field-star scatter is 0.013–0.021″ per coordinate. With real backgrounds, both rolls and 0.03″ registration perturbations, simulated smooth arcs reached at most 0.409 and identical knots 0.221 in 128 trials each. Using one common mask before filtering gives 0.726 in the data. The disclosed sensitivity to ridge geometry matters more than sampling precision.
4. **The same knots could drift in angle.** A common pattern with 1° rms angular wander gives a median simulated advantage of 0.665, above the observed 0.601. Shell identity by itself cannot exclude that model. In a retrospective check, fitting a rotation on one side of each arc gives mean correlation 0.65 there but −0.04 on the opposite side a year later. Simulated copies wandering by 1° gave a median 0.47 there. This disfavors a simple rigid shift under those assumptions. Distortion, evolving illumination and multiple structures along the line of sight remain viable. A model with a substantial shared component still fits some simulations.

[Offline replay and provenance](REPRODUCE.md) · [Design, controls and priority](JOURNAL.md)

## External Handoff

1. Emma Lieb and Jennifer Hoffman (University of Denver) could compare the residuals with their individual clump apertures.
2. Ryan Lau (NSF NOIRLab) could test the same profiles after an independent subtraction of the stellar diffraction pattern.
3. Yinuo Han and Peter Tuthill could project a repeating collision surface through the two MIRI beams.
4. A third MIRI visit at a different roll could separate the stationary spot in shell 10 from the outward-moving arc.
5. Seeing the same small knots in successive young shells at matched ages would favor later distortion over changes at formation.
