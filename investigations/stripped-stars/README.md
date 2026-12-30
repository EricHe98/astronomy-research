# 28 Cygni · When a star’s orbit looks like Earth’s

Every year, we see nearby stars shift against the background because Earth moves around the Sun. Astronomers use the size of that apparent shift to measure distance. **28 Cygni has a second reason to move. Its two stars circle each other every 359 days.** If we assign that whole shift to Earth, we put the pair too close to us and underestimate the size of their orbit. The mass needed to hold them in orbit comes out too small.

**Probable effect on mass.** Across plausible treatments of the same Gaia observations, we get **about 7–8 Suns together** when we include the known orbit, compared with about **5½** when we leave it out. These are ranges of fitted values. Individual fits have additional uncertainty. The biggest doubt is how much of the shift depends on the direction in which Gaia scanned this bright star. The toughest variants fell short of our planned precision test.

**Established orbital signal at the known geometry.** Infrared telescopes show which way the stars move. The first 48 usable Gaia visits then predict the direction and size of the motion in 40 later visits better than either no orbit or a reversed orbit. Ground spectra favor the same clock over a year. The much older Hipparcos measurements cannot decide.

**Suggestive clue about the fainter star.** Its partner probably stripped off most of its outer layers. How much mass did that leave behind? A recent estimate assigns the fainter star 4% of the visible light. Infrared measurements favor closer to 1% in a simple stellar model. The optical share and the individual masses remain **inconclusive**. The bright star wears a variable disk of gas, and the measurements come from different years.

![The resolved orbit, the later Gaia test against zero and reversed motion, a gap in the ground velocities, and the inferred mass with and without the orbit](orbit.png)

*In B the green line is the early prediction. Each dot groups nearby visits after removing the same five sky terms from both axes. In C the shaded gap is exactly where the two predictions pull farthest apart on the approaching side. D follows one mass law. The pale strip spans alternative fits, while the bars show uncertainty within a fit. A milliarcsecond (mas) is a thousandth of an arcsecond.*

## What was already known

This is a reanalysis of a known binary. **The orbit, the distance concern and a Gaia detection all predate this work.** We test the prediction on later scans, measure how much the orbit changes the inferred mass on identical data and check the assumed division of mass against archived velocities and colors. Priority for those narrower tests remains unresolved.

| Evidence | Prior result | Comparison here |
|---|---|---|
| [Wang et al. 2018](https://arxiv.org/abs/1801.01066) and [Klement et al. 2022](https://arxiv.org/abs/2112.05073) | Hot companion candidate in ultraviolet spectra, then resolved in infrared. UV light ratio estimated at 4.2 ± 2.6%. | At 20,000 and 45,000 K, the infrared ratio predicts 3.6–4.0% in the far UV without a disk. |
| [Klement et al. 2024](https://arxiv.org/abs/2312.08252), Tables 5 and A1 | 359.260 ± 0.041 d, axis 7.426 ± 0.032 mas. Adopted mass ratio 0.12, masses 6.26 and 0.76 Suns. | The 12 resolved positions alone give 358.88 ± 0.33 d and 7.42 ± 0.06 mas. We carry the published orbit into Gaia. |
| [Harmanec et al. 2025](https://arxiv.org/abs/2506.06722), Table 8 | Already warned about distance. Fixed orbit gives primary velocity amplitude 5.10 ± 0.88 km/s. Free period 358.98 ± 0.27 d gives 5.40 ± 0.87 km/s and masses near 5.6 and 0.66 Suns. | We recover 5.10. Accounting for the large scatter on historical plates gives 3.07. Grouping modern spectra by night and spectrograph gives 4.13 ± 0.65. |
| [Gaia DR4](https://gea.esac.esa.int/archive/) · [source and supplementary entries](gaia.csv) | Main parallax 4.210 ± 0.032 mas, RUWE 1.08. Supplementary orbital alternative 359.66 ± 5.08 d, light-center axis 0.59 ± 0.27 mas, parallax 3.72 ± 0.36 mas. | Before zero-point correction our paired fits give 4.176 and 3.764 mas. The catalogue solutions share the Gaia measurements. |
| [Bhattacharya & Bhattacharyya, 21 Dec 2026](https://arxiv.org/abs/2612.35582), §4.8, Tables 3 and 9 | Five of these six systems already analyzed. For 28 Cyg, corrected parallax 3.936 (+0.162/−0.166) mas, axis 0.496 (+0.121/−0.098) mas in Table 9. The inferred G-band fraction of 4.0 (+1.3/−1.6)% uses an undiluted 0.796 mas orbit. | Our baseline axis is 0.553 ± 0.112 mas. That 0.796 mas assumes the 0.12 mass ratio. Allow the ratio to vary and less companion light can produce the same wobble. |

## How the measurement works

Gaia sees a single point of light. The bright star travels opposite the faint one around their common center of mass. Light from the faint star pulls the measured point back toward the middle. We used the CHARA positions to set the direction, then fitted only **how far** the light center moves, alongside two sky coordinates, two proper motions and parallax. The orbit and parallax patterns have correlation **+0.842** after subtracting position and motion. Without the orbit, 0.746 times its fitted axis leaks into parallax.

For HD 191610 (Gaia 2059262344012317312) we used 778 detector readings in 88 of 93 visits. We fitted visit medians with a 0.10 mas noise floor and took the largest of scatter-scaled and whole-group or whole-year deletion errors for the axis. Adding the orbit reduced weighted squared error (χ²) from 133.73 to 89.32 for 82 remaining degrees of freedom.

* **Out-of-time test.** The [early fit](forecast.csv) gave +0.575 ± 0.156 mas. On the last 40 visits, refitting the five sky terms for each alternative gave χ² **55.93 predicted, 65.71 zero, 104.25 reversed**. Fitting those visits alone gives only +0.48 ± 0.28 mas. They are new visits with shared calibration.
* **Controls.** Period-blind searches recovered HD 9939 and φ Persei. None of 64 matched bright stars beat 28 Cyg on signed amplitude divided by its error. Three beat its raw amplitude and nine beat its raw improvement. These are realistic sky comparisons, including other binaries. They cannot measure tiny false-alarm probabilities. Just 995 of 2,048 perturbed 0.55 mas injections passed the full screen.
* **Weakest point.** Extra terms that repeat with scan direction reduce the parallax shift from 0.412 ± 0.079 to 0.293 ± 0.128 mas. This misses the required three grouped errors. A calibration learned on the other stars gives 0.352 ± 0.068 mas. A fresh annual ellipse also fits nearly as well as a free 359-day ellipse (χ² 77.46 vs 73.81). The independent resolved orbit matters.

## Physical scale

| Quantity | Estimate and dependence |
|---|---|
| Bright star | B3 IVe, G = 4.93. About 20,470 K and 6 solar radii at the central distance using [Wang et al. 2021](https://arxiv.org/abs/2103.13642). Rapid rotation makes a single temperature approximate. |
| Relative orbit | Circular model, inclination 118.7 ± 0.2°, projected node 146.0 ± 0.3°. Physical semimajor axis 1.95 ± 0.05 AU in the baseline fit. |
| Distance | Corrected parallax 3.816 ± 0.096 mas, about 262 pc or 855 ± 21 light-years. Alternative fits span 823–866 light-years before individual uncertainties. |
| Combined mass | 7.62 ± 0.60 Suns from the baseline. Alternative fit centers 6.79–7.91 vs 5.39–5.72 without orbital motion. Paired changes of about 24–44.5%. |
| Stripped star if it supplies 1% of G | Baseline 0.64 ± 0.16 Suns, mass ratio 0.092 ± 0.018. Using the field calibration gives 0.53 ± 0.12. |
| If it supplies 4% instead | Baseline 0.87 Suns, mass ratio 0.129. Field calibration gives 0.75 Suns. The listed alternatives are scenarios, not confidence bounds. |

Divide the relative angular axis by parallax to get the orbital size in Earth–Sun distances. Cube that size and divide by the squared period in years to get total mass in Suns. **No assumed mass ratio enters this step.** We added 0.0515 mas to both parallaxes using Gaia’s [tentative bias](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_main_source_catalogue/ssec_dm_gaia_source.html). The orbit fit may need a different correction. A common 0.05 mas change moves the central mass another 0.30 Suns. The ±0.60 combines 0.57 from Gaia group deletions with 0.19 from CHARA night deletions, separate from calibration and model choice.

## What separates a faint star from a light one?

The companion’s **mass fraction** equals its G light fraction plus the measured light-center axis divided by the resolved axis. We can also infer its mass fraction from the bright star’s velocity amplitude divided by the relative orbital speed projected along our line of sight. These are two ways to estimate the same quantity.

| Modern spectral tracer, 170 instrument-nights | Speed amplitude (km/s) | Companion G light inferred from speed and Gaia | Companion mass (Suns) |
|---|---:|---:|---:|
| Hα emission wings | 4.13 ± 0.65 | 0.56 ± 2.10% | 0.61 ± 0.10 |
| Absorption lines | 4.69 ± 0.66 | 1.63 ± 2.13% | 0.69 ± 0.10 |
| Hα using field calibration | same | 1.79 ± 1.91% | 0.59 ± 0.10 |
| Absorption using field calibration | same | 2.88 ± 1.94% | 0.67 ± 0.10 |

These conditional errors allow unphysical negative light fractions to show the precision honestly. The four rows share data. Disk asymmetry, missing velocity minimum and historical weighting add uncertainty. Predicting one season at a time, the 359-day orbit reduces the Hα velocity error to 2.93 km/s from 3.43 for a free-phase annual wave and 3.73 for constant velocities with instrument offsets.

**The independent color test.** The companion is hotter, so it should contribute more blue than infrared light. Converting CHARA’s 0.78% H-band ratio through 108 pairs of stellar atmospheres gives **0.84–1.16%** in Gaia G without extra disk light. Using the entire observed H range gives 0.69–1.67%. To hide a 4% optical contribution in that mean infrared ratio requires gas to supply roughly **72–80%** of the primary side’s H light if it adds none in G. That would brighten it by 1.37–1.73 magnitudes. The [2MASS](https://irsa.ipac.caltech.edu/Missions/2mass.html) H magnitude of 5.155 ± 0.016 is already compatible with the star alone (4.62–5.42). **The survey and CHARA did not observe simultaneously.** A variable disk or gravity darkening could upset the comparison.

## What could overturn this?

1. **Distance.** A calibration error repeating with scan angle can imitate part of the orbit. A longer astrometric series and an independent distance that retain the larger parallax would overturn the mass revision.
2. **Division of mass.** The old plates pull the velocity amplitude up. A reliable speed curve through both extrema could move the mass split toward the higher companion value. The archival ultraviolet velocities cover only one side well.
3. **Division of light.** Simultaneous visible and infrared measurements could show a much brighter gas disk or extra hot-star light. The infrared conversion alone cannot exclude 4%.

[Design, six-star results and prior-work search](JOURNAL.md) · [Offline replay and data provenance](REPRODUCE.md)

## External Handoff

1. **CHARA Array, Robert Klement and collaborators** — measure visible and infrared contrast together near maximum angular separation.
2. **Georgia State’s Be-star group, Douglas Gies and collaborators** — separate the changing gas emission from narrow stellar absorption.
3. **Ondřejov and DAO spectroscopy teams** — target both velocity extrema near 5 January and 4 July 2027, checking twilight and visibility first.
4. **HST/STIS hot-star observers** — test the predicted opposite ultraviolet velocities at accessible phases and measure continuum dilution.
5. **Gaia non-single-star team** — compare the supplementary orbit with a longer bright-star solution allowing scan-dependent offsets.
