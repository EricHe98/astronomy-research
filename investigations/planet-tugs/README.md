# HD 206893 · How two photographed companions can look like one orbit

A giant planet circles this star about once every six years. A brown dwarf takes about thirty. Both pull the star off course. **Watching the star alone, an astronomer could fit those two tugs with one apparent orbit of fourteen years.** We know there are two companions because telescopes in Chile have seen both.

**Established for these observations.** At the times and angles Gaia looked, a single ellipse can reproduce the predicted double wobble to within **0.007 milliarcseconds** root mean square (RMS). That is about eight times smaller than the typical scatter for similar bright stars. Even adding 44 nights of stellar velocities and a 25-year measure of motion leaves a convincing one-orbit imitation. Fourteen years is one example among many. Gaia reports an uncertainty on the period larger than the period itself.

**Probable contribution from planet c.** Its predicted pull explains why the outer brown dwarf B alone misses 30 later Gaia scans by 0.99 milliarcseconds RMS. Including c brings that down to **0.13**. The same prediction improves the error on 11 later nights of spectra from **86 to 31 metres per second**. The nights cover only two short runs. The older observations helped set the published predictions.

**Inconclusive exact mass.** With all the data we get about 11 Jupiter masses for c, close to Kral and colleagues. The sky measurements by themselves give 9.4, moving from 7.2 to 10.9 when we leave out one year of companion positions at a time. That matters because this planet's brightness has been used to argue that its interior burns heavy hydrogen. The motion alone cannot settle that question.

![The two measured arcs, later Gaia displacements, stellar velocities and sensitivity of the planet's mass to the data used](motion.png)

*Read B first. The open circles are later Gaia measurements. They follow the diagonal predicted by both companions. The crosses show why a one-orbit fit to all the scans is deceptive. The axes remove the straight path and annual parallax fitted to the earlier scans. Bars include a 0.10 mas working error and its propagation through that fit, conditional on the predicted orbits. A shows star-relative GRAVITY positions and fitted arcs, with position errors smaller than the symbols. C includes one off-scale twilight night and marks the two later seasons. D compares published intervals with local fit errors. Shared systematics make the latter optimistic.*

[Design and stress tests](JOURNAL.md) · [Offline replay and data sources](REPRODUCE.md)

## What was already known

| Source | Previous result | Comparison here |
|---|---|---|
| [Milli et al. 2017](https://doi.org/10.1051/0004-6361/201629908) and [Grandjean et al. 2019](https://arxiv.org/abs/1906.02058) | An imaged outer companion and an unexplained stellar velocity trend. Rapid pulsations complicate the velocities. | The outer orbit predicts only +66 m/s of the +194 m/s change between 11 May 2018 and October 2022. |
| [Hinkley et al. 2023](https://doi.org/10.1051/0004-6361/202244727), Table A.1 | Discovered c with GRAVITY. B and c at 28.0 and 12.7 (+1.2/−1.0) Jupiter masses, periods 25.6 and 5.74 years. | Their printed two-orbit medians predict the later velocities well. The later sky positions are less well matched. |
| [Kral et al. 2026](https://doi.org/10.1051/0004-6361/202557127), Tables 2 and D.2 | More positions of B. Masses 19.5 (+1.4/−1.3) and 11.1 (+0.4/−0.5), periods 30.5 and 6.28 years. | Our primary fixed prediction. The newer Gaia scans support the size and direction of c's pull. |
| [Gaia DR4](https://gea.esac.esa.int/archive/), source 6843672087120107264 | A poorly constrained single orbit of 5,261 ± 8,706 days and angular radius 1.70 ± 2.21 mas. Also a separate acceleration solution. | The two known companions can generate this kind of short-arc fit. No evidence here for an additional object on a 14-year orbit. |

The contribution is to **test the forward predictions and construct the misleading single orbit**. The discoveries and earlier mass estimates belong to the teams above. [Priority remains unresolved](JOURNAL.md#literature-and-priority) for this comparison.

## How we tested the tug

Gaia measures position along one direction at a time. We projected each published orbit onto that direction, moving the star oppositely in proportion to the companion's share of the mass. For each fixed external prediction we fitted only the star's starting position, drift and annual parallax on the first 36 crossings, then predicted the 30 beyond the Gaia EDR3 interval. The original orbit studies used EDR3 summaries. We kept the later scans out of the prediction fit. The Gaia catalogue alternative used all the scans, so its row is a retrospective comparison.

Separately, we measured 154 public HARPS spectra against a common template made through 2019. In each of 23 wavelength intervals we measured the slight displacement of the absorption lines. We combined them by medians, first per exposure and then per night. Each prediction received one velocity zero point from the first 33 nights. Earlier spectra overlap prior work. The eight October 2022 nights postdate the original discovery preprint.

| Model | Later Gaia RMS (mas) | Full Gaia χ²¹ | Later HARPS RMS (m/s) | October 2022 alone (m/s) |
|---|---:|---:|---:|---:|
| Uniform motion | 1.249 | 832.1 | 136.8 | 118.7 |
| Kral B alone | 0.993 | 576.6 | 85.8 | 58.7 |
| Kral c alone | 0.385 | 81.0 | 60.6 | 57.4 |
| Kral B + c | **0.134** | 26.0 | **30.8** | 31.8 |
| Hinkley B + c | 0.411 | 144.9 | 32.4 | 28.8 |
| Gaia single orbit, favorable orientation | 0.142¹ | 24.3 | 37.3 | 37.9 |

¹ Full Gaia costs refit the five background terms on all 66 scans with a common 0.10 mas error. For a fixed external orbit this leaves 61 degrees of freedom. The single orbit has already been optimized on these data. The numbers compare specific curves, without the covariances of the published orbital elements. They cannot reject a study's entire range of solutions.

**How unusual is the match?** Even letting B's strength float, the predicted c signal reduces working χ² by 380. The fitted scale of c is 0.89, or 0.87–0.91 across half-year deletions. A blind curvature fit to the benchmark HD 72946 recovered the right direction. Of 64 comparable stars, three passed all our cuts with B alone injected, and two beat 380. Adding the full predicted pair gave 55 passes. Some controls have large intrinsic motion, so those counts cannot give a pure noise probability.

## The strongest objection

Could one freely chosen companion explain the star just as well? **Yes.** With noiseless positions from the known pair at the actual scan times, a freely oriented 14.4-year orbit leaves 0.0066 mas RMS. On the real Gaia positions, nine trial periods from 5.74 to 40 years all leave 0.055–0.058 mas RMS. The partial arc measures curvature much better than period.

We then required one physical ellipse to explain the sky motion, the velocities and the long drift from Hipparcos to early Gaia. The 14.4-year fit costs 71.3 in working χ² on those 112 host measurements. A 30.5-year fit costs 69.8. The two-companion model constrained also by the resolved positions costs 69.7 on the same host measurements. This comparison illustrates the ambiguity. The single ellipse cannot account for the **two resolved tracks** in panel A. In another system without images, a good single-orbit fit could give the wrong period and companion mass.

## Physical interpretation

We integrated the gravity of all three bodies and fitted the 17 relative GRAVITY positions and 66 Gaia crossings. We then added the velocities and an approximate long-baseline constraint. For the latter we allowed for the companions' motion at both ends of the Hipparcos–Gaia baseline and checked the reference frame on 62 stars. The two fits share data. The second adds leverage but also an approximate treatment of Hipparcos sampling.

| Quantity | Positions alone | Including velocities and long baseline |
|---|---:|---:|
| Stellar mass (Suns) | 1.26 | 1.31 |
| Parallax (mas) | 24.585 | 24.582 |
| Mass of c (Jupiters) | 9.4 ± 0.7 | 11.0 ± 0.5 |
| Mass of B (Jupiters) | 24.0 ± 4.5 | 16.9 ± 2.2 |
| Orbital size c / B (au) | 3.65 / 10.91 | 3.75 / 10.76 |
| Period c / B (years) | 6.19 / 31.76 | 6.34 / 30.58 |
| Eccentricity c / B | 0.287 / 0.091 | 0.271 / 0.069 |
| Inclination c / B | 145.3° / 142.5° | 142.0° / 141.9° |

The quoted errors describe the immediate neighborhood of each fit. Omitting whole years of one data source at a time gives **10.4–11.4 Jupiters** for c in the combined fit. The wider 7.2–10.9 range from positions alone shows what the extra data and assumptions buy. The two masses trade off against each other. [Full error budget and alternatives](JOURNAL.md#what-moves-the-masses).

The star is about 133 light-years away. Hinkley et al. estimated c's light output at roughly 1/26,000 of the Sun's and found that cloudy models with deuterium burning could explain it at a system age of 155 ± 15 million years. A dynamical mass is one input to that calculation. Composition, age and initial heat also matter.

## A prediction that can fail

Around **15 August 2027**, measure the star's velocity relative to the eight October 2022 nights on a common instrumental scale. The published two-companion curves predict **+142 and +165 m/s**. Our combined fit predicts **+131 m/s** (+120 to +148 under year deletions). The printed Gaia ellipse, on the orientation favored by the early spectra, predicts **−46 m/s**. A refitted 14.4-year ellipse gives −47 (−61 to −29 under year deletions), and a 30.5-year imitation gives −5 (−13 to +5). Positive means redder.

A repeated redward change above 100 m/s would challenge those specific single orbits. A blueward change near 46 m/s would challenge the published pair predictions and force a check of orbital phase and the velocity zero point. A single night can be distorted by stellar pulsations. Other single orbits can predict positive changes. Measuring **where c is** at the same time would address the mass uncertainty much more directly.

## External Handoff

1. **GRAVITY Collaboration and exoGRAVITY** could recover c near 93 mas west and 68 mas south in August 2027, allowing at least 10–15 mas for model spread.
2. **The HARPS team at ESO La Silla** could tie several dark nights to the 2022 spectra, checking line shapes and averaging over pulsations.
3. **The Gaia non-single-star team** could test the single-orbit imitation with the full calibration covariance and a longer scan baseline.
4. **The Hipparcos–Gaia Catalog of Accelerations team** could replace our uniform Hipparcos window with its actual scan geometry.
5. **The Hinkley and Kral teams** could combine the new separation and velocities with their original orbit samples before revisiting the luminosity of c.
