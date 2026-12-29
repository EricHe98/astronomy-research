# HD 144548 · Two young stars traded their fast crossing for a slow one

A close pair of stars circles a larger star every 34 days. In 2014 the pair raced across the **front** of the larger star and took its time passing **behind**. By 2023–25 the order had reversed. The stars move fastest near their closest approach. The simplest explanation is that the oval path itself turned by **about a quarter circle in eleven years**.

**Established** — The two kinds of eclipse changed in opposite directions. Fitting the same stellar sizes, the front crossing slowed from about **124 to 90–93 km/s**, while the rear crossing sped up from **83–84 to 119–121 km/s**. These are the projected speeds of the small stars’ shared center of mass relative to the large star. Each small star also moves around its partner. That motion puts several dips in a single crossing and lets us measure speed from more than duration alone.

**Probable** — The line from the large star to closest approach advanced by about **100°**. An orbit turning by roughly **9–11° per year** explains the eclipse shapes, their spacing and Gaia’s velocities. Treat this as a model range. The biggest risk is a biased speed from fitting incomplete eclipses of moving, spotted stars. All three useful CHEOPS crossings are partial. The rate is still 10.5°/yr if we drop CHEOPS entirely.

[Alonso et al. (2015)](https://doi.org/10.1051/0004-6361/201527109) identified the triple and measured its turning rate in two outer orbits. The added test here is the **reversal over a decade**. The small stars pull on the large one from slightly different places. Treating them as two masses predicts almost exactly this turn. That matters for attempts to measure the stars’ interiors. The ordinary gravity of the pair already accounts for most or all of the motion. **Inconclusive** for any additional torque or internal structure constant. **Priority unresolved** for the long-baseline measurement, especially given [Hans Deeg’s dedicated CHEOPS program](https://doi.org/10.57780/esa-shght68).

![Top view of the turning orbit, nine speeds with fixed and turning predictions, two observed eclipses, Gaia velocity residuals and the ordinary eclipse timing test.](orbit.png)

*Read B first. The vertical marks show the fixed orbit. The diamonds follow the reversal. A sketches the relative orbit viewed from above. In C and D both models can move in time, but their speeds come from the forecasts. E shows the Gaia velocity fit. F compares the timing of 18 smaller eclipses with the two predictions after fitting an offset and slope to each. C–D bars show the scatter about the turning fit. F uses the observed K2 timing scatter. The gray gap contains the missed TESS crossing.*

## What was known

| Source | Earlier measurement | Comparison here |
|---|---|---|
| Kiraga (2012), ASAS, as reported by Alonso et al. | 0.81292 d with possible double period | K2 search gives 1.626 d and its 0.814 d half-period. The similar stars eclipse each other twice each orbit. |
| [Alonso et al., A&A 584 L8](https://arxiv.org/abs/1510.03773), Tables 1–2 | 33.945 ± 0.002 d, eccentricity 0.2652 ± 0.0003, 0.0235 ± 0.002°/day or 8.58 ± 0.73°/yr | 33.95 d between closest approaches, eccentricity ≈0.25, 9.6°/yr. Agreement in scale, with different baselines and dynamics. |
| [Gaia DR4](https://gea.esac.esa.int/archive/), source 6243302076522733056 | Astrometric orbit 33.861 ± 0.010 d, eccentricity 0.191 ± 0.048, axis 1.097 ± 0.023 mas. Separate velocity orbit 33.886 ± 0.014 d, eccentricity 0.343 ± 0.052, amplitude 58.4 ± 2.5 km/s | 33.869 d to lap the sky, 1.10 mas center-of-light axis, 56.1 km/s. Gaia’s combined fit failed. We refit the visits, counting neither catalog orbit as a new observation. |
| [Mathur (2026), research note v2](https://doi.org/10.5281/zenodo.25361447) | Gaia’s apparently massive companion is the known pair. | We adopt that identification. No dark companion is required. |
| ESA / Deeg, [CHEOPS PR230004](https://doi.org/10.57780/esa-qwlth7r) | Targeted the triple for a measurement of stellar structure. | We use four public visits, including the one that missed the outer event. No claim to have selected these dates independently. |

## What made this a test

We compared a fixed ellipse with one allowed to turn at a constant rate. Both could change period, shape, starting orientation and epoch. The initial fit used the 2014 K2 geometry, six published velocities of the large star, 19 Gaia velocities and 54 Gaia sky scans. Turning cut the weighted squared residual sum from **53.53 to 30.84**. The velocity data carried most of that gain. The scans plus the K2 anchor alone gained only 2.73.

**Timing nearly fooled us.** In [our recorded commit sequence](JOURNAL.md), we wrote down both predictions before retrieving sector 91 of TESS. They overlapped in time but differed by 40 km/s. TESS missed the front event in a six-day gap. The rear event on 2 May 2025 landed **closer in time to the fixed prediction**, inside both forecast ranges. Its light curve traced the faster crossing.

| Rear event in TESS | Turning | Fixed | Measured |
|---|---:|---:|---:|
| Passage time, BJD − 2454833 | 5964.509 | 5965.448 | 5965.101 ± 0.040 |
| Conditional 95% time range | 5963.66–5965.59 | 5964.50–5966.35 | — |
| Speed in km/s, conditional 95% forecast range | 121 (107–129) | 81 (80.6–81.4) | 121 ± 9 |
| Light residual RMS after sliding each model in time | 0.79 parts per thousand | 6.63 parts per thousand | Same photons as speed |
| Smaller eclipses, timing RMS | 1.05 min | 3.17 min | Different events in this sector |

The reserved speed score improved by **19.6** against the working threshold of 9. This is the difference in squared prediction errors scaled by the measurement and forecast variances, not a detection significance. Fourteen changes to the baseline, geometry and stellar brightness left the gain above 17.7. A straight inner clock also gave 121 km/s.

We then used the TESS result to predict the four earlier CHEOPS visits before opening their light curves. At the two **front** events the updated model expected about 85 km/s against 124 for a fixed ellipse. Both were slower than in 2014. The gap from front to rear shortened from 13.35 to 12.38 days. A period drift alone struggles to change that spacing and reverse both speeds.

### Every measured outer passage

Times refer to alignment of the large star and the pair’s center along the projected orbital track. The darkest moment need not occur then. Dates are barycentric calendar dates. The ± columns use working systematic floors.

| Telescope / date | Pair | BJD − 2454833 (days) | Speed (km/s) |
|---|---|---:|---:|
| K2 · 2014 Sep 2 | Behind | 2069.601 ± 0.040 | 84 ± 9 |
| K2 · Sep 22 | In front | 2090.067 ± 0.030 | 124 ± 9 |
| K2 · Oct 5 | Behind | 2103.422 ± 0.040 | 83 ± 9 |
| K2 · Oct 26 | In front | 2123.965 ± 0.030 | 124 ± 9 |
| K2 · Nov 8 | Behind | 2137.285 ± 0.040 | 84 ± 9 |
| CHEOPS 02 · 2023 Apr 18–20 | Missed | Only two ordinary eclipses timed | — |
| CHEOPS 03 · May 9 | In front | 5240.932 ± 0.040 | 93 ± 9 |
| CHEOPS 05 · Jun 12 | In front | 5274.790 ± 0.040 | 90 ± 9 |
| CHEOPS 04 · Jun 24 | Behind | 5287.171 ± 0.060 | 119 ± 12 |
| TESS · 2025 May 2 | Behind | 5965.101 ± 0.040 | 121 ± 9 |

### Physical scale

| Quantity | Adopted or inferred value |
|---|---|
| System | Upper Scorpius, about 458 light-years from Gaia’s 7.128 mas orbital parallax, G = 8.53. Age 8–11 million years, large star about 6,140 K from the literature summarized by Alonso et al. |
| Large star / small pair | 1.44 / 0.984 / 0.944 solar masses and 2.41 / 1.319 / 1.330 solar radii (Alonso et al.). |
| Inner / outer relative semimajor axes | 0.03371 / 0.3075 au. The outer length scale carries a shared 0.42% error. |
| Outer fit | Eccentricity 0.254 ± 0.008, initial angle 129.6 ± 1.6°, mean sidereal period 33.8692 ± 0.0006 d and implied anomalistic period 33.953 d. Local fit errors only. |
| Orientation change | 102° in 10.61 years. Local slope 9.62 ± 0.43°/yr, with roughly 1°/yr sensitivity to model and coverage. A full turn would take about 37 years at this rate. |

## Methods and strongest objections

**Were we fitting the expected answer?** A period search without a supplied answer recovered 33.815 d in Gaia. None of 256 night-group shuffles scored as highly. With Gaussian noise correlated within observing groups, 4/256 fixed and 244/256 turning simulations passed the development screen. Removing both the published and K2 constraints gives 11.73 ± 3.06°/yr from Gaia alone. Raising the velocity and sky floors to 5 km/s and 0.15 mas drops the development gain to **8.42**, below the screen. Blended spectra remain an important uncertainty. The later eclipse test does not use Gaia line shapes.

**Could a changing chord or starspots fake this?** We use the moving silhouettes of both small stars and their mutual eclipses, with a local baseline, free sky impact and light scale. Fits use six-minute means, constant speed over each event and the published dimensions. We tried both small-star assignments. Speed errors on 44 implants in 22 real K2 backgrounds were 3–5 km/s RMS. They share the extraction model. A different CHEOPS aperture and plausible geometry changes leave both front speeds between 89 and 94 km/s. A partial event can still admit a missed phase solution. Complete front and back events in one new season would be decisive.

**Could another clock explain it?** For a nearly edge-on ellipse the two speeds scale approximately as 1 ± e sin ω. At fixed orientation, changing eccentricity alone cannot exchange their order. Fitting the nine passages alone gives weighted squared residuals of 0.80 for turning, 237.62 for fixed and 210.93 for fixed with period drift. These small-sample scores use generous, correlated errors. The very low best score precludes interpreting the gain as a formal probability. Whole-campaign deletions in the joint fit give 9.75–10.49°/yr. The triple could also have time-dependent inclination, spots or another perturber. The [journal](JOURNAL.md) records the failures and alternatives.

**Why stop at a mean turn?** A coplanar point-mass integration using the published masses gives 9.87–10.09°/yr. It checks the scale, without predicting exact eclipse times. Recovering a stellar interior signal would require fitting the changing three-body geometry, brightness maps and line blending together. A robust discrepancy in that fit would change this interpretation.

[Offline replay, observations and credits](REPRODUCE.md) · [Forecasts and stress tests](JOURNAL.md)

## External Handoff

1. Hans Deeg’s CHEOPS team at the Instituto de Astrofísica de Canarias could compare these passage speeds with its full reductions.
2. Roi Alonso’s IAC group could check the 2014 radii and blended velocity scale against the original spectra.
3. Tamás Borkovits and the Baja Observatory triple-star team could test the turn with a joint three-body light and velocity fit.
4. A full pair of outer crossings with simultaneous spectra would separate spot shifts from changed orbital speed.
5. If one geometry predicts both crossings and the small eclipses, test for residual torque. A return to the old speed ordering at the wrong orbital phase would challenge uniform advance.
