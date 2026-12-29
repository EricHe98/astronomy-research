# V2384 Orionis · The gap between two eclipses has probably grown

**Probable · The second eclipse now comes roughly 2½–3 hours later relative to the first.** Two young brown dwarfs in Orion pass in front of one another every 9.78 days. Around 2005 the shorter wait between their eclipses was **77.96 hours**. NASA's TESS measured **80.55 ± 0.60 hours** in 2025–26 and **80.85 ± 1.17 hours** in November 2026. Both measurements were set aside until we committed two predictions. A constant orbit predicted 78.04 hours. A slowly turning orbit predicted 80.61 and 80.74.

**Why it matters.** A brown dwarf is too light to sustain ordinary hydrogen burning. These two are still contracting. Gravity stretches each one slightly toward its companion, and rotation makes each bulge around its equator. Those bulges can turn the long axis of the orbit. How easily each body deforms depends on how much of its mass is concentrated near its center. Eclipse timings could therefore tell us something about the insides of two objects we cannot see separately.

**The main doubt is where the light comes from.** Dark patches on a rotating dwarf can move the deepest part of an eclipse away from the instant the two centers line up. The timings shift the same way in infrared images from another telescope, where the contrast of cool spots should change. Those images are sparse. A turning orbit is **suggestive**, and a measurement of the interiors remains conditional.

![The two later TESS sectors follow the forecast for a lengthening gap. A difference image locates the missing light. The two eclipse profiles move in opposite directions relative to their shared clock.](eclipses.png)

*A* shows one measurement for the historical fit and one per TESS sector with empirical timing errors. The shaded bands show one local standard error of the predictions made using only the black points. *B* shows the mean lost light in detector coordinates before separating nearby stars. The white ring marks the brown dwarfs. *C–D* use only the reserved sectors. We remove one common time shift per sector, divide each eclipse by its fitted depth and show standard errors across events. The two shifts illustrate one gap measurement. Their apparent symmetry follows from removing the shared shift.

## What was known, and what this adds

The binary is [2MASS J05352184−0546085](https://simbad.cds.unistra.fr/simbad/sim-id?Ident=V2384+Ori), also called 2M0535−05. Eclipse A always means the eclipse preceding the shorter gap, regardless of depth.

| Prior work | Earlier measurement or prediction | This analysis |
|---|---|---|
| [Stassun, Mathieu & Valenti 2006](https://doi.org/10.1038/nature04570) and [2007](https://arxiv.org/abs/0704.3106) | Discovery and velocities. The smaller dwarf is hotter. 2,404 I-band readings. | Recover both eclipses from the original light curves and follow their relative timing through 2026. |
| [Gómez Maqueo Chew et al. 2009, Table 6](https://arxiv.org/abs/0905.0491) | Period 9.779556 ± 0.000019 d. Their rounded orbit implies a 77.91 h gap. | A free two-dip search gives 9.779598 d. The original I and infrared data give 77.96 ± 0.10 h at January 2005. |
| [Heller et al. 2010](https://arxiv.org/abs/1002.1246) | Adopted an apsidal constant of 0.143 for these objects. Discussed tidal heating and spin tilt. | That structure predicts about 2.9 h of growth in 20 yr for aligned spins. Our conditional fit gives 2.52 h. |
| [Mohanty & Stassun 2012](https://arxiv.org/abs/1208.0300) | Eclipse spectra challenge spots as the explanation for the temperature reversal. | A different question remains. Could uneven surfaces bias these timings? We test it below. |

The contribution is the long-baseline differential timing measurement and its reserved prediction test. [The search record](JOURNAL.md#history-and-priority) details prior work and incomplete coverage. **Priority remains unresolved.**

## The deciding measurements

| Dataset | Events A / B | Measured A to B (h) | Best static forecast (h) | Turning forecast (h) |
|---|---:|---:|---:|---:|
| Ground, 1994–2006, evaluated at January 2005 | 3,718 readings | 77.96 ± 0.10 | Fit input | Fit input |
| TESS 6, Dec 2018–Jan 2019 | 2 / 2 | 79.32 ± 0.66 | Fit input | Fit input |
| TESS 32, Nov–Dec 2020 | 2 / 3 | 80.27 ± 0.68 | Fit input | Fit input |
| **TESS 98, Nov 2025–Jan 2026** | **3 / 4** | **80.55 ± 0.60** | 78.04 | 80.61 |
| **TESS 110, Nov 2026** | **3 / 3** | **80.85 ± 1.17** | 78.04 | 80.74 |

The two withheld sectors improve the summed squared prediction error by **23.45** in units of the sector variances. The predeclared bar was 9. Including the shared forecast covariance gives 22.69. Sector 98 supplies 17.63 of the original gain. Sector 110 is less precise and would miss the bar alone. These are predictive scores. Four TESS sectors share an instrument, field and reduction.

**Independent infrared check.** We returned to NEOWISE images, including times when the source catalog missed the target. Across eight visits in 2014–24, fitting both infrared bands implies **+2.56 h per 20 yr** relative to the historical clock. The two bands separately give +2.51 and +2.73 h. Sign reversals of whole visits around a static fit give 1.36 h RMS and 6/256 equal or larger fit improvements. This retrospective check shares the early reference and uses different photons. Only two visits sample the center of eclipse A well. We keep it out of the forecast score.

## Methods and uncertainties

1. **Start with the early clock.** A search for one repeating dip picked 3.260 days because the two eclipses are nearly one-third of a cycle apart. Fitting two free profiles resolved the alias. Fit the early four-band fluxes with separate periods for A and B, fitted widths, band depths and seasonal rotation terms. The I-only and infrared-only gaps differ by 0.12 h. The 0.10 h allowance covers the shift of either from the joint value.
2. **Separate the light.** In each 15 × 15 pixel TESS cutout, remove slow background and ten common time patterns measured more than three pixels from the target. Fit the camera response at the Gaia position together with nearby stars and a sky plane. For each eclipse type, the stacked dimming falls within 0.39 pixel of the target after modeling neighbors. The nearest fitted neighbor is at least 1.51 pixels away. Closer unresolved light is possible.
3. **Time both eclipses.** Use BJD on the TDB scale. Integrate the projected overlap of two disks over the exposure. Fit a free depth, local linear baseline and time shift within ±4 h. Coverage alone accepts 22 of 27 opportunities. Average the time residuals by type within each sector and subtract A from B. A shared clock error cancels. All nine cycles with both eclipses have wider gaps than the early reference. Individual shifts scatter substantially.
4. **Believe the scatter.** Use the largest of fit errors, repeat-event scatter, alternative reductions and shapes, a 0.42 h floor and recovery errors from artificial eclipses on real backgrounds. Repeat the complete signed orbit search under simulated constant timing. None of 4,096 resamples matches the measured improvement. They reuse just 83 overlapping placements per sector. This tests the specific background and spot simulations and cannot establish a universal false-alarm rate. [The journal](JOURNAL.md) records failed checks, missing events and interventions.

## Physical interpretation and what could overturn it

| Quantity | Value | Source or assumption |
|---|---:|---|
| Distance | ~422 pc, about 1,380 light-years | Inverse Gaia DR4 parallax 2.372 ± 0.162 mas |
| Masses | 0.0572 and 0.0366 Suns, about 60 and 38 Jupiters | Gómez Maqueo Chew et al. |
| Radii and temperature ratio | 0.690 and 0.540 solar radii, smaller body 5.0 ± 0.4% hotter | Same orbital and light-curve fit |
| Eccentricity, inclination, initial periastron angle | 0.3216 ± 0.0019, 88.49 ± 0.06°, 215.3 ± 0.5° | Same fit, near edge-on |
| Spin periods and projected separation scale | 3.293 and 14.05 d, *a* sin *i* = 0.0407 au | Same study |
| Apparent turning rate if eccentricity is fixed | +0.265 ± 0.041°/yr | All five gap points, profile error only |
| Effective internal structure constant, if aligned and isolated | ~0.13 (0.10–0.15 sensitivity range) | Weighted apsidal constant, half the potential Love number |

**1. Spots are the strongest objection.** The faster spin nearly repeats three times per orbit. A persistent bright side might keep biasing the same eclipse. Forcing the two profiles to be skewed in opposite directions by up to 22% reduces the inferred rate to 0.20°/yr. At 40% it falls to 0.15°/yr. At 70% the timing evidence for turning becomes weak. Simultaneous visible and infrared timings of both eclipses, repeated at different rotation phases, can test this.

**2. Changing shape can masquerade as turning.** At fixed orientation, reducing eccentricity from 0.322 to 0.301 in 20 years gives the same gap change. The durations are too noisy to decide. A new double-lined velocity orbit can measure eccentricity and the direction of closest approach separately.

**3. The interiors are the most conditional inference.** [Claret et al. (2021), equations 5–6](https://arxiv.org/abs/2107.10765) give a classical rate of about 2.10°/yr times the effective apsidal constant for these radii and aligned spins. General relativity adds just 0.001°/yr. Removing the rotational contribution would raise the inferred constant to 0.20. A third body could also turn the orbit. A ten-Jupiter-mass companion at roughly 0.62 au could supply a torque of the right order. Gaia lists no main or supplementary orbital or acceleration solution, which does not exclude one. The result alone cannot measure tidal heating or explain the temperature reversal.

[Reproduce the analysis](REPRODUCE.md) · [Research record and predeclared tests](JOURNAL.md) · [Compact measurements](observations.npz)

## External Handoff

1. Keivan Stassun and collaborators at Vanderbilt could compare the original eclipse profiles with the new timings.
2. Yilen Gómez Maqueo Chew and collaborators at UNAM could test whether spots and changing colors account for the shift.
3. The Las Cumbres Observatory network could cover both eclipses in multiple bands across longitudes.
4. A near-infrared spectroscopy team with CRIRES+ could measure both velocities around periastron and check for a third body.
5. A new velocity orbit showing the predicted turn with stable eccentricity would favor the tidal interpretation. A stable orbit with color-dependent timing would favor surface structure.
