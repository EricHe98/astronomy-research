# Five unusually young-looking stars have companions near half the Sun’s mass

**Probable · NGC 188.** In a cluster about seven billion years old, some stars look too young. One explanation is that a neighboring star supplied fresh fuel, then left behind its exposed core. We can test this even after the core fades. Gravity makes the visible star wobble. If its companion shines brightly too, their combined light moves less.

In **five of ten** long-period systems with one visible set of spectral lines, Gaia measured the wobble well enough for our test. The sky motion predicts **0.97 ± 0.07 times** the speed measured in ground-based spectra, close to the full motion expected with very little companion light. The inferred companions weigh about **0.5–0.6 solar masses** using published estimates of the visible stars’ masses. WOCS 4970 and 4581 carry 84% of the statistical weight.

**What this establishes.** The five measurements support the mass scale previously inferred for the population. They disfavor companions as massive as stars now leaving the cluster’s main sequence. **The masses alone leave the companions’ identities open.** A faint red dwarf can have the same mass and leave almost the same wobble as a white dwarf. Hubble independently detected the ultraviolet light of a hot white dwarf in just one of these five, WOCS 4348. The other four cannot be counted as four new white dwarfs. If those four were ordinary red dwarfs, the expected weighted speed ratio would be **0.98**, indistinguishable here from 1.00 for dark remnants.

**A surprise among the controls.** WOCS 4535, a fast-spinning blue straggler outside the original sample, had no published period in a recent formation study. Gaia DR4 already lists a 977-day orbit. Its predicted motion also appears in 23 older spectra. A joint fit gives **990 ± 7 days**. This retrospective result is separate from the five. Priority remains unresolved.

![Gaia motion of WOCS 4970, five speed and mass comparisons, and both orientations of the 4535 orbit tested against WIYN spectra](donors.png)

*A* shows the 58 scans with absolute projection above 0.45 onto the fitted orbital axis. We subtract position, proper motion, parallax and the minor-axis contribution before projecting. All 78 scans enter the fit. Both curves use the measured spectroscopic speed and fitted geometry. *B* includes distance uncertainty, shared across stars. *C* separates measurement errors from changes in the adopted primary mass. *D* compares two possible directions of motion with a constant. The solid and mirror curves use the known Gaia orbit with separate fitted velocity zero points and the same predicted amplitude. [Measurements and figure inputs](REPRODUCE.md) · [All 63 dispositions](ledger.csv)

## What was already known

| Evidence | Earlier result | What this analysis adds |
|---|---|---|
| [Geller & Mathieu 2011](https://arxiv.org/abs/1110.3793) | Inferred mean companion mass 0.53 M☉, mode 0.50, using a distribution of orbital tilts | Five measured tilts give individual estimates of 0.50–0.56 M☉ at the adopted primary masses. This selected subset cannot establish the intrinsic spread. |
| [Gosnell et al. 2015](https://arxiv.org/abs/1510.04290) and [HST/COS](https://arxiv.org/abs/1904.02280) | Seven white dwarfs among 21, four hotter than 12,000 K and three cooler, including a 13,000 ± 500 K white dwarf at 4348. COS gives 0.53 ± 0.03 and 0.42 ± 0.02 M☉ for 4540 and 5379. | 4348 gives 0.52 M☉. Neither COS system passes our precision test, so there is no independent two-star mass calibration. |
| [Geller et al. 2009](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/AJ/137/3743) and [Narayan et al. 2026](https://arxiv.org/abs/2509.12315) | Ground-based periods and minimum masses. Three former binary members have been excluded. | Use the extended WIYN series to fix orbital timing. Compare predicted and measured speeds below. |
| [Linck & Mathieu 2026](https://doi.org/10.3847/1538-3881/ae76cd), Appendix A | Assigned all five to late giant donors using periods and statistical masses. Listed 4535 as variable with unknown period and origin. | Replace the statistical inclination assumption for these five. The data cannot assign the former donor’s evolutionary stage uniquely. |
| [Gaia DR4 orbits](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_non--single_stars/ssec_dm_nss_two_body_orbit.html) and [Wang et al. 2026](https://arxiv.org/abs/2612.07958) | Gaia already lists orbits for four of the five and for 4535. Wang et al. used NGC 188 to benchmark a 258-orbit study. | Test the optical motion against an independent instrument and derive masses. Reusing Gaia’s published inclinations checks the reduction only. |

### What Gaia already provides

The ten-star list intersects Gosnell’s sample with Narayan’s binary membership list. It excludes Narayan’s 224-day SB1 WOCS 5467. The last row below is a separate control. [Gaia DR4 binary processing](https://arxiv.org/abs/2612.04623) gives the following two-body orbits and mass bounds. In all nine matches the solution is Orbital and the mass method ORBITAL_M1. The IsocLum primary estimates allow a range of light ratios, with no single catalogue M₂. WIYN supplies the velocity amplitude of the visible star, breaking the ambiguity between the motion of that star and the motion of the light centre.

| WOCS | Gaia period (d) | IsocLum M₁ (M☉) | Gaia M₂ range (M☉) | F₂/F₁ range |
|---|---:|---:|---:|---:|
| 2679 | 1034.4 | 1.41 | 0.51–1.74 | 0–0.45 |
| 4348 | 1149.7 | 1.54 | 0.51–1.78 | 0–0.47 |
| 4581 | 540.4 | 1.62 | 0.51–2.23 | 0–0.57 |
| 4589 | 613.2 | 1.38 | 0.52–2.08 | 0–0.55 |
| 4970 | 999.1 | 1.53 | 0.59–2.11 | 0–0.51 |
| 5325 | — | — | — | — |
| 5350 | 695.1 | 1.80 | 0.37–2.48 | 0–0.80 |
| 5379 | 121.5 | 1.29 | 0.58–2.89 | 0–0.59 |
| 5434 | 1271.2 | 1.44 | 0.53–1.93 | 0–0.50 |
| 8104 | — | — | — | — |
| 4535 | 977.3 | 1.41 | 0.49–1.69 | 0–0.46 |

## Measurements

WOCS numbers identify stars in the WIYN Open Cluster Study. K is the half-range of the line-of-sight orbital velocity in km/s. Each predicted K was [committed](https://github.com/EricHe98/astronomy-research/blob/5abf27e434237a19e1ec7223e0c1fccb7bd78e0d/investigations/ngc188-donors/forecast.csv) before comparison. Spectroscopy supplied the timing, so only the sky scale and tilt were independently fitted.

| WOCS | Published K | WIYN refit K | Predicted K | Prediction / WIYN | Gaia DR4 tilt → our tilt |
|---|---:|---:|---:|---:|---:|
| 4348 | 6.70 ± 0.40 | 6.78 ± 0.78 | 6.72 ± 1.24 | 0.99 ± 0.22 | 76.7° → 76.6° |
| 4581 | 8.40 ± 0.09 | 8.44 ± 0.13 | 8.04 ± 1.03 | 0.95 ± 0.12 | 66.9° → 70.9° |
| 4970 | 7.74 ± 0.09 | 7.70 ± 0.12 | 7.35 ± 0.66 | 0.96 ± 0.09 | 84.8° → 84.5° |
| 5434 | 7.80 ± 0.30 | 7.78 ± 0.16 | 7.64 ± 2.07 | 0.98 ± 0.27 | 87.8° → 88.1° |
| 8104 | 5.31 ± 0.22 | 5.26 ± 0.27 | 6.21 ± 1.71 | 1.18 ± 0.32 | No orbit → 67.1° |

| WOCS | Period (d) | Eccentricity | Separation (AU) | Visible star (M☉, K) | Minimum M₂ | M₂ (16–84%) | M₂ if M₁ = 1.1–1.6 |
|---|---:|---:|---:|---|---:|---:|---:|
| 4348 | 1145.6 | 0.134 | 2.64 | 1.36, 6775 | 0.50 | 0.52 (0.44–0.61) | 0.46–0.57 |
| 4581 | 546.6 | 0.268 | 1.65 | 1.47, 6561 | 0.49 | 0.52 (0.51–0.56) | 0.44–0.55 |
| 4970 | 1002.5 | 0.090 | 2.42 | 1.33, 6221 | 0.55 | 0.55 (0.54–0.57) | 0.49–0.62 |
| 5434† | 1287.5 | 0.551 | 2.83 | 1.33, 6573 | 0.50 | 0.50 (0.48–0.52) | 0.44–0.55 |
| 8104 | 3491.8 | 0.148 | 5.31 | 1.08, 6081 | 0.50 | 0.56 (0.51–0.69) | 0.57–0.70 |

† WOCS 5434’s fixed-shape fit gives χ² = 127.8/73 with a phase mismatch. Letting timing adjust jointly gives M₂ = 0.53 M☉.

The 16–84% ranges are conservative hybrid error intervals. They are not posterior probabilities. Of 1,024 resampled fits, the numbers at the face-on boundary (no finite dynamical mass) and at or above 1.1 M☉ **including that boundary** are 48/50 for 5434, 25/51 for 8104, 15/19 for 4348 and 0/0 for the other two. Their respective first three 95th percentiles are 0.92, 1.10 and 0.71 M☉. These long tails weaken individual exclusions.

Masses are in solar units. Separation is the relative semimajor axis. Primary masses and temperatures come from [Linck & Mathieu Table 2](https://doi.org/10.3847/1538-3881/ae76cd/data1). The middle intervals condition on those stellar models. The last column varies the primary at fixed orbit. These effects can compound. For the frozen 1.3 M☉ reference the five masses in order are 0.50, 0.49, 0.54, 0.49 and 0.62. Four stars were already close to their minimum masses. Face-on fits still permit much heavier companions.

## How we tested the motion

1. Match the 21 historical stars by position and brightness. Retain failed measurements. Search Gaia alone for the periods of three known binaries, with no period input. All three recover within 3%. Match 42 comparison stars by brightness and color. [Selection and exclusions](JOURNAL.md) cover membership changes, rejected shapes and both unexpected control signals.
2. Fit each WIYN orbit with a robust Keplerian model. At that timing, project the Gaia along-scan positions onto a sky orbit with free size, orientation and tilt, fitting position, proper motion and annual parallax simultaneously. Require ≥20 visits, improvement Δχ² ≥25 over the five-parameter sky model and <35% fractional uncertainty in predicted K.
3. Convert angular size to AU at 1.82 ± 0.073 kpc, about 5,940 light-years. For a dark companion the predicted K is 2π times that size times sin i, divided by the period and √(1−e²). A companion supplying fraction β of the light and fraction B of the mass gives a speed ratio |1−β/B|. For B ≈ 0.28, a 30% reduction corresponds to about 8% of the light on the faint branch. The alternative where the companion dominates the light would challenge the single-lined identification.
4. Solve the velocity mass function $PK^3(1-e^2)^{3/2}/(2\pi G) = M_2^3 \sin^3 i/(M_1+M_2)^2$. This step uses tilt and spectra, so distance cancels. It assumes one orbit, constant component fluxes and spectral lines tracking the visible star.
5. Propagate spectroscopic covariance, including shared shape and speed, through 1,024 sky fits with visit noise and half-year residual blocks. WIYN uses annual blocks. The weighted mean has 0.059 measurement and 0.039 common distance uncertainty. The 0.70 alternative lies 3.76 combined standard errors away under that model. This descriptive contrast has no survey-wide significance interpretation.

**Selection matters.** The rule preferentially keeps well-inclined, large orbits. At the assigned timings none of 42 controls passed. Injecting the same companion masses at random tilts into real comparison scans yielded 220/378 passes with negligible companion light and 167/378 with 30% suppression. Selected medians were 1.00 and 0.71. The rule favors brighter signals, yet preserves much of the contrast. The result applies to these five, with no estimate of how often mass transfer occurs.

### How to tell a dead star from a dim star

At the measured masses an ordinary red dwarf contributes little visible light. Its infrared absorption lines should be easier to pick out as the two stars move in opposite directions. The estimates below use the [Mamajek dwarf sequence](https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt) and the total light measured by Gaia and [2MASS](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=II/246/out).

| WOCS | Predicted share of G | Predicted share of infrared Kₛ | Relative velocity semiamplitude |
|---|---:|---:|---:|
| 4581 | 0.37% | 2.7% | 32 km/s |
| 4970 | 0.65% | 3.8% | 26 km/s |
| 5434 | 0.49% | 3.7% | 29 km/s |
| 8104 | 2.34% | 15.0% | 15 km/s |

These are conditional predictions at the central masses. In the same five measurements the negligible-light and ordinary-star alternatives give almost identical χ² (0.73 and 0.76). Both treat the known white dwarf in 4348 as optically faint. The 30% suppression comparison tests much brighter companions. **8104 offers the largest expected infrared contrast**, but the stars’ lines separate less and its mass has a long upper tail. A convincing nondetection needs a measured recovery rate for faint secondary spectra at those velocity separations.

## WOCS 4535 · suggestive spectroscopic match

We inspected part of the control velocity series before specifying this retrospective comparison. Gaia lists 977.3 ± 13.3 days. A separate search of 23 WIYN velocities over 26 years peaks at 1,006 days. The fixed Gaia orbit predicts a 6.99 km/s half-range. Choosing the better of the two directions reduces the velocity scatter from 5.60 to 3.84 km/s. The opposite direction gives 9.77 km/s. Both early and late spectra favor the same direction.

Shuffling ten observing-year averages matched or beat the absolute alignment in 1,599 of 65,536 trials (2.44%, about 4.9% allowing two control checks). The result depends on how seasons are defined. The joint 990 ± 7 d fit gives K = 6.3 ± 1.3 km/s and M₂ ≈ 0.45 (0.34–0.56) M☉ for a 1.32 M☉ primary. Rapid rotation broadens the lines. Gaia’s separate spectrometer provided no usable velocities here. This is a candidate for repeat spectroscopy, excluded from all five-star estimates.

Changing M₁ from 1.1 to 1.6 M☉ moves M₂ from 0.40 to 0.51 M☉. The joint dark-companion speed prediction divided by the fitted amplitude is 1.08. The original velocity search covered 200–3,000 days. A retrospective 0.65644-day rotation-timescale alias explains 72.2% of the variance against 71.5% at the long peak. Adding that short sinusoid to the joint orbit reduces M₂ to 0.23 M☉. That fit requires the center of light to move **1.98 times** as fast as the visible star. This is incompatible with an ordinary faint companion in a single orbit. Requiring a common physical orbit at the cluster distance with negligible companion light gives 0.49 M☉ without the short wave and 0.47 M☉ with it. Sparse sampling can produce aliases. Neither calculation proves the short wave is rotation.

**Deciding observation.** Sample several consecutive nights with multiple spectra per night in each season around 15 March 2027 and again around 15 March 2028. The joint fit predicts a shift from −33.3 to −45.5 km/s. Its 95% model range for the change is −16.5 to −6.6 km/s, before new measurement errors. A precise null shift would challenge this orbit.

## What could overturn the interpretation?

- **Light from a normal star.** A cool, low-mass star remains viable. Companion-sensitive infrared spectra or a hot ultraviolet continuum at the predicted velocity would distinguish the two. A bright third star or multiple orbits would break the mass calculation.
- **Timing or distance errors.** WOCS 5434 has a substantial phase mismatch, 8104 covers only half an orbit, and 4348 is sensitive to an old ephemeris. Using only 4581 and 4970 gives 0.95 ± 0.08. Dropping the largest weight gives 0.98 ± 0.10. A much smaller distance or different inclinations in a longer astrometric baseline would matter.
- **Independent checks can fail.** Neither of the two ultraviolet mass standards clears the precision rule. Only nine of 222 additional Gaia spectroscopic transits across six targets yielded accepted velocities. That test is inconclusive. [Detailed challenges and evidence needed for a research note](JOURNAL.md) · [Offline replay](REPRODUCE.md)

## External Handoff

- Aaron Geller and Robert Mathieu, WIYN Open Cluster Study — check the 4348 and 5434 velocity histories.
- Evan Linck and the Wisconsin cluster team — revisit primary masses with possible companion light.
- Natalie Gosnell and the HST blue-straggler team — assess ultraviolet limits for 4581 and 4970.
- Haotian Wang and colleagues — compare the individual Gaia orbit solutions and selection functions.
- WIYN/Hydra observers — sample 4535 within each night and across seasons. Near-infrared velocity teams could test 8104 for a second moving spectrum.
