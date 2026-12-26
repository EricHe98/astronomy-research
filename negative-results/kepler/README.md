> **Why this stopped** — Our Kepler fit and the DR25 catalogue disagree on whether the transit signals fall north or south of each other.<br>
> A transit observed with the two stars resolved could identify which one dims.

# Suggestive — The transit positions favour planets around both stars

**Maintainer’s brief · Suggestive · Research record · 18 December 2026**

Two planets with orbits only six hours apart in length are very unlikely to circle the same star. In both halves of the Kepler mission, the missing light from planets b and d falls west of the dip from c. That favours b and d around the western star and c around its eastern neighbour. We cannot place planet e.

**The main warning is a disagreement across the pair.** The archive puts b and d south of c. We put them north. An expert would want to know why before assigning the planets. Both mission halves also share a camera model, and TESS could not resolve the question. Catching a transit while imaging the two stars separately would decide which star dims.

| Known planet | Period | Proposed host | Usable Kepler events |
| --- | ---: | --- | ---: |
| b · KOI-284.03 | 6.178 days | A, brighter and west | 133 |
| c · KOI-284.02 | 6.415 days | B, fainter and east | 129 |
| d · KOI-284.01 | 18.010 days | A, brighter and west | 49 |
| e · KOI-284.04 | 110.287 days | Open | Outside the initial selection |

Here A and B refer to the brighter and fainter Gaia G sources, respectively. The planet letters follow the [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/overview/Kepler-132). We make no change to the official names.

## Why this matters

Two planets pass in front of a star every six days, just six hours apart in orbital period. Put both around the same star and their orbits would be dangerously close. [Lissauer and colleagues](https://doi.org/10.1088/0004-637X/784/1/44) used that conflict to infer that both stars host planets. The argument cannot tell us **which** star hosts each planet, or where the 18-day planet belongs. The [2024 catalog, section III.2](https://arxiv.org/html/2311.00238) still described those assignments as unknown.

Our proposed arrangement puts the 18-day planet with the **shorter** of the two six-day planets. Their period ratio is 2.915. That is a concrete pair to use when looking for gravitational interactions or modeling the spacing of the orbits. The ratio alone does not establish a resonance. Correctly identifying the star also tells observers whose light to correct for when estimating planet sizes. The stars have similar colors, so the effect on size may be modest, as [Everett et al.](https://arxiv.org/html/1411.3621) noted.

There was a hint in the archive. NASA’s 2016 [positional probability reports](https://exoplanetarchive.ipac.caltech.edu/docs/Kepler_completeness_reliability.html) slightly preferred the target for b and d (52.7% and 53.8%) and the nearby high-resolution entry for c (54.3%). These are the relative probabilities in that model, close to a coin toss. Our contribution is a direct **comparison of the positions of the missing light** in separate time intervals, with the orientation fixed by independent imaging. We found no prior firm assignment in the records checked. We do not claim priority for the binary, the planets, the dynamical split or the tentative ordering.

## Prior work and new measurements

The [DR25 difference-image catalogue](evidence/dr25_comparison.json) already puts b and d west of c. It also places **both south of c**, the opposite of our ordering in declination. The east–west result had a quantitative precedent. The main addition here is that it recurs in two sets of quarters and can be compared directly with a resolved binary axis.

All positions below are (east, north) in arcseconds relative to the out-of-transit image. DR25 used the [out-of-transit reference columns](https://exoplanetarchive.ipac.caltech.edu/docs/API_kepcandidate_columns.html) for this comparison. The new values come from the [early](evidence/results_early.json) and [late](evidence/results_late.json) image fits.

| Signal | DR25 (east ± error, north ± error) | New Q1–8 | New Q9–17 |
|---|---|---|---|
| b | (−0.22 ± 0.25, +0.20 ± 0.36) | (−0.276, +0.275) | (−0.490, +0.148) |
| c | (+0.27 ± 0.24, +0.77 ± 0.24) | (+0.514, −0.176) | (+0.653, −0.269) |
| d | (−0.46 ± 0.34, +0.05 ± 0.18) | (−0.403, −0.055) | (−0.552, −0.192) |
| e | (−0.42 ± 0.54, −0.18 ± 0.86) | Outside selection | Outside selection |

Subtracting positions gives the relative locations of the transit signals. The last two columns project those vectors onto the line from A to B. A negative value points toward A.

| First minus second | DR25 (east, north) ″ | New Q1–8 (east, north) ″ | New Q9–17 (east, north) ″ | DR25 along ″ | New combined along ″ |
|---|---|---|---|---:|---:|
| b − c | (−0.49, −0.57) | (−0.790, +0.452) | (−1.143, +0.417) | −0.414 ± 0.348 | −1.017 ± 0.129 |
| d − c | (−0.73, −0.72) | (−0.917, +0.121) | (−1.205, +0.077) | −0.633 ± 0.415 | −1.090 ± 0.129 |
| d − b | (−0.24, −0.15) | (−0.127, −0.331) | (−0.062, −0.341) | −0.219 ± 0.422 | −0.049 ± 0.125 |

DR25 projection errors assume independent axes and signals for illustration. The archive gives no cross-signal covariance here. Both analyses use the same Kepler observations. Combining them as independent evidence would overstate the case. The [new estimates](evidence/gates.json) include an error floor. The discrepancy perpendicular to the pair is particularly important for d − c, where the DR25 projection is −0.806″ and ours is −0.037″.

The [offline DR25 comparison](compare_dr25.py) rebuilds these differences and their projections from the catalogue and both sets of image fits.

## Physical parameters

| Quantity | Value | Basis |
|---|---:|---|
| Binary displacement B − A at 2011 | (+0.860, −0.110)″ | [Propagated Gaia DR3](evidence/geometry_check.json) |
| Angular separation and direction | 0.867″ at 97.3° east of north | Derived from that vector |
| Resolved imaging comparison | 0.876″ at 97.2° | [Furlan et al.](https://doi.org/10.26093/cds/vizier.51530071) |
| Difference between the two short periods | 0.23674 d, about 5.68 h | DR25 periods for c and b |
| Period ratio d/b | 2.915 | Assumes the proposed common host when interpreted dynamically |

## Methods

[Bryson et al.](https://arxiv.org/abs/1303.0052) describe Kepler difference-image localization. Here the quantity of interest is the difference between two transit locations within a single target.

We used the catalogued periods to identify transits, excluded other signals' windows and estimated the undimmed image from observations on both sides of each transit. We corrected for pointing drift and fitted the Kepler pixel response to the missing light. We differenced the resulting positions in sky coordinates and projected them onto the [2011 binary vector](evidence/geometry_check.json) and its perpendicular. The two halves contributed inverse-variance weights from their resampling scatter. We then added a 0.05″ floor in quadrature. The [selection and validation plan](TRANSIT_TEST.md) required both halves to distinguish the proposed arrangement from the alternative, with multiple telescope orientations in each. The full [reduction guide](REPRODUCE.md) includes control windows, injections and a second estimator.

## Error budget and review status

The 0.05″ allowance and resampling errors describe the tested Kepler extraction. The difference across the pair for d minus c is −0.806″ in DR25 and −0.037″ here. This difference between reductions exceeds the internal error. It cannot be averaged away. The plotted bars are partial and the host assignments remain provisional.

For a survey in *The Astronomical Journal*, process the full eligible sample, validate with resolved transits and measure false assignments by spacecraft orientation. The five selected systems are a feasibility check. They do not determine how often planets in binaries orbit different stars.

This review applies the later reporting standard retrospectively. No pre-observation science or story score is claimed.

## Reading the evidence

When a planet passes in front of a star, subtracting the dimmer image from the usual one leaves an image of the light that disappeared. Averaging many such events lets us locate the dip more precisely than the width of one Kepler pixel. Comparing two planets in the same images cancels much of the uncertainty about the absolute sky position.

![Kepler-132 transit differences in early and late data. Along the binary, b and d appear west of c. Across it, the b signal leaves a small recurring residual.](evidence/kepler132.png)

**Along the binary.** The purple line marks the separation we expect when the first planet transits A and the second transits B. The dashed line marks the same star. For b minus c and d minus c, both time intervals prefer the western side. For d minus b, both are near zero. For the two new fits, bars include a 0.05″ floor. DR25 bars use the independence assumption above. The sky diagram uses Gaia positions and shows the orientation of the pair. The late sample contains no measurements in one of the four spacecraft orientations.

**Across the binary.** Ideally, every difference here would be zero. The b signal stays somewhat north of the line defined by the other two. This is the main internal warning about the interpretation.

| First minus second | Q1–8 along axis | Q9–17 along axis | Combined across axis |
| --- | ---: | ---: | ---: |
| b − c | −0.841 ± 0.178″ | −1.187 ± 0.175″ | +0.307 ± 0.121″ |
| d − c | −0.925 ± 0.192″ | −1.205 ± 0.163″ | −0.037 ± 0.140″ |
| d − b | −0.084 ± 0.176″ | −0.019 ± 0.164″ | −0.345 ± 0.138″ |

The predicted A minus B displacement is **−0.867″**. The late measurements exceed that separation by about 0.32–0.34″. The d minus b offset across the pair is about 2.5 nominal standard errors when combined. The seven planned comparisons include two possible signs and share some signals. Their errors need not be Gaussian. The [decision rules](TRANSIT_TEST.md) are screening criteria, and the quoted errors cannot be converted directly to a probability that a proposed host is correct.

## Which observations support the inference?

- **Gaia and earlier optical imaging establish the geometry.** Propagating the relative Gaia DR3 proper motions to 2011 gives B 0.860″ east and 0.110″ south of A. Both Gaia sources have unusually large astrometric fit residuals. [Furlan et al.](https://doi.org/10.26093/cds/vizier.51530071) give 0.876″ at position angle 97.2°, consistent with the prediction.
- **Roman selected the fields and checks the orientation.** The pair is too bright for separate core measurements in both October 2026 F146 frames. The elongated saturated regions lie within 6.4° of the Gaia axis. They cannot tell which end is brighter or which star dimmed. The host information comes from Kepler. Four comparison binaries do have separable Roman centers.
- **Kepler supplies the time-dependent evidence.** We set the [test](TRANSIT_TEST.md) before measuring any transit positions and [saved the early results](https://github.com/EricHe98/astronomy-research/commit/5393e88) before opening Q9–17. Both proposed splits pass the criteria in both time intervals. The classifications survive doubling the position floor. The two time intervals use distinct observations but share detector calibrations.
- **TESS is independent and lacks the required precision here.** Seven sectors yielded 9, 23 and 23 usable events for d, c and b. With ideal flux-weighted centroids the alternative host predictions differ by 88–154 microarcseconds. Measured off-phase scatter was 1,229–3,105 microarcseconds. Even the most favorable separation was only 0.081 times that scatter. The [TESS test](evidence/tess.json) cannot confirm or reject these assignments.

## Attempts to disprove the result

A second calculation uses the small motions of the telescope to learn how a star shifts light between pixels. It avoids the archived response model in the position fit. Across all quarters the projected positions relative to the blend are −0.449″ for b, +0.358″ for c and −0.343″ for d. Every sign survives removing each quarter or spacecraft orientation in turn, taking alternate events and shifting the windows by 15 minutes either way. This method reduces the d minus b transverse offset to −0.161″. It reuses the same photons.

We also tried fitting the lost light at just the two predicted positions. Changing the assumed B/A flux ratio from 0.5 to 0.9 or varying the time windows preserves the preferred component. Without correcting telescope motion, b becomes weak. Some off-transit samples in Q2 gave enormous false signals with shapes incompatible with either star. We kept the original position fits intact and recorded both versions of the separate quality test. Injections in displaced windows recovered the correct side in 63 or 64 of 64 trials per signal, component and interval. The simulated signals use the same response model as the fit. They test noise sensitivity and cannot rule out errors in that model.

The [DR25 catalog](evidence/dr25_comparison.json) puts the missing light for c **0.77 ± 0.24″ north** of the out-of-transit image. Our fits put it 0.18–0.27″ south. The catalog agrees on the east–west ordering. Different event selection, pointing corrections, image models or an additional blended source could affect the other coordinate. We have not resolved this discrepancy. The catalog uses the same observations, so averaging the two estimates as independent measurements would be misleading.

**What would change the conclusion?** An observation resolving the stars during a predicted transit could directly contradict a proposed host. A reduction showing that the sky displacement follows a detector artifact or a different periodic source would also overturn it. Background eclipses, an unresolved third component and large individual timing changes remain possible confounders. This work neither validates additional planets nor revises the fourth planet’s host.

## Scope and reproducibility

We matched 195 qualifying multi-signal systems to Roman footprints. We selected five for seven position comparisons, including Kepler-132 as a known dynamical split. No other field passed a split criterion. Kepler-515 changed direction between halves and remains inconclusive. The sampling does not support a population frequency.

[Reproduce the measurements](REPRODUCE.md) · [Research journal](JOURNAL.md) · [Selection](PLAN.md) · [All decision tests](evidence/gates.json) · [Early measurements](evidence/results_early.json) · [Reserved measurements](evidence/results_late.json)

This is an automated archival analysis prepared for inspection, with no journal review. The code, decision history and numerical outputs are included so readers can challenge individual measurements.
