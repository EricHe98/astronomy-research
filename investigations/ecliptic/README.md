# Inconclusive — One night leaves the distances of several moving sources open

**Maintainer’s brief · Inconclusive · Research record · 18 December 2026**

**Suggestive follow-up** · [NMSR08 in the final infrared filter as it approaches the detector edge](NMSR08.md)

In three of eight cases, one night of positions can be fitted by a path that always stays inside Neptune’s approximate distance from the Sun and by one that always stays outside it. The outer examples fit better in all three. Two of the eight tracks fail our checks even when we let the distance vary freely.

**What would persuade an orbit specialist?** First, recover the candidates on another night when the predicted paths have separated. The catalogue is preliminary. Second, account for which orbit shapes occur in nature. A highly stretched orbit can pass a mathematical test while being unlikely in the real population. Recovery teams should keep alternative search areas open until those questions are settled.

![Three pairs of example orbits and NMSR08’s path across the WFI09 detector edge](evidence/orbit_examples.png)

One astronomical unit (au) is the mean distance from Earth to the Sun. Neptune orbits at about 30 au. The left panel gives the range of distances over each example orbit. The dots show where the object would have been during the observations. The right panel shows why the third filter provides less leverage on NMSR08 than the length of the observing run might suggest.

## What the earlier analysis established

[David Jiménez Alba’s candidate catalog](https://skydex.org/roman-1083-13-ultrafaint-tnos) reports thirteen faint moving sources in Roman program 1083. Its eight Tier A candidates favor distant solutions over an alternative near 8 au. The author explicitly cautions that one night cannot establish unique orbital elements. We used [the posted sky positions and errors](https://github.com/Belzedar94/roman-day1-13-ultrafaint-tnos/tree/c43dc3a92f723a60b6e118a5328cca742ecb4a58/data) to ask a different question. What happens if we allow a broader range of distances, eccentricities and velocities toward or away from Roman?

The distinction matters for recovery. Two orbits that agree over a few hours can predict different search areas months later. It also matters when counting how many faint bodies belong to a distant population. A useful follow-up would measure the position on a second night, after the projected paths have separated.

## Prior work and new measurements

The [published Tier A rows](https://github.com/Belzedar94/roman-day1-13-ultrafaint-tnos/blob/c43dc3a92f723a60b6e118a5328cca742ecb4a58/data/ROMAN_ALL18_NOVEL_CATALOG.csv) compare two branches. The original inner distances cluster near 8 au. The table pairs those numbers with the [new grid search](evidence/orbit_compatibility.json). The final two columns describe the same example for each row, selected by restricting the semimajor axis *a*. A failed example remains in the table.

| Candidate | Prior inner / outer distance (au) | Prior inner / outer χ² | New χ² near 8 au | New distance from Sun (au), *a* ≤ 29.9 | New χ², *a* ≤ 29.9 |
|---|---:|---:|---:|---:|---:|
| NMSR01 | 8.2 / 42.7 | 75.01 / 13.74 | 67.01 | 15.93 | 27.18 |
| NMSR02 | 8.4 / 43.6 | 61.14 / 3.74 | 52.90 | 16.28 | 14.36 |
| NMSR03 | 8.2 / 39.3 | 73.25 / 20.16 | 65.40 | 15.91 | 28.75 |
| NMSR04 | 8.9 / 30.1 | 57.46 / 7.77 | 50.91 | 18.61 | 14.27 |
| NMSR05 | 7.8 / 46.1 | 55.69 / 13.51 | 37.53 | 15.04 | 16.65 |
| NMSR06 | 8.1 / 44.1 | 50.80 / 9.19 | 42.91 | 15.71 | 10.14 |
| NMSR07 | 8.7 / 35.2 | 26.05 / 0.97 | 22.53 | 59.36 | 0.63 |
| NMSR08 | 7.7 / 45.3 | 14.81 / 2.51 | 11.16 | 15.01 | 5.78 |

The new near-8 column keeps the heliocentric distance in 7–9 au. None of those eight fits passes. The four passing alternatives appear when we widen the allowed states. Thus the new result is consistent with the earlier objection to the particular near-8 branch. The earlier and later optimizations differ, so a difference *between* columns from the two analyses is not a likelihood ratio.

## Physical parameters

For the stricter inside/outside pairs below, each row gives **two possible orbits**. Values are inner / outer, in that order. Distance is measured from the Sun at the model epoch, *a* describes the orbit's size and *e* describes how elongated it is.

| Candidate | Distance (au) | Semimajor axis *a* (au) | Eccentricity *e* |
|---|---:|---:|---:|
| NMSR06 | 13.59 / 30.15 | 21.68 / 67.79 | 0.379 / 0.556 |
| NMSR07 | 15.13 / 75.36 | 22.42 / 53.56 | 0.330 / 0.436 |
| NMSR08 | 13.02 / 50.12 | 21.33 / 40.13 | 0.395 / 0.250 |

## Methods

[Bernstein & Khushalani](https://arxiv.org/abs/astro-ph/0008348) describe the distance ambiguity in short arcs and how to predict recovery positions. Our grid searches for examples that pass a specified test. It does not estimate a probability distribution over orbits.

We kept all eight previously selected Tier A tracks and treated the other five as exploratory. At each trial range and line-of-sight speed, we fitted two sky coordinates and their rates using the reported uncertainties, Roman's motion and light travel time. We retained gravitationally bound examples and propagated them under solar gravity. We checked a second numerical propagation, alternative exposure averaging and a different spacecraft ephemeris. The following table gives the [predefined test](PLAN.md) for each track. The [reproduction guide](REPRODUCE.md) describes the grid and input hashes.

## Error budget and review status

Each track has only four to six positions. Reducing the assumed errors by 10% removes the inner example for NMSR06. Shared astrometric offsets and selection along trial paths are unmeasured. The fitted examples show sensitivity to these assumptions and carry no distance confidence interval.

The grid can process dozens of tracks. A methods study for *The Astronomical Journal* would need validated detections, repeated arcs and realistic, correlated position errors. It could then measure how often a single night predicts the right recovery field.

This review applies the later reporting standard retrospectively. No pre-observation science or story score is claimed.

## What fits the eight tracks

The [primary test](PLAN.md) asks whether an orbit with semimajor axis at most 29.9 au fits. The semimajor axis is half the long diameter of the ellipse. It describes the size of the orbit, whereas the distance at which we happen to see the object can be quite different.

**Four of the eight** have a passing example under this definition. For NMSR02, the example still goes well beyond 30 au during part of its orbit. For NMSR06, NMSR07 and NMSR08 we also found the more restrictive pairs shown above.

| Candidate | Measured span (h) | Best bound χ² on grid | Example with semimajor axis ≤29.9 au, χ² | Threshold | Pass |
| --- | ---: | ---: | ---: | ---: | --- |
| NMSR01 | 12.43 | 12.45 | 27.18 | 15.51 | No |
| NMSR02 | 12.43 | 3.57 | 14.36 | 15.51 | Yes |
| NMSR03 | 12.43 | 20.16 | 28.75 | 15.51 | No |
| NMSR04 | 12.43 | 4.81 | 14.27 | 12.59 | No |
| NMSR05 | 12.43 | 12.72 | 16.65 | 12.59 | No |
| NMSR06 | 12.43 | 6.60 | 10.14 | 15.51 | Yes |
| NMSR07 | 11.27 | 0.62 | 0.63 | 9.49 | Yes |
| NMSR08 | 6.59 | 2.03 | 5.78 | 9.49 | Yes |

Smaller χ² means the predicted sky positions lie closer to the measurements in units of the quoted errors. We required a value below the 95th percentile for 2N−4 degrees of freedom at fixed range and range rate, and every coordinate residual below three quoted standard errors in magnitude. Each candidate has four to six positions. NMSR03 and NMSR05 miss the absolute threshold even for the best bound grid example. A miss may reflect the error model, a poor measurement or an unsampled solution. It cannot by itself establish distance or rule out the source.

This screen tests the absolute fit of a particular example. It cannot give a probability that an object belongs to one population. In particular, the best bound fit for NMSR02 is substantially better than its inner example. A grid search over two additional parameters and the original selection of these objects also preclude interpreting the table as eight formal hypothesis tests.

The separate test of **instantaneous distance** found examples below 29.9 au for NMSR02, NMSR04, NMSR06, NMSR07 and NMSR08. One striking illustration is the primary NMSR07 example. It has a semimajor axis just below 30 au but is almost 60 au from the Sun near the far end of a very eccentric orbit. The calculation permits such orbits without assigning them prior probabilities.

## How different can the paths be?

As a further check after the primary fit, we compared orbits with a farthest distance below 29.9 au to orbits with a nearest distance above 30.1 au. In each pair we used the same data and uncertainty model. The quoted distances are extrema over a two-body ellipse. They do not predict long-term stability against encounters with the planets.

| Candidate | Inner example, nearest to farthest (au) | Outer example, nearest to farthest (au) | Inner χ² | Outer χ² |
| --- | ---: | ---: | ---: | ---: |
| NMSR06 | 13.5–29.9 | 30.1–105.5 | 14.08 | 7.07 |
| NMSR07 | 15.0–29.8 | 30.2–76.9 | 6.48 | 0.64 |
| NMSR08 | 12.9–29.8 | 30.1–50.1 | 6.82 | 2.41 |

The **most robust examples are NMSR07 and NMSR08**. Both still have passing examples when we widen the gap to 27 versus 33 au. The inner example for NMSR06 then narrowly misses the threshold, with χ² of 15.54 against 15.51. Its original inner example also misses when we shrink the assumed position errors by 10%. We retain this sensitivity in the [separate stress test](evidence/wide_gap.json) and [timing audit](evidence/orbit_audit.json).

The fit differences matter. For NMSR06 the inner and outer examples differ by 7.01 in χ². If errors are independent and Gaussian, the likelihood of this particular inner example is about 3% of the outer example’s likelihood. The corresponding ratios are about 5% for NMSR07 and 11% for NMSR08. These compare individual trajectories. Population odds would require integrating over orbital states, selection effects and prior information.

## Why the detector edge matters

The published NMSR08 position table ends after 6.59 hours, although the full Roman sequence spans 13.77 hours. The final F158 visit had 48 exposures. Projecting the two example paths through each exposure’s sky-to-pixel mapping places their centers on WFI09 in only 22 and 20 frames. **Only the first 12 images** place both centers at least five pixels inside the edge. The geometry alone makes an absent third-band catalog measurement difficult to interpret as a statement about the object's color. [Per-exposure predictions](evidence/nmsr08_f158_positions.csv) · [Fixed pixel test](EDGE_TEST.md)

## Checks and limitations

- **Spacecraft position.** The orbit calculation uses all 120 WFI01 headers. Independent [JPL Horizons vectors](evidence/roman_horizons.json) differ by an almost constant translation of about 116 km. The remaining variation is below 0.06 km. When changing ephemerides we preserve the fitted distance and line of sight at the reference time. The audit also gives results before translation. With the unadjusted absolute state, the inner NMSR06 example misses the threshold.
- **Two calculations of the orbit.** A short-time expansion and a numerical integration of the equations of motion agree to within one milliarcsecond for every retained example. Both use the same physical model. Uniformly averaging predictions over exposure windows consistent with the reported timestamps preserves all three pairs. The original stack weights are unknown.
- **What remains uncertain.** The position errors may be correlated, and the astrometry was selected from a search over trajectories. The examples assume real moving sources, an isolated Sun and correctly reported observation times. The experiment does not establish new objects, measure population fractions or identify a unique orbit. The 30 au division is a useful comparison scale, not a dynamical classification system.

[Reproduce the calculation](REPRODUCE.md) · [Positions, velocities and residuals for all thirteen tracks](evidence/orbit_compatibility.json) · [Decision log](JOURNAL.md)

OpenAI Codex performed this reanalysis under human direction. It uses public NASA Roman WFI commissioning observations from MAST, program 1083, dataset K, and the cited candidate measurements. It has not been externally reviewed. [Observatory and archive credits](../../CREDITS.md)
