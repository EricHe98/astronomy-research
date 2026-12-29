> **Why this stopped** — The fixed Hubble and Webb tests failed. Hubble recovered just 12/33 compact and 2/33 broad artificial clouds. A miss cannot establish disappearance.<br>
> The deeper July 2026 Hubble sequence could reopen the question if it recovers faint comparison sources and distinguishes the predicted track from the original position.

# Fomalhaut’s second cloud · Suggestive light in 2025, motion inconclusive

Did the faint patch seen beside Fomalhaut in 2023 move north? **There is suggestive light near the expected spot, but the motion is inconclusive.** All six August 2025 visits give positive scores using a shared glare model. With separate references one visit falls just below zero and the two three-visit peaks separate by 0.089″ instead of 0.038″. If this is the same cloud, it travelled about 1.4 times the Earth–Sun distance in under two years.

**Both planned tests for a strong detection failed.** Hubble scored 3.29 at the forecast, short of 4. Searching nearby gave 4.37, higher than all 1,345 comparison searches. The fixed test recovered only 12 of 33 compact and 2 of 33 broad artificial sources. Webb’s 0.90 µm mosaic scored 1.23 against 3. Its point-source sensitivity was about seven times poorer than needed at the published optical flux density.

[Paul Kalas and colleagues](https://doi.org/10.1126/science.adu6266) discovered this source, Fomalhaut cs2, and reported a tentative second sighting. They also obtained the later images. This is a test of a forecast derived from their measurements using those archives. **Priority unresolved.** The central question is whether any returning light follows the star’s orbiting belt or moves outward as starlight pushes on debris. The data cannot yet tell those paths apart.

![The same patch of sky in Hubble’s discovery image, both groups of August visits, their combination and the unconvincing Webb check. Northward offsets and scores at fixed and searched positions appear below.](cloud.png)

Every crop spans 1″ and has the same orientation and color scale, in units of each map’s local scatter. Display values clip at −2 and +5. The odd and even frames use separate glare templates. The combined frame reuses their exposures with the original common template. A pink cross marks the old position. The 2023 circle marks the published position. The other circles mark predictions made before opening those images. The bottom-left panel shows only northward displacement. The field-fixed background would also have moved 703 milliarcseconds west.

## What changed

| Epoch or model | Before this analysis | Result here |
|---|---|---|
| September 2023, STIS | [Kalas et al., Tables S2–S4](https://arxiv.org/abs/2512.15861) measured (−9.588, +8.415)″, signal/noise 7–9, Vega 24.67 ± 0.15 | Second peak in the 11–15″ map after a bright field star. (−9.605, +8.423)″, fixed score 10.09. Different noise estimator. |
| September 2024, STIS | One successful visit. Tentative (−9.600, +8.525)″, Vega 24.68 ± 0.23 | Only 1.06 at that position in this reduction. No independent centroid adopted. |
| August 2025, STIS | Straight continuation of the published shift gives (−9.611, +8.627)″ | **Suggestive** peak (−9.631 ± 0.046, +8.590 ± 0.034)″. Those errors assume the light is real and compact. |
| July 2025, NIRCam | From the August peak and 25 days of drift, expect (−9.630, +8.582)″ | **Inconclusive** at 0.90 µm. Fixed 1.23, searched 1.75. 603 of 973 comparison searches did as well. |
| June 2026, STIS | Extrapolation (−9.621, +8.720)″ | **Inconclusive**. Only 264 usable seconds. None of 26 eligible compact implants reached 4 at their known positions. |

Coordinates are east and north of the star. The same star has a different, older candidate cloud, cs1 or Fomalhaut b. This study does not track cs1.

### What the motion would mean

| Physical quantity | Estimate and limitations |
|---|---|
| Star and location | At 7.704 pc (25.1 light-years), the August peak is 99.4 au from the star in projection. A coplanar 2023 origin would be at 135.3 au, near the belt’s inner edge. |
| Shift from the published 2023 point | 43 ± 52 mas west, 175 ± 40 mas north in 689 days. About 1.38 au projected. Using our own 2023 peak gives 25 mas west and 167 mas north. |
| Projected velocity | **Conditional** 3.48 ± 0.79 km/s. A circular orbit at 135.3 au around 1.92 solar masses runs at 3.55 km/s in its plane, projecting to about 2.82 km/s here. |
| Motion away from the star | +1.1 ± 2.0 km/s **if coplanar**. Consistent with zero. Two useful positions cannot give an acceleration, identify individual grains or constrain the collision energy. |
| Fixed-position brightness | Compact-source equivalents 0.92 ± 0.10 and 0.85 ± 0.26 STIS counts/s in 2023 and 2025. A broadened profile roughly halves the filter response. No secure fading or expansion measurement. |

The straight forecast itself has 55 and 47 mas one-axis uncertainties. Its northward lead over the projected circular prediction is only 67 mas. These positions cannot distinguish an eccentric trajectory from a belt orbit here. [Avsar et al.](https://arxiv.org/abs/2603.07376) used the locations of both candidate clouds to model the parent population. Distinguishing the birth location from subsequent dust motion matters to that interpretation.

## How we tested it
In our recorded commit sequence the [initial design](JOURNAL.md) precedes the reported tests. We located the hidden star using opposing diffraction spikes, subtracted the smooth halo and a template made from 2023 orientations, then rotated the residuals into sky coordinates. The six new visits sample six detector locations spanning about 42 pixels. We combined alternate visits separately and all six together. The groups share the original template. The field star used to check the earlier positions falls outside the 2025 footprint, leaving an untested common registration error.
The [design](JOURNAL.md) precedes the images. We located the hidden star from the opposing diffraction spikes, subtracted the smooth halo and a reference made from 2023 rolls, then rotated the residuals into sky coordinates. A sky source moves across the detector as Hubble turns. The six new visits sample six detector locations over roughly 42 pixels. We combined alternate visits separately and all six together. The groups share the 2023 reference.
The **fixed score** divides the smoothed intensity above a surrounding median by 1.4826 times the local median absolute deviation. A **searched score** takes the maximum within 0.15″ over two widths. Controls on circular annuli sample different parts of an eccentric belt. They include real sky sources and share noise. Their ranks describe these fields and cannot supply a false-alarm probability.
A **fixed score** is the smoothed intensity above a surrounding median divided by 1.4826 times the local median absolute deviation. A **searched score** is the maximum over a 0.15″ disk and two widths. We ran the identical searches around the star. They include real sky sources and share noise. The rank counts are empirical comparisons, not independent false-alarm trials or Gaussian significance levels.

| August 2025 comparison | Fixed | Searched | Equal or better fixed / searched | Eligible controls |
|---|---:|---:|---:|---:|
| Visits 37, 39, 41 | 2.11 | 2.80 | 22 / 59 | 1,267 |
| Visits 38, 40, 42 | 2.57 | 3.89 | 9 / 3 | 1,275 |
| All six | 3.29 | 4.37 | 1 / 0 | 1,345 |
| Disjoint 2023 reference halves, retrospective | 3.10 | 4.37 | 2 / 0 | 1,345 |
| Only 2025 references, retrospective | 2.69 | 3.57 | 6 / 6 | 1,350 |

### Is the light brighter where it should have moved?

**Retrospective test.** Each three-visit group now uses a different set of 2023 reference exposures. Visit 39 scores −0.11 under this reduction. We compare four fixed positions relative to Fomalhaut. The local scatter in the denominator changes slightly between positions.

| August score | Held still | Original forecast | Circular orbit | From July Webb peak |
|---|---:|---:|---:|---:|
| Visits 37, 39, 41 | 1.69 | 1.72 | 2.29 | 1.50 |
| Visits 38, 40, 42 | −0.23 | 2.69 | 3.41 | 2.26 |

The first group’s **net count rate is higher at the old position** (0.0327 versus 0.0313 counts/s). Its +0.023 advantage for the forecast in the table comes from the local noise estimate. Of 971 complete translations, none matched the weaker group’s forecast score, yet 217 matched or beat the smaller improvement over the old position. Even the circular path gives 88/971. A patch of light can cover both locations.

The last column projects the July Webb peak forward 25 days from the 2023 discovery point. The detector analysis below and the mosaic test share the July data. The optical and infrared forecasts were targeted using published positions.

Testing the six predetermined tracks at their unrounded coordinates gives 3.97 for a north-going circular orbit, 3.31 for the faster continuation, 1.15 for radial expansion, 1.14 for stationary light relative to Fomalhaut, −0.46 for a stationary background object and −0.96 for reverse circulation. **The 3.29 score at the locked, rounded position governs the decision.** The rival scores use correlated pixels. Selecting the highest cannot establish an orbit.

For astrometric errors we used the largest scatter per axis from visit deletions, reduction changes and implant errors, adding 18 mas in quadrature for distortion and orientation. Missed centers enter the scatter. Flux errors use the larger of local scatter and the visit jackknife, plus the dispersion of compact-source throughput. Unknown cloud shape and absolute calibration remain outside those errors.

### Does the Webb spot survive a different glare model?

The [native detector audit](nircam/recheck.py) incorporates the follow-up from [#73](https://github.com/EricHe98/astronomy-research/pull/73). The original mosaics used science values without detector masks. We checked flags and redid the subtraction on the individual exposures. The two viewing angles partly share the same glare subtraction. **The strongest-looking result collapses when those references are separated.**

| Retrospective comparison | Score | What challenged it |
|---|---:|---|
| Four bands, weaker angle at the forecast | 4.14 | Best comparison 3.94 across 30,345 overlapping searches |
| Removing saturated F090W | 2.93 fixed, 3.31 nearby | Nine searches reach 3.31, maximum 3.89 |
| Separate exposures for subtraction | 1.24 and 1.07 | No opposite reference gives 0.26. None of 76 equally strong compact implants fell as far in all three checks |
| 18 additional F200W exposures | Three visit tests | 213/325, 186/201 and 80/153 comparisons as strong |
| Five July 2026 F090W exposures, GO-12578 | −0.29 fixed | One orientation. No confirmation |

The tests weaken the case for a compact source with this response. They leave room for faint or extended dust. See the [control audit](JOURNAL.md#native-webb-audit) and [offline replay](REPRODUCE.md).

## What could overturn this

1. **A residual of the star’s glare is the main threat.** With separate reference images the combined peak shifts only 6 mas, but the first group’s peak moves 126 mas. Masking every flagged hot pixel leaves just 44% usable local background and weakens the score.
2. **The circles constrain where we looked.** A searched peak will necessarily be nearby. Its position error does not include the chance that we picked noise. Stationary light scores poorly, but a chance patch in the belt remains possible.
3. **The Webb answer depends on the reduction.** Our mosaic analysis found no convincing counterpart. The later native-image analysis found a spot, but it weakens substantially on disjoint subsets. The longer-wave differences include negative residuals. A new deep optical epoch can reject the moving-source explanation if it recovers comparably bright artificial clouds yet finds light only at the old location. A blank field would leave fading or dispersal open.

## External Handoff

1. Paul Kalas and the HST GO-17139 team could compare the August coordinates against their independent reductions.
2. The Webb GO-9079 team could test the saturated short band with unsaturated reads and independent glare references.
3. The STScI STIS coronagraphy team could check the hot pixels in visit 38, visit 39’s negative score and the missing 2025 registration star.
4. The HST GO-17766 team could test the [locked July 2026 prediction](JOURNAL.md#prospective-check-for-go-17766) when the images become public.
5. Require recovery of compact and extended implants at the predicted brightness before interpreting a missing spot.
