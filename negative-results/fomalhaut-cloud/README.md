> **Why this stopped** — The fixed Hubble score was 3.29 against a required 4. The Webb mosaic check also failed. Two independent Hubble groups do not both clearly favor motion over a fixed spot.<br>
> The deeper July 2026 Hubble sequence could reopen the question if it recovers faint comparison sources and distinguishes the predicted track from the original position.

# Fomalhaut’s second cloud · Suggestive light in 2025, motion inconclusive

Did the faint patch seen beside Fomalhaut in 2023 move north? **All six August 2025 Hubble visits show extra light at the predicted spot.** Two groups of three visits agree within 0.038″ using the same glare template. With separate templates their peaks are 0.089″ apart. If this is the same cloud, it travelled about 1.4 times the distance from Earth to the Sun in under two years.

**Both tests for a strong detection failed.** At the exact forecast Hubble scored 3.29 against a minimum of 4. Searching nearby gave 4.37, higher than all 1,345 comparison searches, but that was a different test. Our Webb mosaic reduction did not confirm it. Its estimated sensitivity at 0.90 µm was about seven times poorer than needed for a point source with the published optical flux density.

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

The [design](JOURNAL.md) precedes the images. We located the hidden star from the opposing diffraction spikes, subtracted the smooth halo and a reference made from 2023 rolls, then rotated the residuals into sky coordinates. A sky source moves across the detector as Hubble turns. The six new visits sample six detector locations over roughly 42 pixels. We combined alternate visits separately and all six together. The groups share the 2023 reference.

A **fixed score** is the smoothed intensity above a surrounding median divided by 1.4826 times the local median absolute deviation. A **searched score** is the maximum over a 0.15″ disk and two widths. We ran the identical searches around the star. They include real sky sources and share noise. The rank counts are empirical comparisons, not independent false-alarm trials or Gaussian significance levels.

| August 2025 comparison | Fixed | Searched | Equal or better fixed / searched | Eligible controls |
|---|---:|---:|---:|---:|
| Visits 37, 39, 41 | 2.11 | 2.80 | 22 / 59 | 1,267 |
| Visits 38, 40, 42 | 2.57 | 3.89 | 9 / 3 | 1,275 |
| All six | 3.29 | 4.37 | 1 / 0 | 1,345 |
| Disjoint 2023 reference halves, retrospective | 3.10 | 4.37 | 2 / 0 | 1,345 |
| Only 2025 references, retrospective | 2.69 | 3.57 | 6 / 6 | 1,350 |

### Is the light brighter where it should have moved?

**Retrospective test.** We gave the two Hubble groups separate reference images so that no exposure appears on both sides. Each column below uses a fixed position. Holding still means staying in the same place relative to Fomalhaut. A higher score means more light above the local background.

| August score | Held still | Original forecast | Circular orbit | From July Webb peak |
|---|---:|---:|---:|---:|
| Visits 37, 39, 41 | 1.69 | 1.72 | 2.29 | 1.50 |
| Visits 38, 40, 42 | −0.23 | 2.69 | 3.41 | 2.26 |

Of 971 complete comparison regions, none matched the weaker group’s brightness at the original forecast. Yet **217/971** matched or beat the smaller improvement over the old position. The first group has light at both positions. Even the circular path gives 88/971. This distinguishes evidence for a patch from evidence it moved.

[The later Webb reduction in #73](https://github.com/EricHe98/astronomy-research/pull/73) used the same 2025 observations. The final column carries its July position forward 25 days, assuming steady motion from 2023. The two reductions are one follow-up of cs2. Neither report supplies fresh exposures for the other.

Testing the six predetermined tracks at their unrounded coordinates gives 3.97 for a north-going circular orbit, 3.31 for the faster continuation, 1.15 for radial expansion, 1.14 for stationary light relative to Fomalhaut, −0.46 for a stationary background object and −0.96 for reverse circulation. **The 3.29 score at the locked, rounded position governs the decision.** The rival scores use correlated pixels. Selecting the highest cannot establish an orbit.

For astrometric error we took the largest per-axis scatter from whole-visit deletions, changes in the reduction and positional errors of recovered artificial sources, then added 18 mas for distortion and orientation in quadrature. We include missed centers in the implant scatter. Flux errors take the larger of local scatter and a visit jackknife, plus the dispersion of compact-source throughput. They exclude unknown morphology and absolute calibration. See the [audit and failed checks](JOURNAL.md) and [offline replay](REPRODUCE.md).

## What could overturn this

1. **A residual of the star’s glare is the main threat.** With disjoint reference images the combined peak shifts only 6 mas, but the first group’s peak moves 126 mas. Masking every flagged hot pixel leaves just 44% usable local background and weakens the score. The 2025-only reduction and the six positive visits make the signal worth following.
2. **The circles constrain where we looked.** A searched peak will necessarily be nearby. Its position error does not include the chance that we picked noise. Stationary light scores poorly, but a chance patch in the belt remains possible.
3. **The Webb answer depends on the reduction.** Our mosaic analysis found no convincing counterpart. The later native-image analysis found a spot, but it weakens substantially on disjoint subsets. The longer-wave differences include negative residuals. A new deep optical epoch can reject the moving-source explanation if it recovers comparably bright artificial clouds yet finds light only at the old location. A blank field would leave fading or dispersal open.

## External Handoff

1. Paul Kalas and the HST GO-17139 team could compare the August coordinates against their independent reductions.
2. The JWST GO-9079 team could test whether individual integrations improve on the noisy F090W mosaics.
3. The STScI STIS coronagraphy team could check visit 38’s hot-pixel flags and the different wedge geometry.
4. The HST GO-17766 team could test the [locked July 2026 prediction](JOURNAL.md#prospective-check-for-go-17766) when the images become public.
5. Require recovery of compact and extended implants at the predicted brightness before interpreting a missing spot.
