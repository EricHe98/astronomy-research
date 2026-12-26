> **Why this stopped** — Both eclipses point to the northeastern star, but a flagged detector pixel compromised both depth tests.<br>
> Another pair of eclipses on clean pixels in two colours could measure how much light the neighbour adds.

# Probable — Both eclipses come from the northeastern peak, with depth still uncertain

**Maintainer’s brief · Probable · Research record · 18 December 2026**

Two close points of light look like one in many images. During each eclipse, Roman sees light disappear at the northeastern point, A, near OGLE’s revised position. Choosing the other point would assign the binary to the wrong star.

**What would an expert trust?** The location is the strongest evidence. A flagged detector pixel caused both full brightness tests to fail. Combining the two stars hides roughly 60% of the dip in the chosen measurement, but that fraction depends on which pixels we use. The second set of pictures also covers the same eclipses. Another eclipse pair on clean pixels, observed in two colours, could measure the dilution reliably.

![Roman resolves two neighboring peaks. Light disappears at A in both eclipse difference images. The light curve of B stays nearly flat.](eclipses.png)

*Top, from left to right, light outside eclipse and light lost during each eclipse. North is up and east is left. Gray marks insufficient coverage. Bottom, usable flux measurements in 2.1-pixel apertures. The vertical lines mark the catalog epoch and half a cycle later, without fitting either minimum.*

## Why the distinction matters

An observer matching the binary to a star by its older coordinates could measure the spectrum of the brighter infrared neighbor. Even a correctly centered measurement can include both stars. Adding nearly steady light reduces the fractional dip used to infer how much of a star is obscured, affecting constraints on stellar sizes, surface brightness and orbital inclination. Here the relative brightness of the two peaks even reverses with wavelength.

The [2016 OGLE catalog](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/AcA/66/421) and the [updated collection](https://www.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/ecl/) already give different positions for the same name. [The corresponding records](catalog.json) have similar periods and different source identifiers.

| Record | Right ascension, declination (J2000) | OGLE-IV ID | Period (days) | Secondary depth (mag) |
|---|---|---|---:|---:|
| 2016 | 05h19m16.93s, −69°42′51.2″ | LMC503.04.35222 | 0.9717379 | 0.074 |
| Updated | 05h19m16.96s, −69°42′50.6″ | LMC503.04.39125 | 0.9717279 | 0.422 |

The Roman measurement independently connects both eclipses to the updated location. The difference between the catalog depths cannot be attributed to this neighbor alone. The catalogs also differ in photometry, time coverage and brightness conventions. We have no evidence that the two peaks are gravitationally bound or that each contains only one system.

## Prior work and new measurements

[OGLE's original release](https://arxiv.org/abs/1612.06394) and [updated survey](https://arxiv.org/abs/2503.15596) report the same variable at different coordinates. We measured where the light disappears, then compared the two peaks separately and together.

| Quantity | 2016 OGLE | Updated OGLE | New Roman F146 result |
|---|---:|---:|---|
| Site | Near B | Near A | Both deficits within 0.006″ of A in the two nominal reductions |
| Primary depth | 0.620 mag (43.5%) | 0.638 mag (44.4%) | 25.23% at A, 10.08% in the sum |
| Secondary depth | 0.074 mag (6.6%) | 0.422 mag (32.2%) | 25.17% at A, 9.73% in the sum |
| Catalog V − I | −0.074 mag | −0.590 mag | OGLE out-of-eclipse remeasurement −0.508 mag. F146 alone cannot measure this colour. |

The depth conversion is 100 × (1 − 10^(−0.4 × depth in mag)). The Roman values are [window medians in the follow-up](extra.json). The filters, definitions of depth and fractions of blended light differ. The comparison shows why a fixed correction would be unsafe.

## Physical parameters

| Quantity | Value | Basis |
|---|---:|---|
| Binary period | 0.9717279 d | Adopted [updated catalog](catalog.json) |
| Primary reference epoch | HJD 2,460,000.1305 | Same ephemeris |
| Older position relative to updated one | −0.156″ east, −0.600″ north | Offset from catalog coordinates |
| Measured separation A to B | 0.618″ | Sky projection only |
| B/A flux ratio outside eclipse | 0.72, 1.07, 1.62 | [F062, F087, F146](multiband.json) on 9 November |
| Fractional loss hidden by blending | 60.0% primary, 61.3% secondary | One minus summed depth divided by A depth, 2.1-pixel apertures |

## Methods

The method follows the principle of [difference imaging](https://arxiv.org/abs/astro-ph/9712287). We subtract matched stacks directly and do not perform the full kernel fit of Alard & Lupton.

We used 26 exploratory frames to locate A and B. After aligning images on neighbouring stars, we subtracted median eclipse images from the baseline and searched within equal 0.26″ radii of both positions. We measured paired fluxes at three radii and excluded flagged aperture pixels. We treated the initial 75 frames and the 48-frame follow-up separately, because they cover the same eclipse pair. We estimated depth uncertainty by resampling three-frame blocks and tested localization by injecting missing light at each peak. [Full method and replay](REPRODUCE.md).

## Error budget and review status

The 0.618″ separation is larger than twice the 0.26″ search radius. The two peaks are distinguishable in the difference images. The three-frame resampling ranges below describe sampling within the events. They omit repeat-event scatter, mask dependence and aperture losses. No calibrated uncertainty on intrinsic eclipse depth follows.

The 27 systems meeting the alternative selection could support a crowding study in *The Astronomical Journal*. That requires measuring both successes and failures across the sample, repeating events on clean pixels and calibrating the loss of depth against resolved photometry.

This review applies the later reporting standard retrospectively. No pre-observation science or story score is claimed.

## Locating the missing light

The [initial search](PLAN.md) for systems with two distinct eclipse periods lacked the required Roman coverage. Among 1,399 catalog binaries inside the selected detector footprints, 27 met the [alternative two-epoch criteria](JOURNAL.md). We selected 31706 because of the crowded field, unusually blue catalog color, a detector change and an adjacent binary that could serve as a control. This is a targeted case study. It gives no estimate of how often catalog positions change.

On 17 November 2026, 26 exploratory exposures on WFI15 showed part of an eclipse. These fixed the two peak positions. We registered later frames on neighboring stars, subtracted the median in-eclipse image from the median baseline image and fit the peak of missing light. A saturated neighbor had spoiled an unrestricted exploratory search. Consequently the [precommitted test](VALIDATION.md) gave A and B equal search areas of radius 0.26″. This tests **which of the two** is favored. It cannot exclude an unresolved source very close to A.

| Roman F146 sample, 29–30 November | Primary distance to A / B | Secondary distance to A / B | Usable primary / secondary / baseline pairs at 2.1 pixels |
|---|---:|---:|---:|
| [First 75 exposures](validation.json) | 0.003″ / 0.615″ | 0.006″ / 0.613″ | 5 / 4 / 9 |
| [Separate 48 exposures](extra.json) | 0.004″ / 0.621″ | 0.005″ / 0.621″ | 11 / 14 / 23 |

Both sets pass the positional prediction of less than 0.12″ from A and more than 0.35″ from B. The distances are fitted offsets, **not absolute astrometric precision**. In [checks against Gaia DR3](astrometry.json), at least 21 stars per sampled image give typical radial scatter of 0.014–0.018″ after removal of a median shift below 0.011″. The two sources are well separated on this scale.

### Why the photometric test failed

The [first protocol](https://github.com/EricHe98/astronomy-research/commit/86663d1) required at least 8 usable pairs in each eclipse and 12 outside eclipse. Pointing changes repeatedly placed a single flagged WFI14 pixel near A. It accounts for all 46 flagged samples within 2.6 pixels of A in the first set. Dropping down to the smaller aperture after seeing the failure would have changed the test.

For the [follow-up](https://github.com/EricHe98/astronomy-research/commit/50cf2db), archive footprints and predicted phase selected 48 unopened exposures farther from that pixel. These cover the **same two events** with different detector sampling and wider windows. All passed the 2.1-pixel mask. The 2.7-pixel aperture still retained only 5 / 7 / 9 usable pairs. The required check across all radii therefore failed again. The relative order of the two eclipse depths also changes between the 1.5- and 2.1-pixel apertures. We do not infer which minimum is deeper in F146.

## How much does the neighbor change the signal?

For the 48-frame follow-up, take one minus the median in-eclipse flux divided by its out-of-eclipse median. For the last column first add the two measured aperture fluxes on each frame. This mimics one particular blend. It does not reproduce an OGLE measurement.

| Window | A | B | Sum of A and B |
|---|---:|---:|---:|
| Primary | 25.23% | 0.07% | 10.08% |
| Secondary | 25.17% | 0.35% | 9.73% |

The summed signal retains 40% and 39% of the fractional loss at A. The [central 95% ranges from resampling](stress.json) are 20.8–32.0% and 12.9–26.7% at A, and 7.8–12.9% and 5.2–10.7% in the sum. The resampling uses circular blocks of three selected exposures within each group, with 1,500 draws. These ranges reflect which parts of each eclipse were sampled. They omit systematic uncertainty from the aperture, local background, masks and unresolved light. The nearly equal window averages do not establish equal minima.

Four checks help distinguish eclipses from contamination and pointing errors.

- In the follow-up, the largest absolute loss among 26 comparison stars was under 1% for either window. At the separate predicted eclipse of OGLE-LMC-ECL-12694 about 9″ away, that star faded 53% while A and B each changed by under 0.4%. This control has only three baseline frames.
- Using alternating in-eclipse exposures and two smoothing scales moved the fitted deficits no farther than 0.017″ from A. These tests share baseline frames.
- Subtracting a shifted stellar core at either A or B from real baseline frames recovered the injected location in [48 of 48 trials](stress.json). Reused images and artificial sources make this a check for positional bias, without a false-alarm probability.
- An [independent Roman program](multiband.json) on 9 November resolves the two peaks outside eclipse. The median B-to-A aperture flux ratios are **0.72 in F062, 1.07 in F087 and 1.62 in F146**, with five usable pairs per filter. Applying a single dilution correction across filters would be risky.

## An optical puzzle remains

Only 43 of 55,029 systems with both catalog magnitudes are as blue as the reported V − I of −0.590. The public light curves give −0.508 outside eclipse. At matched orbital phases, the light removed has estimated V − I of +0.064 and +0.098, respectively. These estimates use just 14 and 12 V-band samples within 0.025 cycles of the nominal centers. The corresponding color differences from baseline are +0.57 and +0.61 mag. In [1,200 observing-night resamples](colors.json) the central 95% ranges are +0.42 to +0.69 and +0.34 to +0.81 mag. Widening the window to 0.035 cycles makes the secondary range include zero.

The V and I measurements span different nights and years. Changing eclipse phase, crowding and different reference fluxes could affect the comparison. Roman's filters differ from OGLE's. The data do not yield an intrinsic stellar color or an optical correction. Resolved, simultaneous optical observations through both eclipses would be the cleanest test.

## Scope and reproducibility

Searches for the variable name, the two OGLE-IV identifiers and the updated OGLE-III identifier turned up the [original survey](https://arxiv.org/abs/1612.06394), [updated survey](https://arxiv.org/abs/2503.15596) and catalog entries. We found no earlier resolved measurement of both losses or of this pair's Roman dilution. An identifier search cannot establish priority. The binary and the revised coordinates were already known.

[Reproduce the measurements](REPRODUCE.md) · [Research journal](JOURNAL.md) · [Follow-up design](RESERVE.md) · [Provenance and credits](../../CREDITS.md)
