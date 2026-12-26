# Inconclusive — The Orion images cannot establish whether two shocks are closing

**Maintainer’s brief · Inconclusive · Research record · 18 December 2026**

We could not show whether a fast knot of hot gas is catching the curved shock ahead of it. A filament confuses the first match and a bright star spoils part of the second. The wider-filter check also failed. No reliable closing speed follows.

**Why should an expert doubt an apparently good match?** Movies of a changing glow can make different parts of it look like the same moving point. In region 2, two detectors agree, yet shifting the comparison box reverses the direction. Both use the same earlier image. Six other patches move outward under either choice. New images through the same narrow filters could test whether we are following the same structures.

![Region 2 gives conflicting matches, while region 3 shifts north in both Roman images. The chart shows how the radial displacement depends on the fitting window across all seven selected regions.](orion.png)

*The images cover 2.9″ on each side. Webb has been blurred to approximate the Roman resolution for display. Each panel shows contrast relative to its median, in units of its 90th minus 10th percentile. The shared scale compares shapes only. Absolute brightness cannot be compared across filters. In the chart, the rightward direction means away from the proposed explosion site. The joining lines show the effect of changing the window. Small ticks mark individual detector fits for the original window. These comparisons do not provide a confidence interval.*

## Why the distinction matters

Fast shocks in Orion trace a [protostellar explosion](https://arxiv.org/abs/1701.01906). Astronomers use their present positions and motions to reconstruct where and when the event happened. The bright arc of a shock can change shape as it crosses uneven gas. If we match a different part of the arc on each date, the resulting speed and inferred age can be misleading even when measurements from two detectors agree.

[Bally et al. (2015)](https://arxiv.org/pdf/1502.04711#page=25) already measured motions in these regions using Gemini images from 2007 and 2013. The contribution here is a new four-year comparison using different telescopes, with measurements of how much each answer depends on the chosen patch of sky. These are **motions of brightness patterns**. We cannot identify the same parcel of gas in all four epochs. The measurements alone therefore cannot establish deceleration, a new explosion date or a collision.

## Prior work and new measurements

[Bally et al., Tables 1–2](https://arxiv.org/pdf/1502.04711#page=25) reported Gemini displacements and position angles. We extrapolated them at constant angular velocity for the shorter Webb–Roman interval. **The prediction column is our projection of the published measurements.** The last column compares the first fitting window with that projection. Coordinates are (east, north), in arcseconds. Angles run east from north.

| Feature | Gemini 2007–13 shift / angle | Predicted 2022–26 (″) | Measured 2022–26 (″) | Vector difference (″) |
|---|---:|---|---|---:|
| H₂ 1 | 0.88″ / 346° | (−0.147, +0.590) | No reliable match | — |
| HH 207, iron 1 | 0.68″ / 345° | (−0.122, +0.454) | (−0.110, +0.409) and (−0.131, +0.390) | Failed correlation test |
| Iron 2 | 0.81″ / 345° | (−0.145, +0.541) | (−0.147, +0.422) | 0.119, ambiguous |
| Iron 3 | 0.79″ / 354° | (−0.057, +0.543) | (−0.138, +0.473) | 0.107 |
| Iron 7 | 0.61″ / 355° | (−0.037, +0.420) | (−0.052, +0.334) | 0.088 |
| Iron 9 | 0.56″ / 350° | (−0.067, +0.381) | (−0.095, +0.156) | 0.227 |
| Iron 10 | 0.41″ / 354° | (−0.030, +0.282) | (−0.167, +0.184) | 0.169 |
| Iron 13 | 0.27″ / 354° | (−0.020, +0.186) | (−0.073, +0.203) | 0.056 |
| Iron 16 | 0.71″ / 326° | (−0.274, +0.407) | (−0.186, +0.206) | 0.219 |

The vector difference is the length of measured minus predicted motion, calculated before rounding. The two HH 207 fits are WFI18 and WFI16 respectively. For H₂ 1 they give (+0.588, −0.819)″ and (+0.172, −0.219)″, both poor matches to the prediction. Region 9 has a large shortfall even though its two detector fits agree to 0.014″. A feature can move outward and still disagree with the old rate. Varying emission, different filters and uncertain identification prevent an inference of slowing gas. The selection itself used proximity to the old prediction, so this comparison is conditional. [Pair predictions](prior.json) · [Region predictions](regions_WFI16.json) · [Measured vectors](result.json)

The [offline vector check](compare_vectors.py) recomputes the extrapolations and residuals from the archived region tables.

## Physical parameters

| Quantity | Value | Interpretation |
|---|---:|---|
| Gemini baseline | 2,125 days | MJD 54,165 to 56,290 |
| Webb to Roman baseline | 4.02 years | October 2022 to October 2026 |
| Predicted H₂ 1 / HH 207 rates | 151 / 117 mas per year | Gemini displacements divided by elapsed time |
| Predicted separation of the pair | 4.997″ → 4.860″ | Closing by 0.138″ under constant motion |
| Six window-stable pattern speeds | 45–122 mas per year | Sky plane, initial windows |

## Methods

For a published shift *s* and position angle *θ*, we used *s* × (sin *θ*, cos *θ*) × 4.02 / (2,125 / 365.25) for the comparison regions. The [primary pair calculation](prior.py) uses the precise adopted timestamps. We registered the images on stars, blurred the Webb templates and fitted shifts on unmasked Roman pixels while varying the background and fitting radius. We used WFI18 to select the seven comparison regions, then applied the [frozen tests](VALIDATION.md) on WFI16. We checked the effect of centering each window on the earlier peak and repeated the full selection audit in [the reproduction guide](REPRODUCE.md). The comparison uses one Webb image per filter for both Roman detectors.

## Error budget and review status

Typical reference residuals of 0.006–0.013″ and a 0.023″ detector difference in region 2 miss a 0.647″ change in the radial answer when the fitting box moves. Shape and wavelength differences dominate there. The comparison plot shows alternative fits and detector spread. Two detectors sharing a template cannot supply a total confidence interval.

A proper-motion catalogue for *The Astronomical Journal* would require matched filters, an independent template epoch and a complete list of attempted matches, including blends. Extending the current fit to more knots without those changes would multiply the identification problem.

This review applies the later reporting standard retrospectively. No pre-observation science or story score is claimed.

## A new comparison of seven regions

The first two numerical columns give the fitted motion east and north, averaged across two Roman detectors. The next two give the component directed away from the proposed origin at 05h35m14.35s, −05°22′28.5″. The first fit centered the window near the extrapolation of the historical motion. The second centered it on the 2022 peak with no assumed movement. Both searches allowed shifts in every direction.

| Region | East (″) | North (″) | Outward, predicted window (″) | Outward, 2022 window (″) | Detector disagreement (″) |
|---|---:|---:|---:|---:|---:|
| 2 | −0.147 | +0.422 | +0.446 | **−0.201** | 0.023 |
| 3 | −0.138 | +0.473 | +0.492 | +0.538 | 0.020 |
| 7 | −0.052 | +0.334 | +0.338 | +0.328 | 0.034 |
| 9 | −0.095 | +0.156 | +0.171 | +0.154 | 0.014 |
| 10 | −0.167 | +0.184 | +0.209 | +0.183 | 0.017 |
| 13 | −0.073 | +0.203 | +0.215 | +0.219 | 0.018 |
| 16 | −0.186 | +0.206 | +0.269 | +0.262 | 0.031 |

Numbers refer to the [Fe II] entries in Table 2 of the earlier study. Each identifies a neighborhood. Within that neighborhood we chose the brightest compact peak in a filtered 2022 Webb image. The exact positions are in [the measurement table](result.json). The bands include other emission and continuum. We cannot attribute all measured light to the iron line.

**Region 2 is ambiguous.** With the initial window the brightest matching structure moves northwest. The alternative window favors a different match to the southeast. The second fit still has correlations above 0.91 on both detectors. The two solutions differ by about 0.67″. A high correlation alone does not identify the same shock.

The six remaining regions show total apparent rates of about 45–122 milliarcseconds per year under the initial fit. Their vector shifts change by at most 0.075″ between the two window choices on individual detectors. Direction is less secure in some regions. Region 10 lies about 33° from the local radial direction in the first fit and about 48° in the second. The results support outward components without requiring all motion to follow straight radial paths.

## Which tests passed?

- **Sample selection.** Of 17 historical iron regions, number 1 was the primary pair’s bow shock. Number 14 selected a bright star. Numbers 12 and 15 overlapped alignment candidates. Six other regions failed the initial consistency requirements. The seven above were [fixed before opening WFI16](VALIDATION.md). The sample favors compact, persistent structures and cannot estimate the fraction of all Orion shocks moving outward.
- **Second detector.** All seven passed the initial [WFI16 comparison](result.json). Their median absolute angle from the proposed radial direction was 3.8°. Moving the assumed center 60″ west or east gave 39.5° and 20.7°. These tests use the same region selection and a limited range of sky directions. They provide a consistency check on the published origin.
- **Reference frame.** F158 used 10 and 11 local stellar references. Median radial residuals were 0.013″ and 0.006″. The median difference between WFI16 and WFI18 motion vectors was −0.013″ east and −0.018″ north, suggesting a shared systematic offset. Removing two stellar candidates near the original regions or fitting a spatially varying correction changed rates by up to about 3.5 milliarcseconds per year. [Sensitivity results](robustness.json) retain all variants. The last column above is a two-detector discrepancy, not an uncertainty on the full physical motion.
- **False matches.** Across HH 207 and the comparison areas, 638 of 640 [planted shifts](controls.json) were recovered within 0.08″. For each area, no usable displaced Webb patch matched better at the original predicted shift on WFI16. In [560 stationary trials](stationary.json) all shifts stayed within 0.08″ of zero. These trials use the fitted templates and real residuals. They do not simulate changing shock morphology. The two Roman detectors also share a single Webb template.
- **Window and passband.** Six regions passed the F158 portion of the [additional test](BAND_TEST.md). The complete test failed. No star among 15 fixed candidates met the same fit requirements in F146 on either detector. The fractions of pixels with low quality bits set in the two cutouts were 45% and 31%. No F146 displacement was inferred. See [the failed check](wide_results.json).

## Why the original question remains open

The earlier Gemini rates predict a decrease of about 0.14″ in the separation of the molecular knot and HH 207. In the 2022 Webb F212N and 2026 Roman F213 images, molecular emission blends into a filament. Changes in the window switch the preferred match by more than an arcsecond. Even the two nominal detector fits differ by 0.73″. For HH 207 the nominal shifts agree within 0.028″, but a nearby saturated star compromises the largest window. Its weakest WFI16 correlation is 0.669, below the required 0.75. [Both failures remain in the record](result.json).

A new epoch through the **same narrow molecular filter** and an unsaturated image isolating the iron line would test the pair much more directly. Repeating the F162M measurement with a second public Webb epoch would also help separate wavelength effects from changes over time.

### Search for a clean repeat

The [18 December archive check](repeat_coverage.csv) covered both target positions and all seven comparison regions. Two public F162M time series from [programme 8155](https://www.stsci.edu/jwst-program-info/program/?program=8155) were worth checking, but even their nearest listed footprint misses the selected positions by at least 40″. No public, later F212N or F164N repeat appeared. One [programme 7782](https://www.stsci.edu/jwst-program-info/program/?program=7782) F162M footprint includes region 2, with a listed release on **4 March 2027**. It places the HH 207 centre only 2.33″ inside the nominal boundary. Usable detector coverage, saturation and knot identity still need checking after release. An iron-band repeat alone cannot measure closure of the pair.

[Reproduce the measurements](REPRODUCE.md) · [Research journal and prior art](JOURNAL.md) · [Original question](PLAN.md) · [Detector protocol](VALIDATION.md) · [Window and filter protocol](BAND_TEST.md)
