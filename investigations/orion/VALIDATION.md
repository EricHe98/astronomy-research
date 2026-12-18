# Independent Roman detector test

18 December 2026 · Before opening WFI16 or any F146, F106 or F062 image. Both 2022 Webb templates and the F158 and F213 discovery images from WFI18 have been inspected. The literature prediction and sample were fixed in [4857a0b](https://github.com/EricHe98/roman-m13g/commit/4857a0b). This document locks the specific predictions and thresholds chosen after the pilot.

## Which claims remain possible?

The pilot already **fails to establish convergence**. Using the old measurements gives expected 2022–2026 motions of (−0.147, +0.590)″ in H₂ and (−0.122, +0.454)″ in [Fe II], expressed as east and north offsets. The [molecular-template matches](motion_WFI18.json) give different answers as nearby filamentary emission enters the window. A small window with a quadratic background produces a maximum near the prediction. Other settings prefer movements differing by more than an arcsecond. This exceeds the expected 0.14″ change in separation. Do not discard these alternatives. Even a good second detector cannot repair this failure retrospectively.

The spatially separate [Fe II] bow, HH 207, has a consistent fit in all 18 pilot settings. It overlaps the wings and saturation mask of a star. Its nominal fitted displacement is (−0.110, +0.409)″ over 4.02 years. The next tests address whether this one **pattern displacement** replicates and whether the other iron-feature neighborhoods in [the published sample](https://arxiv.org/pdf/1502.04711#page=25) show outward motion. Prior work already establishes expansion and the approximate motion. The new evidence would be an independent baseline, a test of near-constant propagation and the range of apparent motions in the same regions. No individual deceleration or change in material speed can be inferred from different filters alone.

## Image handling

Use only the two WFI16 exposures in [the inventory](inventory.json). Retain the 15 [Webb-selected stellar candidates](stars.json). Register each band by the same quality cuts as WFI18, requiring at least five stars per band, median radial residual below 0.035″ and change in the shift below 0.025″ on deleting any one star. Check all 18 variants of the primary pair. Fit templates to unmasked native detector pixels within radii 0.46, 0.60 and 0.76″ around each propagated position. Convolve the Webb image with Gaussian widths of 0.067, 0.087 and 0.107″. Fit a plane or quadratic locally, removing the same polynomial from the template. Scan both shift axes from −0.85 to +0.85″ in 0.05″ steps, numerically refine the five best local seeds within ±0.86″, and rank by the resulting positive correlation.

## HH 207

Use the 0.60″ radius, 0.087″ blur and quadratic background as nominal. Require correlation above 0.85 with a lead of 0.15 over every competing refined peak more than 0.15″ away. Require all 18 shifts within 0.075″ of that detector's nominal maximum, correlations above 0.75, at least 30 usable pixels per fit, the two detectors within 0.06″, and the vector within 0.10″ of the [published extrapolation](prior.json). Check the angular difference from the proposed explosion center against 15°. Keep the molecular fits, including failures, alongside the iron fits. The molecular sensitivity check uses the same nominal setting and thresholds.

## Comparison sample

All 17 published [Fe II] regions have been screened in [regions.py](regions.py), retaining the strongest nearby compact F162M peak. Number 1 is HH 207. Number 14 selected a bright star. Numbers 12 and 15 coincide with stellar reference candidates within 0.1″, so exclude both from the independent comparison. Most remaining neighborhoods contain multiple structures. The [WFI18 screen](regions_WFI18.json) leaves 2, 3, 7, 9, 10, 13 and 16 as the entire seven-region sample. Retain these identifiers regardless of the validation results. No new regions can enter the test.

Require the same five-setting consistency tests on WFI16, nominal agreement within 0.07″ between detectors and at least 0.12″ displacement on each. For a group result require five or more of seven to replicate, with a positive radial projection in every replicated region. The median absolute angular discrepancy must be below 20° and at least 10° smaller than for both control centers displaced 60″ east and west. These tests check consistency with outward motion. Closely spaced areas and a narrow opening angle do not permit an independent location or date for the explosion.

## Falsification

For HH 207 and the seven comparison windows, add translated templates to sign-resampled spatial blocks of the residuals from each nominal fit, using the real masks. Recover at least 90% of 40 trials within 0.08″ for a reported displacement. Compare with other Webb patches offset by 1.8″ and 3.0″ in 16 directions, scored at the discovered shift on WFI16. Require at least 20 usable displaced controls and a higher correlation than all but one. These overlapping controls and conditional injections are diagnostics. They cannot measure the rate of false associations in an unbiased survey. Report the full selection funnel, including failures.
