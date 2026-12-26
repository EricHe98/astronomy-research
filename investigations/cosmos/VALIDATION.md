# Frozen validation, 2026-12-18

Only the 2023 and 2025 Webb and October and November Roman images have been opened. The [early results](early.json) give C/B local excess ratios of 1.139 and 1.096 at 1.15 μm. The difference is −0.76 estimated standard errors, and its sign depends on the foreground model. The planned discovery gate for a large temporal change has already failed. A change found only in the final visit would require new data. Keep the temporal test and register a separate **stability prediction** before opening May 2026 or December 2026.

## Webb

Use the exact [measurement](measure.py) and [comparison](compare.py) in this commit. Foreground-centred, 0.09 arcsec radius aperture, annulus 1.4–2 times this, local plane, 12-by-12 subpixels, no deconvolution. Treat local excesses as including host light. The alternative apertures (0.07 and 0.11 arcsec), quadratic background, and ±10 mas along each axis check sensitivity to wings, curvature and registration. The first and last F115W records are the main baseline. Evaluate all three pairs. F200W is exploratory.

Predict that each F115W excess ratio lies between 0.8 and 1.4 for every extraction, and that no two epochs differ by a factor of 1.5 or more. That scale is about 0.44 mag and smaller than the factor needed to take a near-unity ratio down to the published smooth-model value of 0.46. This is a coarse stability test. A change like the historical cross-filter difference could be missed.

For each pair form the change in log C/B. Use diagonal ERR propagation with an upward correction from the robust scatter at blank sites. Multiply its pair uncertainty by at least one and otherwise by the RMS of standardized differences at 19 control positions on the ring. These positions overlap and are a diagnostic, not 19 independent experiments. Take the absolute log change plus 2.40 times that error plus the largest absolute shift in log change under any of the seven alternatives. Require this sum below log(1.5) for **every** pair. The multiplier is a two-sided Gaussian Bonferroni approximation across three pairs. The bound is conditional on the noise model and the tested perturbations. No claim of unconditional coverage.

Reject the stability interpretation for a control difference exceeding four nominal errors, control RMS above two, or injected response outside 0.6–1.05 at C. Responses are exact changes in the linear measurement for unit-flux Moffat profiles with widths 45–70 mas and offsets up to 10 mas, at fixed registration. They test dilution, not absolute PSF calibration. A change at C with appreciable flux outside the aperture can give a much smaller measured change. No bound on a physical microlensing rate follows.

## Roman

Use F158 for timing and F062 as a separate test with less foreground light. Compare (C−B)/(C+B) in October–November against December. Require five errors, sign stability across all variants, corroboration on disjoint visits and detectors, and injection recovery for a temporal claim. Each group uses equal-weight means of count-rate amplitudes. Use the larger of across-frame scatter and propagated weighted-fit uncertainty for each contrast. Single exposures have only formal errors. Errors omit shared visit systematics and are diagnostic.

Separately predict positive C−0.46 B in both December bands at three estimated errors in each pooled band, positive for each visit and all pooled variants. Require that the injected four-image model with input C/B = 0.46 returns 0.36–0.56 in all nominal exposures and that injecting another 0.5 B at C adds 0.35–0.65 in units of recovered baseline B. These tests vary the Gaussian width from 50 to 90 mas before pixel integration. Fit widths, background harmonics, quality flags and 20 mas shifts are varied separately. An additional F158 fit on a resampled Webb scene can diagnose arc leakage if needed. A pass would replicate a known qualitative discrepancy in a new instrument and epoch. Its cause is unresolved.

Report all gates including failures. Exposures in the other six Roman bands are bookkeeping and context only. Keep the verbose fit results in the regenerable local cache.
