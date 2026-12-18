# M13G November F146 test fixed on 18 December 2026

## Prediction and sample

The single primary claim is repeat modulation of M13G in a separate epoch and detector. The registered radio position and the orbit in Yin et al. Table 1 fix the sky location and frequency. Companion irradiation predicts a positive coefficient of minus the sine of orbital phase, with maximum near 0.75. The earlier October report and November coadd summary are public. The individual November target pixels have remained held out here. [Yin et al.](https://arxiv.org/abs/2508.05998) · [Stinga, AstroNote 2026-373](https://www.wis-tns.org/astronotes/astronote/2026-373)

Use the eight consecutive 91-exposure WFI14 F146 visits, observations 008 through 015 of execution plan 02. Fit all available exposures in one terminal test. Exclude acquisitions and other detectors by construction. Use the unmodified exposure quality, edge, pixel and registration criteria in the accompanying scripts. Require at least 80% of scheduled exposures with a finite primary flux, all eight visits and phase coverage in all ten phase bins. A persistent acquisition failure is a data limitation. Verify the public product version against the header ledger.

## Measurement

Propagate the radio position with the cluster proper motion, convert the UTC midpoint to TDB, and add the projected Roman barycentric position divided by the speed of light. Fit the sine and cosine at the radio period with exposure averaging. The image registration uses field stars. Fluxes use the local PSF normalized within five pixels, simultaneous neighboring sources, a plane, and a median reference. The time fit includes a separate intercept per visit, four comparison-field components and the detector subpixel phases. The primary estimator, masks, imaging, control grid, injection routine and diagnostics are the versions of `m13_reduce.py`, `m13_orbit.py` and `m13_validation.py` committed with this document. For the eight long visits the aperture diagnostic sums reference-subtracted pixels with a mask at the nearest bright neighbor. Quantify absolute astrometric uncertainty from Gaia stars as part of the final assessment.

## Criteria for a replicated signal

- The positive heating coefficient must exceed the controls' one-sided 99th percentile by the finite-sample rank test, with empirical p below 0.01. It must also exceed the 99.5th percentile calibrated in the disjoint training field, a signed signal-to-noise ratio of 3.151. Use the fixed grid with the published mask and minimum data fraction.
- Require a one-sided visit-block sign probability below 0.01. Enumerate all 256 sign assignments of the visit scores under the null after projecting out the nuisance variables and cosine. The calculation assumes approximately symmetric independent visit scores. The spatial controls test a different failure mode. Report both probabilities separately.
- Require the free phase of maximum in [0.65, 0.85]. Fit the spatial modulation map at this same frequency. Require squared Mahalanobis distance from the radio position below 5.991 with the jackknife covariance plus a 0.15-pixel per-axis astrometric floor. Require the offset below 0.75 pixel and the major radius of the 95% ellipse below half the separation to the nearest measured neighbor. Include the Gaia field-star tie in the localization review.
- The independent aperture estimator must return a positive heating coefficient with maximum in [0.60, 0.90]. The sign must survive fitting the second harmonic. Check displaced periods, per-visit influence, PSF mismatch, motion, crowding and calibration before interpreting the amplitude. Image-extraction cross-checks on these exposures share their photons.

The primary family has one fixed location, band and period. Localization, free phase, aperture, alternate periods and other model checks can veto a claim. A failure of the fixed test closes this holdout for confirmation under modified methods. Report the outcome, assess other bands and M13E when supported by sensitivity, then continue through the ranked projects as needed.

## Calibration before opening the holdout

The October cadence sample recovered the known signal in 90 WFI02 images. Its PSF semi-amplitude was 0.0657 ± 0.0077 µJy at phase 0.7255 ± 0.0175, with errors from one-hour time blocks. The masked aperture gave 0.0571 ± 0.0079 µJy. These are aperture-dependent measurements. The closest measured bright neighbor is 2.64 pixels away.

The November training stamps cover a different sky patch centered 16 arcsec east. The extractor enforces a 40-pixel exclusion from the radio position. Injection into the registered control pixels used 30 neighborhoods, three phases of maximum, and 90 temporally spaced images across all eight visits. At 0.07 µJy the amplitude, phase and block-score cuts recovered 78/90 injections, rising to 89/90 at 0.10 µJy. Repeated phases in one neighborhood share noise. These are estimates for the sampled control field before the localization cuts. Measure recovery near the target on the full cadence for the final interpretation.
