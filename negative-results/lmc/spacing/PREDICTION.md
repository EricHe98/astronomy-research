# November detector-sampling test

18 December 2026 · No pixels from the 136 [selected visits](visits.json) have been accessed. They cover the same two eclipse events as the earlier WFI14 work. A second time baseline is still needed to validate the interpretation.

## What was already known

The [exploratory OGLE I fits](profiles.json) find changes in D, the interval between the secondary and primary relative to half the catalog period. We define the sign as positive for a late secondary. The four estimates in time order are +0.00122, −0.01628, +0.01688 and +0.02274 cycles. The first-to-last difference is +0.02152 with a night bootstrap standard deviation of 0.00403 cycles. The corresponding harmonic estimates change from −0.0021 to +0.0204. These exceed the [screening thresholds](PLAN.md). The early and middle V data agree in sign with the respective I estimates. The later V observations have insufficient coverage for both fitted centers.

The 123 WFI14 images already opened give D near +0.022 cycles in both apertures. These data motivated the test. The test asks whether the interval survives a separate selection of pointings and a different distribution of measurements across the eclipse flanks. It cannot by itself validate motion over multiple orbits.

## Locked test

Use [visits.py](visits.py) to select all remaining dataset M WFI14 visits within 0.132 cycles of either nominal center and at least 2.1 predicted detector pixels from the bad pixel at A. Use no other images. Use 1.5-pixel photometry for the primary measurement because the larger apertures have known mask losses. The previous study fixed the stellar positions and normalization method. The [test code](roman.py) uses the spacecraft midpoint and fits each eclipse within 0.13 cycles with the same symmetric model as the optical fits. The secondary is observed before the primary here. Wrapping each dip's phase separately accounts for this ordering.

- Predict primary and secondary centers at −0.002 and +0.020 cycles relative to the catalog and the nominal half-cycle. Each must be within 0.007 cycles. Require 0.015 < D < 0.029 and the 2.5th percentile of an 800-draw block resampling above 0.010. Draw circular blocks of three successive usable measurements within each event. At least 720 draws must fit.
- Require at least ten usable 1.5-pixel measurements on each flank, farther than 0.015 cycles from the predicted centers. Require six per flank at 2.1 pixels. Both extractions require at least 15 comparison measurements per exposure.
- At each radius require the constant-baseline fit, a sloping baseline and a Gaussian fit to agree with the main D within 0.004. Require a fractional loss above 12% near each dip at A, and absolute changes below 3% at B in the main aperture. Compare within 0.04 of predicted centers to the edges at 0.095–0.13 from the nominal centers.
- Preserve any failures. The interval is an empirical feature of the light curve. Apsidal motion, eclipse asymmetry and other physical explanations require separate tests. There is no claim of an independently predicted 2026 orbit.
