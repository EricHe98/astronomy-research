# Does the time between the two eclipses change?

18 December 2026 · Follow-up to [the localization test](../README.md). This question arose from a plot of that test. All optical observations released in the OGLE-IV collection, the 26 WFI15 stamps, 123 WFI14 stamps and 18 three-filter stamps in that analysis are exploratory. No further Roman pixels or earlier photometric survey epochs were used to frame this plan.

For the catalog period P = 0.9717279 d and HJD epoch 2460000.1305, measure the difference D = (secondary time − primary time) / P − 0.5 within an epoch. A common shift of both eclipses cancels to first order. A positive D delays the secondary relative to a circular, symmetric binary. The first fit of a shared shift had too few well sampled seasons. That inconclusive result stands. This is a separate investigation of the interval between the dips.

## Motivation

Tides can erase orbital eccentricity in close systems. [Zasche et al. (2026)](https://arxiv.org/abs/2609.26036) found that many published sub-day eccentric binaries did not withstand detailed checks. A measurable drift in the interval between the two eclipses would provide a test of the orbit and of competing explanations such as surface structure. The [LMC study of 162 binaries](https://arxiv.org/abs/2008.08362), the [updated catalog paper](https://arxiv.org/abs/2503.15596) and the catalog remarks file do not identify 31706 in a text search for this number. Check other identifiers and samples before interpreting novelty. No physical solution follows from a displaced minimum by itself.

## Analysis on previously opened data

- Fit each eclipse with its own center, width and depth. Use the published ephemeris consistently and allow the baseline and eclipse shape to change. Examine OGLE I before HJD 2456800, 2456800–2459450, 2459450–2460100 and after 2460100. These intervals were explored with harmonic templates. Treat the V series as a sensitivity check, with far fewer points. Check narrower time slices and period aliases.
- Compare a symmetric local profile, a flexible profile with a sloping baseline and a data-driven timing estimate. Require both flanks. Resample observing nights and retain individual time sampling. Include null simulations at the actual cadence, leave-season checks, alternation between even and odd cycles, and tests for asymmetric shapes. Test whether a constant separation plus a common clock drift suffices before considering apsidal motion.
- To prioritize a candidate, require an early to late change of at least 0.010 cycles in I with the same sign in two estimators and a nominal discrepancy above five resampling standard deviations in the main estimator. This is an exploratory selection rule. It is not a survey-wide significance level.

## Independent check

Freeze the numerical prediction, extraction, validation sample and rejection tests in a second commit before accessing any new observations. Use only unopened visits for validation. The remaining November 2026 visits sample the same events, so even a pass establishes robustness to detector sampling only. Seek historical evidence outside the initial data. A claim of changing spacing must survive plausible aliases, seasonal coverage and asymmetric brightness. An eccentric or precessing orbit requires further tests of a physical model. Reject or leave inconclusive any stronger claim if alternatives remain.
