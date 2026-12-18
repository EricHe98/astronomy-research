# Can a steady neighbour appear to eclipse?

18 December 2026. Follow-up to the [sample design](SELECTION.md). No new target pixels have been opened. The calibration below is an opportunity to reject a method. The later astrophysical tests remain separate.

## Locations and dates

Use all 15 distinct early/late detector combinations in the sample. For each, take the target with fewest early primary-window measurements, breaking ties by OGLE ID. Try 24 directions at a radius of 45″. Keep the direction maximizing minimum detector-edge clearance over both dates while staying more than 38″ from every target and from other selected fields. The [coordinate list](fields.json) gives a minimum target distance of 42.415″. The 181-pixel boxes have half-diagonals below 18″, checked from the Jacobian. None of the 27 target centres enters a box.

Use a deliberately short eclipse of six exposures against ten comparison exposures, the minima in the cohort cut. On 17 November take the first six against the last ten. On 29–30 November take the last six against the first ten. Opposite ends of a run expose long-term drift and a change of pointing. They do not test every intermediate pointing. The design has 480 control stamps from 352 detector files. Stars in one patch share image errors and combinations can share detector files. The two dates use the same local sky. For a full survey, repeat the controls at the actual sampled phases on stars outside the neighbourhoods.

## Decision rules

Before inspecting a control difference, choose the registration and test code using only optical data and the earlier pilot. Match stars by Roman baseline brightness and nearby resolved peaks, including the 0.35–1.2″ range, in the off-target fields. Compare the strongest false loss inside a 1.2″ search circle to the brightest baseline peak there. Count both positive and negative extremes, retain misregistrations, saturated and masked cases in the ledger, and test whether the same alternative repeats. Use fields as the resampling units, with a separate detector comparison. A pooled collection of individual exposures cannot establish the systematic error.

Keep the thresholds from the selection record. Each reported range needs a 95th-percentile false deficit below 5% and positional floor below 0.10″. Failure limits the interpretable range. A blank field, a missing match, too few stars, or an uncertain reference cannot be counted as success. Confirm any revision on a separate field or time window before opening target data. The control protocol must be locked for the science sample. If residuals rival a plausible eclipse, keep those targets sealed.

The baseline dates, star masks and profiles used for calibration do not constitute an independent detection of any object. Retain the raw images at the archive, downloaded stamps in ignored storage, and the selection, code, compact results and hashes in Git.
