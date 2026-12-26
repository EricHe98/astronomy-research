# Which component loses light?

18 December 2026, before extracting any Kepler pixel time series, transit difference images or pipeline centroid offsets. The input inspection used the Kepler file listing, Q1 headers and the calibration grid. This is a dated analysis decision, not a formal external preregistration.

## Systems and predictions

The five pairs below have two Gaia sources with proper motions, independent high-resolution imaging and Roman coverage. The vector points from the brighter Gaia G star (A) to the fainter one (B). East and north are tangent-plane arcseconds at 2011.0. The fits will use the full values in [the geometry table](evidence/geometry_check.json). These are deliberately selected case studies, with no completeness claim.

| KOI | Signals compared, first minus second | East | North | Role |
| --- | --- | ---: | ---: | --- |
| 284, Kepler-132 | .03 − .02, .01 − .02, .01 − .03 | +0.860 | −0.110 | Known dynamical split of the 6.18 and 6.41 day signals. Test the orientation and the placement of the 18.01 day planet. |
| 1359, Kepler-1744 | .02 − .01 | −0.676 | +1.238 | High signal-to-noise candidate at 104.82 days and a confirmed 37.10 day planet. |
| 298, Kepler-515 | .02 − .01 | −1.993 | +0.105 | Comparable-brightness pair with 57.38 and 19.96 day signals. |
| 1050, Kepler-755 | .02 − .01 | −0.592 | −1.973 | Two short-period signals. Frequent events give a check on quarter stability. |
| 1781, Kepler-411 | .02 − .01 | −1.631 | +3.039 | High signal-to-noise common-host control. Exclude the more timing-sensitive .03 from the comparison. |

[Lissauer et al.](https://doi.org/10.1088/0004-637X/784/1/44) already inferred that the two near-six-day planets in Kepler-132 cannot stably orbit the same star. Repeating that inference alone is not a discovery. The [NASA archive](https://exoplanetarchive.ipac.caltech.edu/overview/Kepler-132) also lists a longer-period signal, excluded from the comparison by the initial cuts. Mask its transits. The two Gaia fits for this pair have high RUWE, a warning that a single-star astrometric model is inadequate. The optical 0.876″ pair at position angle 97.2° provides a separate check. The merged Roman saturation mask tests only an axis, never a sign or two centers. In the other four fields the two centers agree with the propagated Gaia displacement to 0.054″ or better in every cutout. Saturation and use of a predicted search position prevent treating these residuals as calibrated astrometric uncertainties.

KOI-2093 was inspected because of its short-period candidate. The 2.08″ imaging entry has no matching Gaia source in the cone. Two other Gaia neighbors are much farther away. Keep this field outside the five-pair experiment until that discrepancy is resolved.

## Test before opening the second half

1. Use all available full science quarters Q1–8 for the first test and reserve Q9–17. Both halves sample a range of spacecraft rolls. Exclude Q0. Report any missing seasons and unequal coverage. Never substitute DR25 centroids for the second half.
2. Use the DR25 linear ephemerides and the calibrated long-cadence target pixels with quality zero. Mask every other catalog transit. Estimate missing light by interpolation from both sides of each event, with a pointing correction inferred out of transit. Fit the archived Kepler pixel response function (PRF) using a common reference for all signals in a quarter. Transform each offset into east and north with the image WCS. Use the same algorithm on both halves.
3. Blind to sign, project the first-minus-second displacement onto the predicted vector and its perpendicular. The allowed along-axis predictions are 0, +1 and −1 in units of the binary separation. A positive value means the first signal falls on B and the second on A. In each half require at least four distinct events per signal, at least two spacecraft rolls and a recovered photometric signal-to-noise of at least 6 per signal. Estimate uncertainty by event resampling with a quarter sensitivity check. Add a floor of 0.05″ per coordinate to the relative displacement for each half. Inspect the effect of doubling this floor.
4. For a split require the same sign and at least 3 standard errors from zero in **each** half, and at least 5 combined with a shared 0.05″ floor. Require agreement with the proposed vector within 2.5 standard errors in both projections per half. Check all seven comparisons, count both signs, and quote the search scope. For an association with a known split component, require consistency with zero and exclusion of both split alternatives under the same thresholds. Do not interpret a failed significance cut as evidence for a common host.
5. Before interpreting an apparent detection, test off-transit windows and artificial signals placed on each component, alternate windows or a second reduction, leave-one-quarter-out estimates, timing variation, sign and contamination by other periods. Reject a detection dominated by one quarter or an orientation-dependent systematic. A comparison with DR25 and the published record follows the separate pixel tests. They reuse the signal data. Seek a separate instrument or an independent constraint for host attribution. Keep any unresolved result qualified.

### Reproduction sequence

From the public checkout, install the root requirements lock in a Python 3.12 environment. Run the following in order. The first three commands retrieve public data. Large local files stay under the ignored cache.

```sh
python negative-results/kepler/footprints.py
python negative-results/kepler/neighbors.py
python negative-results/kepler/roman.py
python negative-results/kepler/geometry_check.py
```

The [Roman manifest](evidence/roman.json) gives the original ASDF object versions and hashes of the header and all three extracted planes. The [catalog measurements](evidence/neighbors.json) contain the VizieR query parameters for Gaia DR3 and [Furlan et al.](https://doi.org/10.26093/cds/vizier.51530071). The hashes there cover the table text without dynamic comments, with LF separators and no final LF. The [sample manifest](evidence/sample.json) gives DR25, STScI and MAST provenance.
