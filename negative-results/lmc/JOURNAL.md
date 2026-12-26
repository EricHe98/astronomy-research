# Large Magellanic Cloud research journal

## 18 December 2026 · Feasibility

After [the Kepler-132 investigation](https://github.com/EricHe98/astronomy-research/pull/4), tested [the double-eclipse idea](PLAN.md) against public metadata. Reproduce with the public checkout’s root requirements and the command below.

```sh
python negative-results/lmc/coverage.py
```

The [compact output](coverage.json) identifies input tables and hashes. Of 15,570 MAST detector records for PID 1018, only 14,310 belong to the exact 795 listed visits. The 1,260 other records have been excluded. Match to the signed spherical edges of each detector, requiring at least 5″ margin. Longitudes and latitudes in the input catalog are J2000. The phase calculation is a planning approximation using the exposure start plus 33 seconds and a geocentric heliocentric correction. Check spacecraft geometry and time conventions before using actual eclipse timing.

Only OGLE-LMC-ECL-32348 of the 113 flagged double eclipsing variables has coverage at this margin. It appears on WFI10 in 216 early exposures, with none expected within 0.04 cycles of the catalog primary eclipse. The second series misses it entirely. These data do not allow the proposed two-epoch test. This says nothing about whether the object is a physical quadruple.

## Same day · Individual eclipses

The crossmatch found 1,399 catalog eclipsing systems and 754 with coverage at both epochs. Excluding the 113 flagged systems, select non-contact binaries with maximum-light I between 17 and 20.5 mag, inclusive, and a primary eclipse at least 0.35 mag deep. Require each epoch to have six or more exposures within 0.04 cycles of phase zero and ten or more at absolute phase 0.15–0.35. There are 27 candidates. These are timing opportunities, with no evidence yet of blending or new variability. Eccentricity could put a secondary eclipse in a nominal baseline window.

Next, retrieve the public OGLE time series, check literature and estimate ephemeris drift. Rank using predicted timing stability and independent evidence of close neighbors. Determine whether enough bright, unsaturated reference stars are available. No Roman image pixels have been used. The first study will use the 17 November epoch to define a signed position prediction, reserving 29–30 November for a separate test. If a blend is established, quantify its effect on the inferred eclipse depth before interpreting the binary’s physical properties. The next alternative is Orion.

## 18 December 2026 · OGLE screen and 17 November images

The published visit list excludes 69 additional LMC exposures and one pointing outside the field. Keep the primary sample fixed. The 27 OGLE I series yielded at most six seasons meeting the first sampling and timing quality cuts. No target could enter the eight-season timing test. Many early seasons have fewer than 70 observations and most observations are concentrated in the final two seasons. A shorter timing baseline does not test whether the period is changing. The two dense late seasons of 31706 are consistent with the catalog ephemeris to about 0.001 cycles.

Selected OGLE-LMC-ECL-31706 because of the 0.93″ Gaia neighbor, the optical color discrepancy, an adjacent eclipsing control and the detector change. A SIMBAD search suggested a positional mismatch. The 2016 VizieR record independently identifies the older coordinates and a different OGLE-IV and OGLE-III association. The 2024 update already gives a revised position. Its physical identification and the dominant neighboring light are the questions. No individual discussion of 31706 emerged from the publication and identifier search. The direct SIMBAD service timed out, so use the original catalog for the quantitative comparison.

The [signed prediction](VALIDATION.md) and analysis code freeze the separate WFI14 test before opening the second time series. All 26 discovery images and both OGLE light curves were available when choosing it. The first trial of unrestricted image subtraction gave a spurious fit near a saturated star. Keep the revised search symmetric about both candidates and test the predicted deficit at the adjacent binary's eclipse time as a control.

## 18 December 2026 · Localization and dilution

Both WFI14 missing-light peaks agree with A in the [first sample](validation.json). The count requirement failed. Pixel (1985, 462) accounted for all 46 nearby flagged samples. The [follow-up design](RESERVE.md) fixed 48 other images of the same eclipses by pointing and predicted phase. The 2.1-pixel aperture retained all of them. The 2.7-pixel check still failed. Preserve both failures. A later trial must not be used to retroactively validate this protocol.

Both spatial tests favor A. Aperture summation reduces the measured fractional dips by about 60%. Independent PID 1006 frames show B changing from fainter to brighter than A with increasing wavelength. The optical color discrepancy is sensitive to phase coverage, particularly for the secondary. See the [report](README.md) for the measurements and limits. The [cached replay](REPRODUCE.md) regenerated all 17 JSON and figure products without changes. The offline checks also reproduce the mask failures.

### Ranked checkpoint

1. Investigate the timing of the two eclipses separately. The F146 secondary appears late relative to half a cycle. Exploratory harmonics on the previously inspected OGLE I series suggest a change in the separation between early and late seasons. The eight-season common-shift screen remains inconclusive. Fit each dip, quantify phase sampling and aliases near one day, then freeze a prediction before accessing additional images. The 26 WFI15, 123 WFI14 and 18 PID 1006 frames here, plus OGLE IV data, are already seen.
2. Proceed to the Orion ejecta and archival proper-motion investigation in the [ranked alternatives](https://github.com/EricHe98/astronomy-research/blob/codex/roman-microlensing/ALTERNATIVES.md). Revisit the under-sampled double eclipsing systems if a new field or epoch becomes available.
