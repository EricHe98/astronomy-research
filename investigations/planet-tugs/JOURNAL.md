# Can we weigh a planet by watching its star move the other way?

## Before opening the Gaia epoch data

I compared three opportunities from the literature, SIMBAD identifiers and archive inventories. The physical decision here is whether the star's own motion requires the inner imaged companion at roughly the proposed mass, even after allowing the more distant brown dwarf to tug on it. The image to make is the geometric prediction on the sky next to the actual residuals seen by Gaia.

| Question | Measurement, size and independent test |
|---|---|
| Do hidden planets shift the eclipses of HW Vir? | Test the 2,612 and 3,710 d signals of [Baycroft et al.](https://arxiv.org/abs/2309.05716) against Gaia with HD 72946 B as an orbit check. At 173 pc the timing amplitudes imply only 0.09 and 0.25 mas before fitting away linear motion. A short arc could leave hundredths of a mas against ~0.1 mas visit errors. Only one TESS short-cadence sector in the inventory. Too easy to confuse different timing solutions. |
| Has the dust streaming from two evaporating worlds changed again? | Recover BD+05 4868 Ab and K2-22 b at their known periods, then compare the area blocked per orbit in independent TESS seasons and check with ground transits. A percent-level dip is measurable in the bright system, but for K2-22 b even 0.03–0.15% sector limits matter. TESSCut inventories give only [55 and 82](https://arxiv.org/abs/2501.05431) and [45, 46 and 72](https://arxiv.org/abs/2407.17372), respectively. No later seasons to distinguish dust evolution from bandpass effects. |
| Can a star weigh its two photographed companions? | HD 206893. A six-year orbit of c should move the star by ~0.74 milliarcseconds (mas) in radius. A uniform 2014–19 simulation after a straight-line fit gives along-scan RMS ~0.35 mas for c, ~0.12 for B, ~0.43 together and ~0.12 difference between two published forecasts. At G = 6.6 expect order 0.1–0.3 mas per visit with bright-star calibration. Gaia lists 56 crossings and 31 visibility periods. Interferometry supplies orientation and phase, Gaia measures the star. Best leverage on c, much less on distinguishing masses. |

### Fixed predictions

Use the printed Jacobi medians with MJD 59000 phase zero, years of 365.25 days, relative orbits east and north. Verify the convention against GRAVITY positions. Each star displacement is opposite to its corresponding relative orbit, scaled by companion mass over enclosed mass including that companion. Use periods as printed. Predictions below are ordered B, c.

| Study | Masses (Jupiter) | Years | Eccentricities | Inclinations |
|---|---|---|---|---|
| [Hinkley et al. 2023](https://arxiv.org/abs/2208.04867), A.1 | 28.0, 12.7 | 25.6, 5.74 | 0.14, 0.41 | 146.8°, 150.9° |
| [Kral et al. 2026](https://arxiv.org/abs/2511.20091), 2, primary | 19.5, 11.1 | 30.5, 6.28 | 0.069, 0.283 | 142.0°, 142.5° |

Both use Hipparcos and Gaia EDR3 summaries. Neither Gaia DR4 as a whole nor the images used to infer these orbits are fully independent validation. Hold back all HD 206893 scans from MJD 57905 onward (after the EDR3 cutoff). Predict these from the earlier scans with fixed orbits and fitted position, proper motion and parallax. Score both forecasts, B alone, c alone and neither, with the same refitting procedure and no late adjustments. Also test a trajectory based on the images without Gaia absolute motion. Kral's Table 1 c position on 2021 Aug 28 disagrees with the paper's D.2 accepted polynomials and Hinkley. Use the order-six series in D.2, show the discrepancy and repeat without the disputed night.

### Calibration and decision rules

1. Before measuring the target, search HD 72946, a similar bright host, for curvature and its direction without giving the solver a period, angle or mass. Compare with [Balmer et al.](https://arxiv.org/abs/2309.04403) Table 5 (relative astrometry and velocities). Require positive curvature projection, improvement >25 in χ² over rectilinear motion and orbital scale within 30% of unity. If it fails, diagnose before interpreting the target. Check one synthetic signal with the same projection convention against the published images.
2. Take the 64 nearest comparison stars by squared differences in G, BP−RP and distance on sky divided by scales 0.45 mag, 0.4 mag and 12°, within 30°, G 5.5–7.8, BP−RP −0.4 to 1.8, with epoch astrometry. No cut on fit quality, multiplicity or residuals. Use those with ≥20 valid visits and ≥5 on each side for the split. Record exclusions. Apply fixed templates to each control, then inject both tugs, B only and half c plus B at its actual scan times and angles. Report completeness and false alarms. Empirically allow for unknown binaries in this comparison.
3. One median per crossing, ≥3 finite positive-error AF positions, successful centroids and location information where available. No selection on agreement with single-star motion. Equal visits, empirical noise floor at least 0.10 mas from comparison scatter. Treat observations within a day as grouped and delete entire half-year blocks. Check gate, scan orientation, colour, error weighting, outlier leverage, parallax and a freely oriented acceleration that could stand in for B or a more distant body.
4. Primary test on all visits asks whether adding the fixed c tug improves over a free B scale and five nuisance parameters. Require gain ≥25 in working χ², positive fitted scale on c even after deleting any one semester, greater gain than 95% of B-only controls, and lower late prediction error than B alone. Distinguish exact forecasts from families of orbits. Do not prefer one mass from an aggregate residual advantage unless it survives block deletion and plausible changes in phase, calibration and the other orbit. Secondary B and choice of published solution remain exploratory. If a rule fails, preserve the failure even if a narrower physical check succeeds. No inferred deuterium burning from a mass threshold alone.

## Second observable fixed before the target

ESA's [epoch format](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html) gives successful image fits as the low four CCD flag bits equal to zero. AF1's usual bit 13 is a bias correction fallback. The separate Solar System field for position information does not occur in this table. HD 72946 yielded a free east/north acceleration of +0.319/+1.023 mas yr⁻² against +0.332/+1.068 expected and a scale of 0.956. The solver received only scans.

ESO lists 154 public HARPS spectra from 2016 to October 2022. Add a line-of-sight test. The published solutions imply the star sped away from us by roughly 190 m/s between MJD 58249 and 59860. Over the same interval B alone predicts about 66 m/s. Use the visit-night median, remove only a common zero point fitted through 2019, and predict 2021–22 (especially the 19 spectra over eight 2022 nights after the Hinkley preprint). Retain scatter of at least 43 m/s per night for pulsations. Compare with a constant and B alone. Require a velocity change of the right sign and lower future RMS than either rival to count as support. Check both wavelength halves and no reliance on the single 2018 night. The two published solutions predict almost identical 2022 velocities. This checks the reality of the inner tug, with little power to distinguish those solutions. Earlier data overlap prior fits and the later programme membership of Kral's velocity input needs checking.

## What was fixed and what came later

In our recorded commit sequence the [design](https://github.com/EricHe98/astronomy-research/commit/5b49f3eac681491b8be8878f7ee62b53cbf29967), [velocity addendum](https://github.com/EricHe98/astronomy-research/commit/ea5d4c1fed3eb07e9516523596e0b5f2d57cbc0d), [imaging code](https://github.com/EricHe98/astronomy-research/commit/dc965ca914c8627c51041e1b831fae99fa0d9b35) and [controls](https://github.com/EricHe98/astronomy-research/commit/743de3bea01dfdbca1310f4093ff5153980755c9) precede the host analysis. This is an internal record. All observations were public. The temporal split is a backtest with the later values excluded from the fit. It cannot guarantee that other authors never saw them.

The minimum claim was an inner pull with the predicted sense, strength and independent velocity support. That passed. The single-orbit imitation, joint masses, long-baseline correction, velocity extraction details, model extensions and 2027 forecasts below are retrospective. We looked up the DR4 non-single-star solution during the analysis. The benchmark identity was known, its free curvature solver had no orbit input.

## Calibration and denominator

The comparison pool returned 2,110 rows, 2,109 after removing the host and requiring epoch availability. The nearest 64 span G 6.12–7.18, BP−RP 0.10–0.96, separations 1.05°–15.71°. Every one qualified. Of 5,419 field crossings 4,983 qualified, excluding the benchmark. The 10th, 50th and 90th percentiles of scaled median absolute deviations from five-parameter fits were 0.045, 0.057 and 0.658 mas. The long tail matters. The blind benchmark improved the raw sum of squared residuals by 42.73 mas² with scatter 0.065 mas after fitting its projected orbit.

| Added to the 64 real scan series | Gain ≥25 | Better later prediction than B | All conditions |
|---|---:|---:|---:|
| Nothing | 4 | 5 | 3 |
| B | 4 | 5 | 3 |
| B and half c | 25 | 35 | 5 |
| B and c | 57 | 60 | 55 |
| Hinkley pair | 59 | 61 | 57 |

The primary cut required the fixed c gain to beat the B-only 95th percentile (235.53) and 25, the scale to stay positive after every half-year deletion, and the pair to improve the later prediction. B is profiled out of the gain, explaining the identical native and B-only results. The injected pair uses our projection and the same templates. The Hinkley injection changes the orbit. Neither is independent evidence. The counts include real structure in matched stars and reuse controls to set the threshold. Two exceed the host gain even with B alone. No occurrence rate, discovery significance or survey completeness follows.

Of 96 target crossings, 29 have zero usable astrometric-field samples, one has one and 66 have 5–9. All 66 are gate 4 with no recorded blend or multiple peak. The last early scan was MJD 57891.6, the first later scan 58033.3. DR4 reports G 6.601, single-star parallax 24.410 mas, RUWE 2.427, zero multi-peak fraction and no photometric variability classification. Its JerkColour solution has significance 49.89 and goodness of fit 11.67. OrbitalAlternative has significance 0.77. No rows in the supplementary orbit or acceleration tables, multiple orbits, non-linear spectroscopy, RVS two-body or main mass table. The catalogue solution is a useful rival, never a precise period detection.

## Failed alternatives and surviving ambiguities

**Position.** For scan vector u and predicted star displacements b and c, fit the plate and b's scale to the data and c separately. Calling those residuals r and z, the fixed gain is (2r·z − z·z)/0.10². The fitted multiplier is r·z/(z·z). Fitting both scales gives B 1.17 and c 0.89. The early-only and late comparisons in the report instead use both scales fixed. The published medians are marginal summaries, so the combined tuple can miss even the original images. The Hinkley tuple misses B by about 11 mas as early as 2019. Kral's fixed later RMS is 0.123–0.149 mas under semester deletions versus 0.362–0.476 for Hinkley. A geometry refit to the 17 positions, holding the respective masses and distance fixed and using no Gaia scan values, gives 0.142 vs 0.409. The mass assumptions still carry earlier absolute astrometry.

| Change to the primary model | Gain | Scale of c |
|---|---:|---:|
| Free B scale | 380.0 | 0.890 |
| Replace B with arbitrary 2D acceleration | 209.3 | 0.930 |
| Also allow arbitrary jerk | 38.1 | 0.874 |
| Add colour term to B | 381.3 | 0.892 |
| Add third scan-angle harmonic to B | 264.8 | 0.918 |
| Only centroids used by Gaia's global solution, 56 crossings | 352.4 | 0.895 |

The jerk rival falls below the original empirical threshold, which itself was calibrated for B. The precise shape needs the imaging constraint. Giving each day equal total weight gives 0.901, formal-error weighting with a 0.05 mas floor 0.906. Including all finite target centroids changes no included crossing median by 0.001 mas. With a stellar radius around 1.3 solar radii the photosphere spans about 0.15 mas in radius. Even moving all light to its edge could not supply a 0.7 mas orbit. Extended scattered light and scan-dependent errors are harder to bound. The line velocities measure a different quantity.

**Spectra.** The 44 nights combine 127 early spectra, eight in September 2021 and 19 in October 2022. The 2022 run spans only ten days. Kral cites the Grandjean and Hinkley velocities, without an exposure list in the orbit section. [Zhang et al.](https://arxiv.org/abs/2611.17423) Table S4 lists 42 HARPS measurements through 22 September 2021. Thus 2021 overlaps, and the 2022 run is the best later comparison. We cannot guarantee it was unseen by every later study. The Gaia-plus-images fit uses no measured velocities. It predicts 35.5 m/s later RMS including just a zero point from the early velocities, conditional on the node choice.

The velocity algorithm was refined after inspection. An initial mismatched smoothing yielded about 207 m/s for a 200 m/s input. Matching the smoothing on template and spectra recovers a median 200.05 (range 177.52–201.31) after shifting the actual spectra. This tests the estimator. The 23 spectral pieces share a star, atmosphere and calibration. Splitting them 12/11 gives pair versus B RMS of 35.8/88.4 and 22.2/84.8 m/s. Reversing c alone gives 162.7 m/s. Removing the 11 May 2018 night gives 30.9/83.5. The host is a rapid rotator with pulsations. We adopted Kral's 43 m/s jitter as the minimum per night, increasing it to the within-night scaled median absolute deviation where larger.

Two high twilight readings with Sun above −6° occur on MJD 58229 and 58231. The former dominates the 91 m/s unweighted early pair RMS, with a two-exposure median +389 and scatter 648 m/s. Keeping only Sun below −12° gives 40 nights and later RMS 30.6/89.3. Earth's velocity also changes with observing season. Fitting a free slope against the observatory's barycentric correction on the early nights narrows the difference to 34.6/52.4 m/s. This is the more skeptical velocity comparison.

**One apparent orbit.** The printed Gaia solution has eccentricity 0.557, inclination 142.5° and epoch of periastron J2017.5 + 341.73 days. After removing five background terms, its along-scan difference from the Kral pair is 0.044 mas RMS. The two possible velocity orientations give later RMS 37.3 and 275.3 m/s. The first differs from the pair by only 17.1 m/s RMS about a free zero across the 44 nights.

For a broader test we fitted four free projected ellipse coefficients plus phase and eccentricity with eight starting phases at each period, bounded at e ≤ 0.88. On the noiseless sum a 10-year ellipse leaves 0.0034 mas RMS. We also fit a single 3D stellar orbit jointly to the 66 Gaia, two long-motion and 44 HARPS values, starting from both orientations. Each trial fixes period, varies six orbit parameters, solves the five plate terms from the astrometry and takes that parallax to convert to physical velocity with a floating zero point. Companion light is assumed negligible. These are example solutions, without exhaustive mode searches or a population prior.

| Years | Total host χ² | e | 2027 change in m/s |
|---:|---:|---:|---:|
| 5.74 | 151.3 | 0.28 | +79 |
| 6.28 | 118.5 | 0.27 | +91 |
| 8 | 87.6 | 0.39 | +2 |
| 10 | 75.4 | 0.49 | −169 |
| 12 | 77.2 | 0.55 | −84 |
| 14.40 | 71.3 | 0.61 | −47 |
| 20 | 72.4 | 0.69 | −18 |
| 30.5 | 69.8 | 0.77 | −5 |
| 40 | 69.8 | 0.81 | +2 |

For the paired fit the host cost excludes 40.16 from the relative positions and 0.02 from the stellar mass constraint. The two models use different additional information. No likelihood comparison of one companion versus two is implied. Without the long baseline or a velocity refit, even a 6.28-year single fit to Gaia alone can predict +115 m/s. Keeping the 2022 reference dates fixed while omitting each Gaia or velocity year in turn gives −61 to −29 for 14.4 years and −13 to +5 for 30.5 years. This spread excludes unknown calibration shifts and is conditional on those periods.

## What moves the masses

The image input is the order-six series of [Kral et al., Table D.2](https://arxiv.org/abs/2511.20091). At MJD 59454.125 Table 1 gives c at (−52.76, −69.36) mas. D.2 gives (−76.52, −82.71), close to order four and Hinkley's (−76.56, −82.74). The order-three fit at (−5.21, −42.76) is flagged unusable. Omitting that night changes the image-refitted later RMS to 0.133 mas and the sky mass to 9.47. We did not silently replace a measured point with a prediction.

We propagated two star-relative Cartesian states at MJD 59000, three free masses and a common parallax with Newtonian accelerations, including mutual gravity. The displacement of the host follows from the center of mass. The integrator evolves first derivatives alongside the positions and velocities. We whiten each two-coordinate measurement with the printed covariance plus 0.05 mas per axis in quadrature. We profile sky offset and drift and use a 1.29 ± 0.10 solar-mass stellar constraint as in Kral. The positions-only cost is 58.53 on 81 nominal degrees of freedom, including 37.79 from 34 relative coordinates. The full fit gives 109.85 on 126 nominal degrees of freedom. Errors in panel D use the local least-squares curvature, without a downward scale correction.

| Change | c in Jupiter masses |
|---|---:|
| Positions only, either published starting point | 9.40 |
| Delete any Gaia semester | 9.29–9.75 |
| Delete one GRAVITY year | 7.18–10.92 |
| Extra image error 0.025 or 0.10 mas | 9.15–9.53 |
| Correlated 0.10 or 0.20 mas image offset each year | 9.58–9.68 |
| Gaia floor 0.065 or 0.15 mas | 9.34–9.60 |
| Stellar prior center 1.19 or 1.40 solar masses | 9.16–9.66 |
| Add HARPS only / add long drift only | 10.56 / 10.44 |
| Both additions | 10.98 |
| Both, delete one GRAVITY / HARPS / Gaia year | 10.59–11.44 / 10.36–11.03 / 10.78–11.35 |
| Both, equalize total HARPS year weights / use Sun below −18° | 10.50 / 10.96 |
| Both, double long-motion errors / add 0.10 mas image season errors | 10.82 / 11.19 |

The equal-year stress multiplies each nightly error by the square root of that year's night count. Nights already downweighted remain so. Without the long baseline this takes 10.56 to 9.58. Fixing c at 13 Jupiters increases the full working cost by 13.3. Positions alone can trade a 13-Jupiter c against an 8.6-Jupiter B with cost 74.46. A single year of relative data can matter more than the local errors. We withhold any sharp mass exclusion or new cooling age.

**Why the long baseline moves the solution.** The sky-only fit predicts an east/north long drift of (93.944, 0.341) mas/yr versus [Brandt 2021](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/ApJS/254/42) (94.225 ± 0.025, 0.146 ± 0.016). We approximate the Hipparcos coordinate by 33 equally spaced samples over ±1.6 years at its coordinate epochs (1991.2, 1991.3), then use the actual early Gaia scans to estimate the orbit absorbed into the EDR3 positions at 2016.2 and 2016.7. Of 64 controls, 62 match uniquely within 1″ after propagation. The median DR4 minus long-drift offsets are (+0.026, +0.050) with scaled scatter (0.064, 0.040) mas/yr. We add those offsets to the catalogue values and use 0.08 mas/yr per axis. No correction and 0.10 errors give c = 10.91. These are sensitivity fits. Epoch averaging is approximate and early Gaia is shared. Full Hipparcos intermediate astrometry and cross-mission covariance are missing.

**Orientation and planning.** Reflecting one orbit through the sky plane barely changes the sky cost (58.93) but can reverse the velocity forecast. [Sappey et al.](https://arxiv.org/abs/2501.13917) Table 2 and §5 give Keck observations in 2020 and 2022 and a combined relative velocity for B of about +3.35 km/s. Our full orbit gives +3.90 and +1.53 km/s, supporting the sign. We did not fit that combined number as two precise points. The stellar velocities also favor the adopted orientation. For 15 August 2027 (MJD 61632) the combined fit gives the star +130.6 ± 10.3 m/s relative to the median model velocity on the eight October nights, with c at (−92.9 ± 2.1, −68.1 ± 2.9) mas east/north. The joint year-deletion envelope is (−95.2 to −88.5, −80.1 to −64.8) mas. Positions alone give +149.8 ± 18.7 m/s and (−88.0, −73.7) mas, as far off as (−69.7, −86.7) if 2019 is dropped. A new position beyond these ranges would challenge the mass fit. The formal velocity uncertainties exclude pulsations and any spectrograph zero-point change.

## Literature and priority

Checked on 29 December 2026, including 29 November–29 December. Identifiers included HD 206893, HD206893, HIP 107412, TIC 155782207, 2MASS J21452190−1246599 and Gaia 6843672087120107264. The J2000 position is near 326.34127°, −12.78335°. SIMBAD returned 190 references. VizieR within 6″ returned 343 tables in 196 resources. The VizieR VSX mirror returned no entry within 45″. The direct VSX endpoint refused access. The star's documented pulsations matter even though the survey flags are quiet. No eruption was identified in this history.

The arXiv identifier query returned 17 records overall and none dated in the last month in its metadata. OpenAlex returned four recent full-text hits, including [Roberts et al.](https://arxiv.org/abs/2612.00740), whose exoGRAVITY population table uses the earlier planet elements, and a study using the host as a diameter calibrator. We also screened the leading 150 matches to a wider DR4 query. Zenodo returned four records and none in the month, including an earlier [ERIS/SPIFFIER report](https://doi.org/10.5281/zenodo.21398830) without a usable orbit table. We checked the relevant Hinkley and Kral tables in the papers. Separate VizieR versions were unavailable in these searches.

[Zhang et al.](https://arxiv.org/abs/2611.17423) already fit two companions and discuss disk alignment in supplement §10. [Lagrange et al.](https://arxiv.org/abs/2611.26774) found no need for another body after accounting for the known pair in their earlier Gaia analysis. [Bendahan-West et al.](https://arxiv.org/abs/2601.02156) searched the debris disk with Webb. Those are important precedents. **Priority unresolved.** Indexed names can miss bulk analyses. No claim of first discovery, first dynamical mass or first use of Gaia.

A short archival measurement note could present the orbital ambiguity. A precision mass paper would need the individual Hipparcos scans, original interferometric calibration and correlations, paired reanalysis of the stellar spectra and a later position of c.
