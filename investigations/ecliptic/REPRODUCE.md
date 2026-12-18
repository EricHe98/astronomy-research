# Reproduce the ecliptic orbit test

Use the top level of the public repository as your starting directory. The analysis used Python 3.12 on Windows. The quick test needs only Python.

```sh
python investigations/ecliptic/check_examples.py
```

The offline check derives orbital elements from the saved Cartesian positions and velocities, checks the decisions and counts the frames with a five-pixel margin. It expects NMSR02, 06, 07 and 08 to pass the primary screen and NMSR06, 07 and 08 to have both more restrictive examples. Checking the sky residuals afresh requires downloading the original astrometry.

## Refit the orbits

In a fresh virtual environment, install [the dependencies](../../requirements.lock). Run the following commands in order.

```sh
python -m pip install -r requirements.lock
python investigations/ecliptic/orbit_test.py
python investigations/ecliptic/orbit_test.py --wide-gap
python investigations/ecliptic/audit_orbits.py
python investigations/ecliptic/check_examples.py
python investigations/ecliptic/figures.py
```

The first program downloads two small files from the [pinned public candidate repository](https://github.com/Belzedar94/roman-day1-13-ultrafaint-tnos/tree/c43dc3a92f723a60b6e118a5328cca742ecb4a58/data) into `data/cache/ecliptic/` and checks the [input digests](evidence/astrometry_sources.json). The primary run uses the supplied WFI01 header states. The audit uses the [JPL Horizons query and cached state vectors](evidence/roman_horizons.json). To refresh those vectors in a separate checkout, move that file aside before the audit. The raw service text can change between requests.

### Orbit model

1. Convert the UTC stack epochs to TDB. Interpolate the barycentric Roman positions and velocities with cubic Hermite polynomials. Use an inertial frame translating at the Sun's barycentric velocity at the reference time, MJD 61313.96 UTC. Over this short arc the Sun's acceleration in the barycentric frame is neglected.
2. Sample observer range from 3 to 85 au every 0.025 au and 21 line-of-sight velocity fractions between −1 and +1 times the local escape speed for the object. Fit the tangent-plane position and angular velocity in both coordinates, correcting for the moving observer, solar gravity and changing light time. Reject examples with nonnegative heliocentric two-body energy. Treat reported RA errors as eastward sky-plane errors.
3. Compute residuals using a third-order expansion for the short arc. Check each saved example by integrating the Cartesian differential equations with DOP853 and iterating the emission time. The saved states are heliocentric, with ICRS axes, in au and au per TDB day at the stated emission time. For each trial family save the lowest χ² passing example if one exists, otherwise the lowest χ² failure. The unrestricted bound result always gives the lowest χ² sampled. The finite grid provides examples and does not find a guaranteed continuous optimum.
4. In the [independent observer audit](audit_orbits.py), compare the Roman observer with 28 JPL samples, retain the raw comparison and translate the reference position by the observer difference. This keeps the fitted line of sight fixed. Check uniform stacks with Simpson integration across each 294.11-second exposure. The two F146 windows use the first and last 12 images. The two windows in each 48-image filter use the first and last 21. The single combined F158 time uses all 48. These averages reproduce the published times to their quoted precision. Actual weights are unknown.

The [criterion](PLAN.md) was fixed in local commit `1654cd0`. The comparison of wholly interior and exterior example ellipses and the wider-gap stress test were added during analysis. The tabulated confidence threshold describes goodness of fit at fixed range and range rate. The search does not assign likelihoods to populations.

## Recompute the detector geometry

Use a clean cache. The source [visit list](evidence/visits.json) was obtained from [STScI](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets). The per-exposure version and header hashes are in [WFI01](evidence/wfi01_headers.json) and [WFI09](evidence/wfi09_headers.json). The shared [ASDF reader](../../scripts/roman_cutout.py) uses HTTP byte ranges. A connection that strips the Range header will fail.

```sh
python investigations/ecliptic/target_frames.py --band f158
python investigations/ecliptic/figures.py
python investigations/ecliptic/check_examples.py
```

This uses only sky-to-pixel transforms for the two stored example trajectories. No F158 flux enters the orbit calculation. The [follow-up protocol](EDGE_TEST.md) defines a separate photometric test, with the trajectory predictions and code fixed locally in `93d71ea`.

To reconstruct the original observing inventory separately, the following optional commands read the WFI headers. The last one repeats a live JPL query for bright control objects and may return a different catalog as orbits are updated.

```sh
python investigations/ecliptic/inventory.py --detector 1 --headers
python investigations/ecliptic/inventory.py --detector 9 --headers
python investigations/ecliptic/inventory.py --detector 1 --known
```

The bright query is a field inventory. It cannot establish that an object is new. Earlier [short-arc admissible-region methods](https://dev.pan-starrs.ifa.hawaii.edu/project/MOPS/papers/Milani.2003.I-OrbitDeterminationWithVeryShortArcs.pdf) motivate testing a range of gravitationally allowed trajectories. The contribution here is their application to these particular reported positions and the associated Roman detector geometry.

## Measure NMSR08 in three filters

Run `python investigations/ecliptic/check_edge.py` for an offline recalculation of the fixed scores. In the [sample table](evidence/nmsr08_samples_uJy.csv), each row gives the filter, exposure and orbit example. The `dy_0` column contains the fitted target amplitude. The other 92 columns give equally processed trajectories offset along the edge by the indicated number of pixels. The robust scatter is 1.4826 times the median absolute deviation of the path means.

For a full replay use the environment above and the released orbit states. The following commands acquire all 120 WFI09 cutouts, including the later background images, and write new evidence in the investigation folder. Use a clean checkout if you want to compare files afterward.

```sh
python investigations/ecliptic/target_frames.py --band f146 --pixels
python investigations/ecliptic/target_frames.py --band f106 --pixels
python investigations/ecliptic/target_frames.py --band f158 --pixels
python investigations/ecliptic/measure_edge.py --band f146
python investigations/ecliptic/measure_edge.py --band f106
python investigations/ecliptic/measure_edge.py --band f158
python investigations/ecliptic/export_edge.py
python investigations/ecliptic/edge_diagnostics.py
python investigations/ecliptic/field_registration.py --refresh-wcs
python investigations/ecliptic/check_edge.py
```

The archive steps use HTTP ranges and may transfer over a gigabyte. Cached arrays are stored under `data/cache/ecliptic/edge/`. Image versions and header hashes come from the WFI09 ledger. The measurement checks the cached science and quality array digests. Compare the resulting per-band position tables with the originals to check the released digests. Masked pixels can trigger all-NaN warnings. The primary score uses a fitted Gaussian with a constant local background. The later diagnostic sums a two-pixel-radius aperture and subtracts a local annulus using a stricter mask and a separate reference. The [report](NMSR08.md) explains what these scores can establish.

Run `python investigations/ecliptic/archive_screen.py` to refresh the [fixed-field inventory](evidence/archive_screen.json). MAST holdings can change. The two interfaces have different search radii and product groupings. Counts include multiple detectors in the same exposure.

### Relative registration

The field test uses median images of the science frames with all nonzero quality flags masked. It starts with F146 local peaks above 20 robust scatter units, omits the target trail and fits a circular Gaussian and flat sky. Of 29 compact references, 24 pass the same profile quality cuts in every band. The detector position of each reference is projected to a common sky anchor with F146 frame 13. The median of its predicted locations across each band's headers estimates the effect of pointing and filter changes. Subtract the predicted displacement from the measured one, then take the median over sources. The spatial check fits each offset as a plane in detector coordinates and evaluates it at the mean predicted F158 position. Source scatter is not the uncertainty of the moving object.

Omit `--refresh-wcs` to reuse the [saved coordinate transforms](evidence/nmsr08_field_mapping.json) with cached cutouts. The offline check recalculates the median field displacement, scatter and target drift from the stored individual fits and verifies the exposure lists.
