# Replaying the 331P measurement

## Offline

Start at the repository root in a clean clone. With the packages installed, neither command needs the network, a catalog service or a data cache. Reference stack for the original reduction includes Python 3.12, NumPy 2.5.5, SciPy 1.18.1, pyerfa 2.0.1.5 and Matplotlib 3.11.2.

```sh
cd leads/gibbs-fragments
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python3 verify.py
python3 figure.py
git diff --check
```

The verifier prints every local maximum above the reporting threshold, detector support, rotations and recoveries, the full split checks, pixel fits, date deletions, rival costs and predictions. Earlier fields each return two matches because the same pair matches both forecasts. Both 2024 fields return zero. For May, `published spacings and measured configuration` reports the three additional recovery counts at the observed contrast. `native.shape_test` uses the unresampled cutouts and per-frame primary widths in `frames.json`. Its four numbers per rival are prediction costs relative to two compact sources, ordered by spacecraft orbit. A positive number favors the pair. The last line should start with `PASS`. A match of the replay confirms the calculations, including the failed identification. The figure is generated from the same inputs. Filled circles use the retrospective coupled integration in `mutual.py`. Open circles use the original approximation including the Sun and planets only, with an optional transverse push. The solver tests zero internal masses against the original predictions, then fits half, primary-only, nominal and double masses. The verifier prints both components of the fit, alternate uncertainty choices, Gaussian and aperture fluxes and the unconstrained extrapolation. Font rendering can differ between systems.

### Data behind the figure

* [frames.json](frames.json) records HST exposure roots, midpoints (MJD UTC), seconds, orientation, primary centers, Gaussian width and height, background and SHA-256s for the downloaded SCI and DQ byte rows respectively. Crop and center use zero-based x,y pixels. Add crop to center for full-chip coordinates.
* `field.npz` contains the combined and individual spacecraft-orbit images, in that order, for `2015`, `2018`, `may` and `july`. Decode with `peaks.load`. Counts per second are 0.025 sinh(value / 175), with −32768 for missing data. Pixel (310,310) is the primary. Right is west and up north, 0.04″ per pixel. Panels A–B rotate these maps onto the projected B axis after filtering. Crops do not set the search boundaries.
* `native.npz` contains compact 57×57 detector cutouts in electrons for the May pair, with flags masked, plus four filtered maps and an inclusive map. `native.data` restores map values (1/800 units, same sentinel). Offset on the sky in arcseconds is [x−28, y−28] × basis + origin per exposure. `sigma` and `bg` are detector noise and sky in electrons, `idx` the orbit index, `bad` the center flag, `limits` the signed distances in pixels to the nearest chip edge for B and the two C forecasts over May then July.
* [earlier.csv](earlier.csv) is the derived astrometry from [Hui & Jewitt's Table 2](https://arxiv.org/pdf/2210.01432). Retain all rows with both pieces. Convert calendar days to MJD UTC. For primary → B and B → C take 15 times the RA difference in seconds of time times cos(reference declination) and the declination difference in arcseconds. Combine each pair of published coordinate errors in quadrature. `models.nightly` groups by integer UTC day. Panels C–D use this file and the measured May positions, without a hand-entered point table.

## Optional rebuild from Hubble

In the same directory, install Astropy (tested with 8.0.3) and Requests (2.34.2). Use an empty ignored cache to obtain the latest public calibrations. The code queries [ESA's Hubble archive](https://hst.esac.esa.int/tap-server/tap) and requests byte ranges of the individual `_flc.fits` products from [MAST](https://mast.stsci.edu/). It checks the target, chip and filter. A proxy that strips Range requests will fail explicitly.

```sh
python3 obtain.py early may july
python3 combine.py 2015 2018 may july
python3 -c "from peaks import pack,PREFIX; pack(PREFIX)"
python3 native.py
python3 -c "from obtain import distortion; print(distortion())"
python3 verify.py
python3 figure.py
```

This replaces the three derived image products. Check the exposure digests and field scores if MAST has reprocessed any image. Full images and intermediates stay in ignored `data/cache/` at the repository root. The extra distortion comparison retrieves one full May file. A rebuild from the 86 cached archive cutouts reproduced both compressed arrays and the frame ledger byte for byte on the extraction machine. Offline verification starts with the derived products and cannot audit the original detector flags or redownloads.
