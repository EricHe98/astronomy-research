# Reproduce the Fomalhaut follow-up

## Offline · from a clean clone

Tested on Linux, Python 3.12 with NumPy 2.5.5, SciPy 1.18.1, Astropy 8.0.3, Matplotlib 3.11.2 and Requests 2.34.2. Set numerical threads to one. No archive credentials or cache are required.

```sh
cd negative-results/fomalhaut-cloud
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python3 verify.py
python3 verify.py --audit
python3 figure.py
git diff --check
```

The first command recomputes positions and target scores from reduced cutouts, ranks the stored comparison and injection results and checks the native Webb grids, detector flags and split exposures. The audit adds further Hubble reductions and tests each Webb mosaic band. The figure uses the same cutouts. Full-field control measurements, registered coordinates, implants and F200W visit summaries enter as intermediate measurements. Neither command reruns raw registration or remeasures all control pixels.

### Native Webb reconstruction

The additional [calibrated detector analysis](nircam/build.py) uses a separate ignored cache. Start in this study directory. The first command needs public MAST byte ranges and several GB. The second compares science arrays, 156 calibrated input hashes, 40 detector-quality range hashes and three mosaic digests. The default offline verifier already runs the statistical comparison.

```sh
python3 -m nircam.build
python3 -m nircam.recheck --archive ../../data/cache/fomalhaut-native/replay
```

[Maps](nircam/maps.npz) store the 30 mas score fields with the forecast at row 175, column 185. Columns increase east, rows north. The first eight channels alternate angles for four filters, followed by July 2026. `disjoint` holds the unpaired and two split maps, `fake` the 125 injected-source neighborhoods, and `dq` the 7×7 patches at the target and opposite position in five dithers per channel. The [manifest](nircam/audit.json) records which ranges were used. The reconstruction retains only Webb products from the second analysis. The Hubble measurements remain in the single parent reduction.

## Full archive replay

Start with an empty `data/cache/fomalhaut-cloud` under the repository root. Add pandas for the MAST metadata query. Run in the same directory as above. Allow several GB of scratch space. The first four commands retrieve only public STIS SX2 products. The final command also retrieves headers and SCI strips for 16 NIRCam mosaics.

```sh
python3 obtain.py train
python3 obtain.py first
python3 obtain.py repeat
python3 obtain.py late
python3 measure.py
```

The optional `python3 score.py train` reruns the untargeted annulus and six-roll calibration. `score.py first`, `score.py repeat` and `score.py all` replay the locked stages after their respective downloads. STIS CALSTIS 3.6.1 and Webb pipeline 3.0.0 are the versions recorded in these products. [inputs.csv](inputs.csv) records SHA-256 for 143 whole STIS files and two inclusive byte ranges per Webb file. MAST may reprocess them. A changed input fails the archival comparison. Inspect the calibration before using a new version.

`measure.py` recomputes from those inputs without reusing processed arrays. It writes `replay.npz` only to the ignored cache and compares all 80 numerical arrays to [evidence.npz](evidence.npz). The comparison allows numerical differences of 3×10⁻⁵ absolute plus 10⁻⁵ relative. It does not update the reference.

## Reading the evidence

- NumPy axes are row north, column east. Sky centers are east and north in arcseconds. Hubble stamps are 79×79 at 0.050763″/pixel. Center pixel 39 is the nearest lattice point to the forecast. The Webb stamps are 103×103 at 0.030″/pixel, centered analogously at pixel 51. No pickled arrays.
- `meta` columns give visit (100 added for GO-17459), roll in degrees, UTC MJD start, seconds, spike x/y and inner/outer estimates, zero based. `field` holds the bright comparison in 2023 then 2024. `flags` gives visit, nearest detector x/y, center DQ, counts with flag 16 alone and with other flags in a 7×7 box. `detector` holds forecast offsets in pixels.
- `train, one, all, late` are the 2023–26 roll stacks. `all` orders visits 37,39,41 then 38,40,42. `sep, internal, clipped, small, large, valid` change the reference split, reference year, clipping, smoothing or pixel mask. For `*_test` the first row is the target. Columns give east, north, compact fixed and best score, broad fixed and best score, then eligibility. All comparison positions are retained. Invalid entries can be NaN. `matched` holds eligible phase-matched controls by width and statistic.
- `paired` holds the two-axis translation in arcseconds then two groups of four compact fixed scores. Each uses the discovery, original forecast, circular and propagated July Webb positions in that order. Row zero is the target. The verifier independently recomputes its scores from the separate-reference cutouts and compares the two minima across the jointly covered regions. [PR #73](https://github.com/EricHe98/astronomy-research/pull/73) is referenced only for its rounded July position. Its checkout is unnecessary.
- `profile` is the empirical point template. `*_compact, *_broad` give injection east, north, eligibility, added filtered response, fixed score, best searched score, recovered minus input east and north. `rivals` and `web_rivals` follow the ordering in [motion.py](motion.py). The Hubble trial fields are fixed and maximum filtered intensity, background, noise, best grid shift x/y, coverage, eligibility.
- Each Webb filter stores registration, point and broadened response, raw high-pass and opposite-roll residual cutouts, tests and ranks. Registration columns are visit, derived x/y within strip, nominal x/y, fit spread x/y and flattened two-by-two sky transform. Test rows give fixed and maximum score, median, local noise and eligibility. Rank entries give denominator, fixed exceedances and search exceedances. Both F090W control distributions are included.
