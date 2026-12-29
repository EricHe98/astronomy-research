# Reproduce the Fomalhaut measurement

## Offline

Run from `leads/fomalhaut-cs2/` in a fresh clone. Tested on Linux with Python 3.12, NumPy 2.5.5, SciPy 1.18.1, Matplotlib 3.11.2, Astropy 8.0.3 and requests 2.34.2. Use the default fonts and the Agg backend for a pixel comparison. Neither command needs MAST or a cache.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python3 verify.py
python3 figure.py
git diff --check
```

The verifier recomputes the Hubble searches, annular ranks, translated controls, Webb combinations, injection recovery, photometry, positions and physical comparisons. It checks the known failures as well as the surviving signal. The figure reads the same inputs and overwrites `cloud.png`. Exact floating-point and raster output can depend on library and font versions.

* [maps.npz](maps.npz) contains derived data, loaded with pickling disabled. STIS `cs1`, `discovery` and `test` maps have zero-based origin (326,326), 50.77 mas/pixel. Columns increase east and rows north. `registration_*` contains two center estimates (x,y pixels), orientation, exposure seconds and start MJD per product. `*_rolls` and `weak` are local crops. Plant columns are input x,y and FWHM in pixels, recovered minus true east and north in mas, score, injected increment and original filtered rate in counts/s.
* `web` contains nine single-angle score maps on a 30 mas grid with the forecast at row 175, column 185. Channels are the two angles of F090W, F140M, F182M and F210M in that order, then 2026 F090W. The compact maps use float16. Flux, local noise and dither sensitivity use higher precision. `leave` gives five paired deletions then narrow, broad and nominal fits. `places` gives injection offsets in mas, `fake` the 7 × 7 score neighborhoods and `added` the measured increments in µJy. Missing coverage stays NaN.
* `disjoint` stores four-filter score maps by reduction (no opposite reference, odd, even) and angle on the same grid. `channel` stores the eight forecast scores in each reduction. `checks` stores both angle scores at the nearest cells of the 125 artificial sources and `increment` their added flux in µJy per channel. The verifier restricts the comparison to the same measured 135-cell footprint. `dq` has axes channel, dither, target/reference location, row and column of the 7×7 calibrated DQ mask. `jump` stores counts removed and fixed-position flux after also excluding jump detections. Repeat [the stress tests](verify.py) alone with `python3 -c "import verify as v; v.subtraction_audit(*v.read())"`.
* [audit.json](audit.json) stores upstream hashes, mosaic diagnostics, optical splits, alternate reductions, all F200W outcomes and preliminary native scores. The optical visit deletions and F200W controls are checked as recorded summaries offline. Regenerating their pixel fits requires the archive.

## From public calibrated data

Start in a separate clean checkout to avoid reusing intermediate caches. Allow several GB of disk and memory. MAST must support HTTP byte ranges. The first command writes to `../../data/cache/`, including a separate replay directory. Neither command updates tracked evidence.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 build.py
python3 verify.py --archive ../../data/cache/replay
```

This checks all 316 original hashes of STIS files and NIRCam calibrated headers or science byte ranges, 40 additional DQ range hashes, three mosaic science hashes, all map arrays against the archived versions and the science assertions. A changed archive calibration can fail the comparison. Preserve the release distinction and inspect the changed inputs before interpreting any difference. For this study a separate rebuild starting with only the downloaded upstream files and ranges, without derived caches, passed on Windows.

1. [obtain.py](obtain.py) enumerates 160 public STIS `_sx2.fits` products. [stis.py](stis.py) registers and subtracts the visits, injects sources and ranks peaks. [positions.py](positions.py) defines the frozen optical search and its translations.
2. [webb.py](webb.py) uses MAST `mast:JWST/product/` identifiers, including the 9079 B1 short-wave exposures and observation 2 of 12578. It checks filenames, shapes and units. [differential.py](differential.py) fits native samples and [inject.py](inject.py) adds a measured field profile before reference subtraction. [f200.py](f200.py) handles 3925 A2 and 5557 B4 separately.
3. [build.py](build.py) reconstructs the compact maps, control experiments and input manifest. The offline path starts after this step. The mask audit reads one range per file covering the DQ header and first 106 detector rows. A changed extension layout fails header validation. Only flags for the target and opposite-reference patches are retained. The replay recomputes the three alternative reductions and all their injections. Astrometric inputs for the Hipparcos primary and Gaia DR3 references are embedded with their identifiers. MJD denotes observation time rounded to a day for the motion comparison. The per-image WCS uses the actual observation dates.

Data credit goes to the HST and JWST observing teams and [MAST at STScI](https://archive.stsci.edu/), operated by AURA for NASA, and to ESA Hipparcos and [Gaia/DPAC](https://www.cosmos.esa.int/web/gaia/credits) through CDS VizieR. The discovery and reference positions come from [Kalas et al.](https://doi.org/10.1126/science.adu6266).
