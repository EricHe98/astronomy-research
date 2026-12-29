# Reproduce the WR 21a wave test

Run from the repository root in a fresh checkout. The offline commands read only the files under this study. Python 3.12, NumPy 2.5.5, SciPy 1.18.1 and Matplotlib 3.11.2 were used for Linux verification. The plot can differ across fonts or renderers.

```sh
cd investigations/wr21a-tides
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python3 verify.py
python3 verify.py --audit
python3 figure.py
git diff --check
```

The first pass checks the file digest, counts, Kepler benchmark, early eclipse fits, ten predictions, block tests, neighbors, timing and spatial summaries. It also replays the rotating missing-quarter test, separate eclipse alignments and fixed rival gains on external surveys. The audit adds shifted data plus injections, shape and phase controls, eclipse ephemerides, alternate clocks, frequency scans, physical scales and forecasts. The figure uses the same fits. Assertions require normal Python execution with optimization off.

## Data contract

[visits.csv](visits.csv) lists all 12 space photometry products used for training, testing and benchmarking. Counts are original rows, accepted rows and released bins. Detector positions x,y for the target and nx,ny for the 61″ neighbor are zero-based in the original cutout. Subtract (3,4) for the maps. The Kepler rows carry zeros. The default verifier jointly fits both positions at three assumed widths, without retrieving the full cutouts. Each science digest concatenates a shape string and contiguous little-endian float64 bytes per input array with standardized NaNs. The image inputs are TIME, TIMECORR, QUALITY and FLUX. Kepler inputs are TIME, PDCSAP_FLUX and SAP_QUALITY. Generated TESSCut ZIP headers are immaterial.

[light.npz](light.npz) is derived photometry. Open with NumPy and `allow_pickle=False`. Each time series has one column per observation.

| Keys | Rows or planes |
|---|---|
| K8 to K11 | Days since BJD TDB 2455668.7898 and median-normalized Kepler PDCSAP flux in parts per thousand (ppt). |
| S9, S10, S36, S37, S63, S64, S90, S99 | BJD TDB minus 2457000, Gaussian target, four-pixel target and bright-star fluxes in ppt, median sky in electrons/s, three sky basis vectors. |
| D plus sector number | 8×9 pixel eclipse and signed-wave maps in electrons/s for cutout rows 4–11 and columns 3–11. The first subtracts mean light within 0.13 d of eclipse from the 0.45–0.78 d flanks. The second fits the early 27-wave direction outside the eclipse mask with local quadratic trends. |
| g, V, field_V | ASAS-SN BJD minus 2457000 as delivered, flux in ppt, integer camera within band. Each datum averages quality-zero exposures per camera and integer BJD. |
| G, BP, RP and numeric string keys | Gaia BJD TDB minus 2457000, flux in ppt from median-centered magnitude, zero camera code. Numeric keys are G controls. |
| stars, catalog | Integer Gaia DR4 source IDs, starting with WR 21a. Matching catalog rows give tangent-plane separation in arcsec, mean G and mean RP in magnitudes. |

## Optional public archive replay

Install Astropy 8.0.3, pandas 3.1.2 and requests 2.34.2 as well. `python3 obtain.py` reads or downloads inputs under the ignored repository `data/cache/` and compares the reconstructed numerical arrays and hashes against Git. Only `--write` replaces the compact data. Regenerating the NPZ can change its container hash. Review differences before changing the verifier. The offline check cannot independently redo detector photometry or inspect original quality flags.

* [MAST TESSCut](https://mast.stsci.edu/tesscut/) 15×15 FFIs at 156.485427°, −57.812089°. Require quality zero and finite times, corrections and all 225 pixels. Remove the cutout time correction and recompute along the target direction using Earth’s barycentric position. The spacecraft displacement contributes at most about 1.3 seconds. Average by cadence index within 30-minute bins, using the available exposures. A full 30 min integrates the 28 h sine to >99.9% of its instantaneous amplitude. For sky subtraction use the median of the 50 lowest time-median pixels. The comparison is centered on the brightest pixel 2–4.5 pixels away. [Kepler](https://archive.stsci.edu/missions-and-data/kepler) long cadence KIC 8164262 Q8–11 also requires quality zero. These NASA mission data are archived at STScI.
* [Gaia Archive](https://gea.esac.esa.int/archive/) DR4 epoch photometry, VALID_DATA=true. Convert band observation times from TCB with origin JD 2455197.5 to TDB. Keep finite epoch times and magnitudes. The ADQL in [obtain.py](obtain.py) selects G < 18 within 0.045°, then keeps separation <42″ or RP < 13. Credit ESA/Gaia and the [Gaia Data Processing and Analysis Consortium](https://www.cosmos.esa.int/web/gaia/dpac/consortium).
* [ASAS-SN Sky Patrol V3](https://asassn-v3.ifa.hawaii.edu/docs/citation.html) 105595722 and 105595686. Release 85548276addd484b, serve_id 59a069d24cd114b7 plus the live layer 0c7645fee0573aa2. The frozen endpoint has 6,004 rows per star. The default export adds 87 updates, with 35 additional usable target g exposures. Cut at BJD 2461402.6 and assert 6,091 rows to catch changes. The server can revise past reductions. No heliocentric correction is applied a second time. During this optional raw replay, `nightly` also prints and verifies the signed amplitudes using individual exposures before camera-day averaging. Credit Shappee et al. (Sky Patrol V3, in preparation), [Kochanek et al. 2017](https://doi.org/10.1088/1538-3873/aa80d9) and [Shappee et al. 2014](https://doi.org/10.1088/0004-637X/788/1/48).
