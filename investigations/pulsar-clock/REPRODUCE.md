# Replay J1912−4410

Use Python 3.12 from the repository root. The default calculation needs NumPy and SciPy only. From a clean Linux checkout the commands below reproduce the table and the figure without archive calls. Installing missing packages is separate from replay.

```sh
cd investigations/pulsar-clock
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
# Tested with Python 3.12.14
python3 -m pip install numpy==2.5.5 scipy==1.18.1 matplotlib==3.11.2 astropy==8.0.3
python3 verify.py
out=$(mktemp -d)
python3 verify.py --details --blind --table "$out/ledger.csv" --figure "$out/pulsar-clock.png"
cmp ledger.csv "$out/ledger.csv"
```

The optional period-blind AR Sco scans require Astropy and take several minutes. The plot requires Matplotlib. Run the verifier normally with Python assertions enabled. It compares every ledger entry and refuses to replace an existing export. Line endings can differ in a Windows checkout. Compare decoded pixels when fonts and plotting versions match. PNG metadata may differ.

The default run also prints the free daily phase test, window sensitivity, S104 relative harmonic phase and sampling-mirror scores, and separate ground comparisons against 2023 and 2026. In [measure.py](measure.py), `delay_limit` and `echo_challenge` test the S94 geometric-delay model with three-day groups and integrated orbital templates. `cadence_test` scans ±0.12 cycle/day in steps of 0.001 for the S104 harmonic and reflection. For phase transfer retain overlapping 120 s and 200 s exposures, use the same time origin in both fits and fit one real scale from the other four complex amplitudes. Re-estimate that scale together with the waves on deleting each three-day group. These retrospective checks leave the original ledger unchanged.

## Inputs and computation

* `gaia.npz` holds DR4 source and transit IDs, per-CCD flags, times and fluxes after validity screening, including incomplete visits. `timing.py` inverts the quadratic analytically, fits each forecast, rotates phase by visit or observing group and injects pulses. `verify.py --blind` repeats the 3–12 and 100–1,600 cycles/day AR Sco scans. The second fast scan divides out a separate mean for every transit. The optional run also repeats the initial S104 frequency search. No benchmark pulse period goes into either scan.
* `tess.npz` holds accepted times, flux series, product lengths, cadences (TIMEDEL approximates exposure duration) and SHA-256 digests of the science arrays, including all cadences before cuts. For the three recent sectors the file also stores aperture alternatives, predicted pixel positions and daily XᵀX and XᵀY blocks for spatial replay. The raw cubes stay out of Git. `sectors.py` performs extraction and finite-integration regression. `measure.py` handles time blocks, aliases, leakage, maps, ground contrasts and annual measurements.
* `ground.npz` holds ASAS-SN time, signed flux, uncertainty, quality, band and camera/field for the target, a field control and a second reduction. Each product has its own source-file digest. `curve` is aperture photometry, `sub` is signed image subtraction from overlapping exposures. The latter tests reduction sensitivity. In the ledger beat_alt_reduction gives the alternate beat estimate. The four simultaneous frequencies are spin, beat, spin−2 orbit and spin+orbit. Twice the beat comes from a separate five-frequency fit with day deletions. Mean g columns use signed annual fluxes, and phases give maxima in cycles modulo one. A phase at tiny amplitude has no useful interpretation. Day jackknife errors in window rows and the larger of day and fortnight errors for annual rows are statistical. The ratio scale and the annual figure include the sensitivities described in the report.
* `chart.py` uses the same arrays and fits as the verifier. Panel B removes the jointly fitted nuisance terms in the ground data, bins by predicted phase with inverse-variance weights and refits on each day deletion. Panel B reports N times fractional residual reduction, profiling the mirror within ±0.1 cycle/day. The ground points retain exposure attenuation. The ledger's amplitudes account for it.

## Optional archive reconstruction

With `pandas==3.1.2` and `requests==2.34.2` in addition to the above, run from the study directory in a new temporary output directory.

```sh
src="$PWD"
fresh=$(mktemp -d)
(cd "$fresh" && python3 "$src/obtain.py" --archive-copy)
```

The fetcher uses the ignored repository `data/cache/pulsar-clock/` beside the code tree. Use a separate clone to force new archive requests. It produces fresh arrays in the temporary directory. To audit a specific later download, compare sorted IDs and time series, each sector's `m`/field digest and the ASAS-SN time coverage. The sky patrol adds rows and can reprocess old measurements. A later release is a new test. The offline snapshot is the reproducible 27 December 2026 analysis. New archive inputs do not replace the reference data automatically.

1. [ESA Gaia Archive](https://gea.esac.esa.int/) DataLink `EPOCH_PHOTOMETRY_CCD`, release Gaia DR4, `VALID_DATA=false`. See `controls()` for the exact ADQL. Retain AF flags 0 or 128 with finite flux, positive finite error and valid date. Epochs are days from JD 2455197.5 TCB, converted to TDB. At least five surviving reads make one visit. Each AF reading samples about 4.42 s. Times throughout are barycentric MJD, with TDB assumed for the barycentric Hodge reference.
2. [MAST TESSCut](https://mast.stsci.edu/tesscut/) 11 × 11 at 288.05705337°, −44.17924363°. Require quality zero and finite frame and timing data. Undo TIMECORR and apply an Earth-centre barycentric correction at the target, allowing ~1.3 s for the neglected spacecraft displacement. Subtract median sky outside 3.5 pixels. Fit a fixed Gaussian of σ = 0.7 pixel and check a circular 1.4-pixel aperture. For S104 use the [SPOC product](https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/tess2026137223500-s0104-0000000061510984-0306-s_lc.fits) SAP at the supplied target BJD. The FFI and PDC series share photons. Mask deviations beyond eight robust scales after removing six-hour means. No primary series loses rows at this last step. `digest()` hashes canonical float64 values and shapes, not changing FITS packaging.
3. [ASAS-SN Sky Patrol V3](https://asassn-v3.ifa.hawaii.edu/docs/data-stars.html) 158208631 and comparison 158208632. Use BJD TDB minus 2400000.5, nominal 90 s boxcars, positive errors, quality zero, no detection threshold. Study products were 6,065, 6,125 and 5,455 distinct dates respectively for target, neighbour and target subtraction. An earlier cone summary gave 5,065 g rows. The actual target export contains 5,070 g and 995 V, with 3,371 g and 588 V surviving. Require 30 retained rows per annual band, omitting only 2017 g (25). Daily blocks use integer MJD. The subtracted flux check uses native quality zero. Absolute offsets vary by field/camera.

## Credit

Gaia data from ESA and DPAC. TESS data from NASA via MAST, processed by the TESS Science Processing Operations Center. ASAS-SN Sky Patrol V3, Shappee et al. (in preparation), [Kochanek et al. 2017](https://doi.org/10.1088/1538-3873/aa80d9) and [Shappee et al. 2014](https://doi.org/10.1088/0004-637X/788/1/48). Releases 85548276addd484b (serve 59a069d24cd114b7) and 545c5a6c6a4598b7 (subtraction, serve 323dcb2d955c0a18). ASAS-SN is supported by the Gordon and Betty Moore Foundation through grants GBMF5490 and GBMF10501, by the Alfred P. Sloan Foundation through grants G-2021-14192 and G-2026-79678, and by the U.S. National Science Foundation through grant AST-2407205.
