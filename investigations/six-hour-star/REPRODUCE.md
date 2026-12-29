# Replay the HD 5980 eclipse test

## From the repository root, without archive access

Use Python 3.12 with NumPy, SciPy, Astropy and Matplotlib. The analysis environment used NumPy 2.5.5, SciPy 1.18.1, Astropy 8.0.3 and Matplotlib 3.11.2. Install the packages before going offline. One BLAS thread is sufficient. Leave assertions enabled.

```sh
python investigations/six-hour-star/verify.py
python investigations/six-hour-star/figure.py
```

The first command checks the snapshot hash, recovers the benchmark delay orbit, searches early TESS data, remeasures [every eclipse](events.csv), evaluates the reserve rules, reruns adversarial and timing controls and projects both ground reductions and Gaia. Expected end message is “Verified 17 HD 5980 eclipses. The 2025 amplitudes pass. Timing alone leaves the source open.” The second command redraws [the figure](eclipses.png) from the same evidence. Font rendering can differ. Neither command needs an archive cache. Only the optional `verify.py --write-events` replaces the event table.

### What is in the replay

[photometry.npz](photometry.npz) contains numeric arrays loadable with `numpy.load(..., allow_pickle=False)`. SHA-256 is `4fbf478adb3de63014455c9f3984312f789506f629f425604290b238aa64d9f7`. No raw image cubes are required for the fits.

| Array | Columns or dimensions |
|---|---|
| tess | BJD TDB − 2457000, sector, sky-subtracted electron/s in radii 1.05, 1.8 and 2.5 pixels, before the five-point jump cut |
| maps, centers | Seven 13 × 13 eclipse difference and wave projection image pairs, sector and zero-based target x, y |
| sub_ref, lean | Survey BJD − 2457000, g flux and quoted error in mJy, camera index, reference index or detection flag. Errors in the fit are empirical. |
| gaia | BJD TDB − 2457000, transit G flux in electron/s |
| blind, delays, injected | Benchmark frequency and count, segment measurements from [timing.py](timing.py), recovery coefficients for the three artificial clocks. Repeating the benchmark frequency extraction and artificial clock generation requires the SPOC files. |

[model.py](model.py) defines the orbital ephemeris, outside masks, fits and signed delay tests. [physics.py](physics.py) contains the retrospective disk, leakage, alternative-clock and sensitivity calculations. [ground.py](ground.py) implements the independent projection. The [journal](JOURNAL.md) distinguishes decisions made at each stage. The final replay includes all seasons and is no longer blind.

In the event CSV, secondary = 1 means A behind B. BTJD_center is the fixed window center, not a newly fit minimum. The three eps columns give the central brightness loss, outside flux and outside fundamental semi-amplitude in electron/s. Ratio is the modulus of the complex fundamental divided by the outside reference. The next two columns are the real and imaginary parts of that quotient. Wave phase at center is in cycles. The h2 columns repeat the modulus and real projection at twice the frequency. Lag is the principal phase angle converted to seconds, positive for a delay. Before and after repeat the fit in adjacent windows. NaN marks failed coverage. The two failed central windows are reported by the verifier.

## From public products, online

Also install pandas and requests (tested with 3.1.2 and 2.34.2). Run `python investigations/six-hour-star/obtain.py`. Raw files and a rebuilt snapshot go only to `data/cache/six-hour-star/`. Each rebuilt array is compared with the tracked snapshot (absolute tolerance 2 × 10⁻⁷ and relative 2 × 10⁻⁸). The script prints digests over extracted TESS science arrays in little-endian double precision, independent of FITS packaging. Updated pipeline products, revised archive quality flags or an altered ground reference can change these comparisons. Preserve discrepancies rather than replacing the reference silently.

* **NASA TESS at MAST.** [TESSCut](https://mast.stsci.edu/tesscut/) 13 × 13 full-frame cutouts at 14.86076618°, −72.16497982°, sectors 1, 2, 28, 67, 68, 94, 95, 96. Require quality zero, all finite pixels and usable central illumination. Subtract the cadence median over pixels farther than three pixels in the faintest 40% of the median image. The broad 55–145% aperture flux guard removes no additional rows. Sampling is 30 min in S1, 10 min in S28 and 200 s thereafter. Each in/out ratio compares the same integration time. The analysis models samples at mid-exposure. It does not infer an intrinsic amplitude corrected for finite integration. Undo TIMECORR, then project the geocentric light time onto the target in TDB. This changes the CCD correction by up to about 55 s. Approximating the spacecraft by Earth leaves order 1–2 s uncertainty. Published HJD orbit epochs enter as numerical Julian dates. Their time-standard differences are negligible for the day-scale orbital templates, which predict delays of minutes. [obtain.py](obtain.py) enumerates the 12 exact SPOC filenames for TIC 160582982, sectors 14–20 and 22–26.
* **ASAS-SN** ([Shappee et al.](https://doi.org/10.1088/0004-637X/788/1/48), [Kochanek et al.](https://doi.org/10.1088/1538-3873/aa80d9)). [Sky Patrol v3](https://asassn-v3.ifa.hawaii.edu/) star 93478583, default aperture. Use the delivered barycentric dates. Keep good images with native quality zero through BJD 2461400.614526 for subtracted-plus-reference g, and quality zero through 2461362.480364 for the conventional g reduction. The two products have different endpoints and masks.
* **ESA Gaia/DPAC.** [Gaia Archive](https://gea.esac.esa.int/archive/) DR4 epoch photometry for source 4690516883290136832 with VALID_DATA=false. Verify unique transit identifiers and convert G times from TCB using reference JD 2455197.5. This inclusive extract is used only for the adjacent-pair check.
