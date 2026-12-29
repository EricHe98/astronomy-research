# Reproduce HE 1349−2305

## Offline from a clean clone

From the repository root, use CPython 3.12 with these tested packages. Install once, then the checks need no network, credential, telescope software or data cache.

```sh
python3 -m pip install numpy==2.5.5 scipy==1.18.1 pandas==3.1.2 astropy==8.0.3 matplotlib==3.11.2 requests==2.34.2
cd investigations/he1349-precession
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 verify.py
python3 verify.py --extended --figure /tmp/he1349.png
```

The first command after setup measures all 39 spectra, recalibrates the extracted detector traces, reconstructs **both** frozen predictions, fits the competing periods, repeats the mask, year and aperture checks and compares the derived values with [evidence.json](evidence.json). The extended run adds the synthetic triplet and timing experiments and the 1,024 whole-year sign configurations. Both runs leave the reference files alone. Use a new output path with `--export` only to generate an independent extended result for comparison. Assertions are required.

IDs, counts and decisions must match exactly. Floating comparisons allow 10⁻⁹ relative and 10⁻⁶ absolute differences except the Hα control's nonlinear fit (0.0001 km/s absolute). The latter covers a Linux/Windows difference of 0.000057 km/s in a low-quality comparison spectrum. PNG compression may differ. Compare the pixels or the measurements, not the raw PNG hash.

## What is frozen

| Commit | Available at the time | Check |
|---|---|---|
| `3269cc2` | Literature and metadata | [Question, competing targets, roster and failure rules](JOURNAL.md) |
| `9524cad` | Historical spectra and published velocities | [459, 502, 464 and 495 day predictions](predictions.json) |
| `5b563d2` | Also March 2020 and 2022–24 | [Four-date forecasts before opening the 2025 programme](reserve.json) |

[Published velocities](published.csv) are the three line measurements and uncertainties from [Manser et al. 2021, Table 2](https://arxiv.org/pdf/2110.05533#page=6), in km/s. Dates are MJD as printed. These are data from the original authors. The earlier X-shooter re-extractions never replace or augment those numbers. All detector, extra mask and simulation comparisons after the second lock are retrospective.

[Line windows](lines.npz) store only the derived cutouts and aperture sums needed for the tests, with no pickled objects. Load with `bundle.read()` for tuples of metadata and arrays (topocentric air Å, flux and error in units of a local reference continuum, ESO quality values). The broader old and control windows support displaced-line tests. The bundle also holds five vectors per original exposure, restricted to detector rows 500–1549. Use `bundle.read_nods()` for a sky proxy and paired differences summed in apertures of 5, 7, 9 and 11 pixels. The full input frames are outside version control.

[Evidence](evidence.json) contains exposure IDs, programme codes, coordinates as separations from the fixed targets, UTC midpoints, barycentric corrections, source SHA-256 digests, line strengths, formal errors, signed velocities, alternatives and all rejections in `measurements`. The `nods` section gives each parent observation, detector-frame hash, sky calibration residual and all 96 aperture/line values, with missing velocities recorded as null. The raw digests refer to uncompressed FITS. `reserve` uses the original errors, while `mask_check.nod_floor` gives the retrospective envelope. Simulation labels encode harmonic count, scatter multiplier and scenario index. Each entry gives its actual input period and jitter.

## Rebuild from ESO

Use Linux with gzip supporting Unix-compress (.Z) input. Run this only to repeat the archive extraction, as it retrieves all released groups including the reserved data. Supply a new bundle path outside the repository.

```sh
python3 archive.py
python3 verify.py --archive /tmp/he1349-archive.npz --extended --figure /tmp/he1349-archive.png
```

The [ESO TAP](https://archive.eso.org/tap_obs/) query in [archive.py](archive.py) uses ±0.01° boxes around the two positions, spectral coverage and instrument, then validates a separation below 5″ and the release cutoff. It caches metadata by query and products by archive ID under the repository's ignored `data/cache/he1349/`. Use an empty cache for a fresh retrieval. The run checks ESO IDs, timestamps, wavelength units, monotonicity, frame, barycentric corrections when available and disjoint FORS2 parents. On a second full download, 16 products differed in one FITS `COMMENT processed by hotfly` card apiece. All 16 had a new timestamp and eight also switched between delivery versions 2.0 and 2.1. The archive check records both the original digest and the stamp. A second digest normalizes only those two known delivery versions and the timestamp on that card. Every other byte including the X-shooter reduction version must match, as must the full derived arrays. An updated product or changed archive roster requires inspection. Do not overwrite either lock.

[windows.py](windows.py) and [bundle.py](bundle.py) reduce the public spectra. [moments.py](moments.py) integrates the lines and propagates flux and continuum errors. [nods.py](nods.py) uses the two original VIS frames identified by each 2025 product. The sky anchors are from the ESO UVES [860L](https://www.eso.org/observing/dfo/quality/UVES/txt/sky/gident_860L.dat), [800U](https://www.eso.org/observing/dfo/quality/UVES/txt/sky/gident_800U.dat) and [860U](https://www.eso.org/observing/dfo/quality/UVES/txt/sky/gident_860U.dat) tables. [calibrate.py](calibrate.py), [forecast.py](forecast.py), [period.py](period.py), [checks.py](checks.py) and [simulate.py](simulate.py) implement the controls, predictive scoring and sensitivity tests. [figure.py](figure.py) reads the same derived arrays as verification. The [journal](JOURNAL.md) gives prior searches, source credit, field exclusions and the prospective test of the next release.

The verifier also checks velocities.csv (MJD, V50, original measurement error, group, symmetric measurement error in km/s). Add the separate annual and independent terms from forecast.kernel. The retrospective phase fits are in `period.drift`. Neither forecast lock is rewritten. To audit the three time laws from the 48-night table alone, run this in the study directory. Reconstruct the future joint covariance as the outer product of the marginal scale vector with itself times the correlation matrix element by element.

```py
import pandas as pd
from period import shape_rivals, predictive_test
a = pd.read_csv("velocities.csv")
a["sigma"] = a.symmetric_sigma
models = shape_rivals(a)
for law in ("period", "log_period", "frequency"):
    item = models[law]
    print(law, item["through_2024"]["prediction"], item["test_2025"])
    print(item["through_2025"]["prediction"], item["through_2025"]["sigma"])
# After release, in models["mjd"] order, with no missing nights
# predictive_test(item["through_2025"], five_V50_values, five_extraction_errors)
```

`test_2025` contains the joint χ² and twice negative log density without the shared constant. The exact values from unrounded velocities are in `mask_check.trend.symmetric.rivals`. The table rounds inputs to five decimals.
