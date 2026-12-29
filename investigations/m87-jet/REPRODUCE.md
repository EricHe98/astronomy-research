# Reproduce the M87 jet comparison

Run in `investigations/m87-jet/`. Offline replay uses Python 3.12, NumPy, SciPy and Matplotlib (tested with 2.5.5, 1.18.1 and 3.11.2 respectively). No network, archive cache, pandas or astronomy package is required for the measurements below.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python3 verify.py
python3 verify.py --audit
python3 verify.py --export /tmp/m87-shifts.csv
python3 figure.py
git diff --check
```

The first command after setup re-solves the affine ties, checks rejection counts and headline values, reruns the external forecasts and tests the stationary alternatives. The audit adds 1,728 free fits on altered 2016 images (48 trials × three offsets × 12 regions), 384 additional stationary D West fits (eight independent random streams on the same 2016 view), all stress terms, subregion results, forecast scores and peak coordinates. The export gives 280 region comparisons with the reference, visit ID, unconstrained best shifts within the search bounds, variance losses, centroid and peak differences and fixed-rate scores in the order shown. Blank peaks have no local maximum at the brightest sampled point. Read the ±250 mas search boundary as censoring. The figure reads the same arrays. No reference data are overwritten by verification.

## Archive path

[visits.csv](visits.csv) locks product URIs, camera, band, MAST start MJD, listed exposure seconds (row 32 corrected to the FITS header EXPTIME of 1,770 s, not the catalog total of 2,124 s) and SHA-256 of the native rectangular SCI cutout (big-endian float32 in row order). Query `Mast.Caom.Cone` via [MAST](https://mast.stsci.edu/) within 0.012° of 187.705930°, +12.39112°. Keep public level-3 images. For Hubble take per-visit HAP filter mosaics, excluding skycells and polarizers. Use the programs in the [journal](JOURNAL.md), sorted by start time per band. For the dense 10543 and 14618 seasons choose indices nearest 0, ¼, ½, ¾ and 1 times the last zero-based index. For 17919 take the deeper F606W product. For Webb use the indicated four short-wavelength NIRCam level-3 images. The manifest, not a changing archive query, sets exact membership.

- 0–8 are training. 9–14 are the reserve. 15–31 are the second color, including the nearest-date replacement 31 and retrospective recovery 30. Visit 32 checks ACS independently of the WFC3 endpoints. 33–40 cover 2007–08, 41–56 ultraviolet, and 57–60 Webb.
- Failed field ties are 10, 14, 16, 39, 52 and 56. Do not interpret them as missing jet features. Visits 9 and 22 omit I because their chip gaps intrude on the wider measurement or background region. The 2016–17 F606W reference therefore omits I for the affected visit. Each stack uses its program median MJD and the pixel median, not a time-weighted combination of different instruments.
- The stack keys are 95 (1995), 06i (2005–06 F814W), 06v (2005–06 F606W), 16a and 16w (ACS and WFC3 F814W), 17v (2016–17 F606W), 12u and 17u (ultraviolet). A year gets one vote in the multi-year forecast score. Adjacent visits share calibration and are not independent trials.

With network access and Astropy and requests installed, `python3 obtain.py` reads archive headers and only the required SCI rows when possible, checks returned offsets and all 61 science digests, and writes `../../data/cache/rebuilt.npz`. It leaves tracked data intact. The first download requires several GB. If a digest changes, compare archive processing versions before replacing evidence. To rerun the offline commands on a new reduction, use a disposable clone and copy that rebuilt file over `jet.npz` in it.

## What is preserved

`jet.npz` contains measured compact-source catalogues (`c`, x, y, detection contrast and width), affine coefficients (`a`), nucleus offsets (`n`) and registered galaxy-subtracted cutouts (`s` times scale `q`) keyed by ledger ID. Failed ties have catalogue entries alone. Cutouts are sampled at 25 mas. The independent follow-ups store only the D region. The `native` arrays for 40, 32, 29, 13 and 57–60 retain the 25 mas samples in `align.PATCH` (row-major) before off-jet alignment and galaxy subtraction. These are resampled mosaics, not individual detector exposures. `rivals.direct` measures their peaks and derives new field transformations to 2008. `rivals.alternatives` tests three equally weighted Webb visits, with F150W separately, using only pre-Webb Hubble shapes. It prints percent losses in the order static, two speeds, then three alternative locations for a previously dark site. Quantization steps stay below 0.06% of the smoothed D West peak. The offline analysis rechecks the transform but starts the image analysis after registration. Pixel extraction, field detection, background fitting and resampling require the archive.

`align.py` uses mutual nearest matches within 155 mas, iteratively rejects training outliers down to 20 mas, and keeps the third selected by sorted position out of the fit. The robust scatter is 1.4826 times the median absolute deviation. The background is quadratic across the jet, fitted at transverse distances 0.88–1.95″. `profiles.py` smooths to a nominal Gaussian sigma of 65 mas (sensitivity 80), with nominal input sigmas 50, 43, 36 and 20 mas for WFPC2, ACS, WFC3 and NIRCam. These are approximations. Smoothing and interpolation correlate pixels. Scores are normalized squared residuals without pixel-count significance.

Data credit goes to the NASA/ESA Hubble and NASA/ESA/CSA Webb programs in the manifest and to STScI/MAST. The investigators’ earlier measurements retain their original attribution.
