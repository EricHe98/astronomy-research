# Replaying PDS 70 from the detector cutouts

The [design](https://github.com/EricHe98/astronomy-research/commit/7fbb24438ca6ebc86c494d1f70b6af33c0289b6a), [calibration lock](https://github.com/EricHe98/astronomy-research/commit/2824fe9980403b0d65992d2ce2a61873ebac3404) and [March forecast](https://github.com/EricHe98/astronomy-research/commit/eb23daee45d719100dacaa1a2fa58d7f51b62a17) preceded their respective tests. Paths in those snapshots start with `investigations/`. The final version consolidates the scripts and includes the failed March check and retrospective alternatives.

## Offline

From a fresh checkout, with Python 3.12, NumPy 2.5.5, SciPy 1.18.1 and Matplotlib 3.11.2 available, run without an archive cache.

```sh
cd negative-results/pds70-halpha
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
python3 verify.py
python3 verify.py --full
python3 figure.py
git diff --check
```

The short replay refits the three cumulative data sets and per-orientation fluxes from the detector cutouts. It checks the disjoint April and May roll ranges against exposure dates and repeats the retrospective median-background subtraction using the same three-epoch fit. It repeats the moving-versus-stationary sky test and its injections. It recomputes the error budget using the stored angular trials, checks the peaks, injections, rivals and forecast, and compares the fits with the saved arrays. The full replay regenerates all arrays, including every search cell, injected response, roll split and alternative model, then compares with absolute tolerance 10⁻⁷ and relative tolerance 2 × 10⁻⁷. Allow several minutes and about 2 GB of RAM. No file is replaced by either check. The detector mask audit checks 1,365 pixel samples within 1.5 native pixels of c in February. The figure command redraws `planets.png`. For an intentional rebuild only, `python3 verify.py --write` replaces `evidence.npz` after the numerical checks.

## Data and methods

* [ledger.csv](ledger.csv) has one row per FLC file, SHA-256 of the archive response, association, program group, EXPSTART (MJD UTC), exposure duration in seconds, PA_V3 in degrees, PHOTFLAM, sky electrons per pixel, zero-based detector center, total rate inside 30 pixels, saturation count and inclusion. All 666 rows align with [stamps.npz](stamps.npz). The 72 rejected rows remain for auditing. The archive files are not in Git.
* `stamps.npz` contains only 23 × 23 sky-subtracted detector crops in electrons/s (`rate`), their pipeline uncertainties (`err`), quality arrays (`dq`), SCI header CD matrices (`cd`, mas per pixel) and fractional center offsets (`xy`, pixels). Sky is the median of good pixels beyond radius 48 in a central 129 × 129 box. A Gaussian-weighted moment locates the star. The first exposure of each era checked against the full distortion solution agrees within 0.02 mas per pixel at the center.
* `native.py` uses unresampled pixels and the inverse of the SCI header CD matrix. The extractor multiplies degrees per pixel by 3,600,000. The full distortion check was a separate comparison. It rejects flagged annular pixels, starts with rates above −4 e⁻/s and below 100 e⁻/s multiplied by the stellar scale, and updates a 6σ rejection twice. Variance combines a per-image background and read estimate (floor 15 electrons²), model counting noise and 3.5% of the model in quadrature. A separate robust core fit allows DQ 16. The [UVIS2 aperture file](https://www.stsci.edu/files/live/sites/www/files/home/hst/instrumentation/wfc3/data-analysis/photometric-calibration/uvis-encircled-energy/_documents/wfc3uvis2_aper_007_syn.csv) gives the 0.8894 energy used at 0.32″. PHOTFLAM × 17.65 Å gives about 3.04 flux units per electron/s, close to the locked 7.3/2.41.
* In [evidence.npz](evidence.npz) suffixes 2, 3 and 4 identify cumulative fits through 2024, February and March. Columns alternate b, c in chronological order. `budget` rows are rate, total error, formal error, visit, roll, day and angular scatter, all in electrons/s. `roll1..4` list rounded angle, frame count, b and c rates, then formal errors. The plotted fluxes take the first four columns from fit 2 and the newest pair from each subsequent fit.
* `corr` is indexed by epoch, radius and position angle, with east/north offsets in `xy`. Subtract each circle’s median and divide by its standard deviation. `trial` is indexed by rotation (0–350° every 10°), planet column and statistic (rate, distance from closest real planet in mas, five injected responses). `response` is the separate noisy +70° rerun. `predict` and `map` identify the number of training epochs and the withheld month. `solo` and `split` are February alone and its two disjoint roll groups. Each of these single-epoch amplitude arrays records rate, planet distance and three injection responses at relative widths 0.9, 1 and 1.1.
* `track` rows start with angle and closest planet distance, followed by three blocks (observed, moving implant, stationary implant). Each block records gain and three chronological rates first for the moving model, then the fixed sky knot. Subtract column 6 from 2 for observed motion preference, 14 from 10 for a moving injection, and 22 from 18 for a stationary injection (zero-based). Use column 1 > 80 mas for controls. `track_grid` starts with extra Gaussian width in pixels, east/north translation in mas, followed by the observed eight-value block and the two gains with the 2020 c rate set to zero.
* `rivals` indexes rotation, model, trial position and result. Models are sky, detector and stellar-scaled detector, first compact then blurred. Results are east and north displacement, amplitude and nonnegative gain. `shape` arrays contain distance, two amplitudes, two gains, two jointly fitted coefficients and five injected gain differences at each rotation. All gains use the same stellar nuisance projection as the planet measurements.

## Optional retrieval

To compare the archived images with every detector cutout without changing the references, also install Astropy and Requests. This fetches 39 associations and 666 calibrated exposures from [MAST](https://mast.stsci.edu/), about 2 GB. The cache is outside the tracked project. The association lists in `obtain.py` specify [15830](https://www.stsci.edu/hst-program-info/download/hst/pdf/15830/), [17427](https://www.stsci.edu/hst-program-info/download/hst/pdf/17427/) and [17768](https://www.stsci.edu/hst-program-info/download/hst/pdf/17768/).

```sh
python3 obtain.py early reference feb march
python3 extract.py --check
python3 verify.py --full
```

The check reads the local associations, compares all 666 product hashes, verifies the ledger metadata and recomputes all five detector arrays for each image. If MAST recalibrates a file, review that change first. Only for an intentional rebuild in a disposable checkout, running `python3 extract.py` without `--check` replaces the ledger and stamps. All times are exposure starts. There is no combination of the four epochs into a single brightness estimate.
