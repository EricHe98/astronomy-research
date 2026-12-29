# Reproducing the E0102 measurement

Run from `investigations/e0102/` with Python 3.12. The offline test needs no archive connection, image cache or credentials. The Linux reference used Python 3.12.14 and these versions.

```sh
python3 -m pip install numpy==2.5.5 scipy==1.18.1 pandas==3.1.2 astropy==8.0.3 matplotlib==3.11.2 requests==2.34.2
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
python3 verify.py
python3 figure.py
git diff --check
```

Expect 129 trial locations, 127 predictions, 124 later matches, rates 0.3385 / 0.3256 / 0.3298 per thousand years, and a regenerated `shell.png`. The ledger tolerance is 0.0001 in each column's units except for the separately selected 2014 sensitivity velocities (0.001 mas/yr, following a 0.00066 platform difference in one early comparison). All statuses must agree. Figure pixels depend on the rendering environment. Verification reselects all 129 primary locations from the registered 2003 line and continuum fields, measures translations anew on three registered ACS images, compares the output to the ledger, checks the two forecast outcomes, tries alternative windows and centres, and fits the example from Banovetz Fig. 2. It also recomputes the independent-camera and split-image rates from archived translations. The `Global dilation` rows independently compare the image patterns at each scale. The numbers after each label give pixel and sector counts, best rate, the minimum and maximum after deleting a sector, correlations at 0, 0.33, 1/1948 yr and 1/1738 yr, then the counts of sectors favoring 0.33 over the last two. The field registration, independent 2014 selection and original injection runs still require archive access.

## Data dictionary

* `fields.npz` contains the registered 925 × 925 central samples of the 2003, 2013 and 2025 F475W fields as first, middle and last and 2003 F550M as continuum. Pixel (462,462) is the Banovetz centre. Increasing column runs west, increasing row north, 0.05″ per pixel. Integer codes store round(scale × asinh(rate / 0.03)) for electron/s, −32768 for missing. Scale is 300 except for `first`, now 900 to distinguish adjacent pixels at one faint maximum. `verify.maps(selection=True)` decodes at full precision for reselection. Rounding the valid first codes divided by three reproduces the previous 300-scale motion and figure inputs exactly. Full precision gives 0.329752 for 2003–25 versus 0.329750 from these maps.
* `positions.csv` stores zero-based locations in row order within each sample, with x,y in pixels relative to that centre. The 129 peak rows are primary. The 39 figure locations are rough readings of the published map and the 182 line locations are a separate selection on the 2014 map. Continuum and wide are F550M maxima in 13 × 13 and 27 × 27 boxes. Early, last and full are 2003–13, 2013–25 and 2003–25. u,v are west and north mas/yr and rho is interpolated normalized correlation. Empty values are unavailable or unused. Rejected rows keep their unconstrained estimates.
* `checks.csv.gz` uses the same coordinates and zero-based IDs per test. dx,dy are shifts in pixels, s0,s1 are patch contrasts, cov is common finite fraction and check_mas is the stellar alignment residual. Tags ending in 0 or 1 after an epoch pair use alternating exposures, 2 all. Narrow is 1995–2014 F502N. Star13 and star25 are against 2003.
* `calibration.csv` has four realizations per imposed rate, including accepted counts, recovered rate, sector difference, number missing by >25 mas and median vector error. `archive.csv` gives the six combined products, UTC start MJD, total seconds, zero-based cutout starts, registration coefficients and SHA-256 of the serialized SCI header followed by SCI and WHT cutouts in big-endian float32 row order. Two additional fields.npz arrays, outer13 and outer25, record the x,y positions and residuals in pixels of accepted training stars outside 22″. They support the retrospective affine sensitivity. The affine correction is in grid pixels with slopes per 635 pixels. See `register.warp` for direction.
* Elapsed years use nominal visit times (MJD 49902.3, 52927.89, 56392.06, 56790.1, 60914.90) and 365.25 days/yr. Sub-visit timing has negligible effect here. A rate of 1 per thousand years predicts 1 mas/yr at 1″. A mas/yr at 62 kpc gives 4.74047 × 62 km/s.

## Public image rebuild

Use a disposable clone with an empty `data/cache/`. These commands download FITS byte ranges, cache them locally and **replace** the evidence files. Check the product digests against the reference before interpreting changes. STScI can reprocess products in place.

```sh
python3 obtain.py 03 13 cont 14a 14b 25
python3 register.py 03 13 cont 14a 14b 25
python3 verify.py --continuum
python3 pc.py
python3 single.py 03 13 25
python3 calibrate.py
python3 verify.py --export
python3 verify.py
python3 figure.py
```

**F550M revision.** The frozen archive.csv preserves the original 12 May 2026 reduction. The 18 December STScI reduction of j8r802020_drc has SHA-256 50eea290a6de4fb13ed4c780c375bd6c6fb6e66fbb7fed60af4a8317c64b92f0 for the same region. Astrometric header terms and pixels changed. Registered values differed by at most 2.3 × 10⁻⁵ electron/s and both peak selections were identical. The optional --continuum check accepts these two fingerprints only and verifies all 129 original positions before export. Use a disposable copy for the full rebuild.

For a calibration-only run, omit 25 in the first two commands and run `python3 reserve.py`. The optional `--late` switch uses 25 when present. This prints forecasts on the unquantized images. The published figure and scores use the portable maps.

| NASA/ESA HST program | Images used |
|---|---|
| 6052 | 4 July 1995 WFPC2 PC, u2qr0101t through u2qr0107t, two F547M and five F502N |
| 12001 | 15 October 2003 ACS, four F475W and the F550M continuum product |
| 12858 | 10 April 2013 ACS, four F475W |
| 13378 | 13 May 2014 WFC3, F502N stacks of 1,653 and 1,100 s |
| 17917 | 27 August 2025 ACS, three F475W at 750 s |

[MAST](https://mast.stsci.edu/portal/Mashup/Clients/Mast/Portal.html) is the archive. [STScI public cloud](https://registry.opendata.aws/hst/) is the file source. Coadds use positive weight, local stellar centroids and a clipped affine alignment on two thirds of reference indices. The WFPC2 check derives its field transform from continuum stars and permits an F502N offset. The ACS split check in `single.py` lists all 11 FLC IDs, uses the SIP distortion and a new fit per chip without the detector lookup tables, masks nonzero quality flags, then fills small holes to 2.05 pixels only for this sensitivity. It is not a substitute for the primary pipeline coadds.

The `published()` coordinates in `calibrate.py` are manual readings from [Banovetz et al. Fig. 3](https://arxiv.org/pdf/2101.05288#page=4) with ten reference stars. Their plotting uncertainty is separate from measurement error. They do not enter the primary selection.
