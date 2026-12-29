# Reproduce the DE CVn timing and sky tests

## Offline

Use Python 3.12 and an ordinary virtual environment. From the repository root, install dependencies once and then disconnect. The scripts locate the evidence relative to themselves. Neither the repository's other investigations nor any raw archive files are required.

```sh
python -m pip install numpy==2.5.5 scipy==1.18.1 pandas==3.1.2 astropy==8.0.3 matplotlib==3.11.2
python investigations/de-cvn/verify.py
python investigations/de-cvn/figure.py
git diff --check
```

Leave Python assertions enabled. For the fastest replay set `OPENBLAS_NUM_THREADS=1` and `OMP_NUM_THREADS=1` before starting Python. Allow several minutes for all optimizations. [verify.py](verify.py) hashes the five inputs and prints the calibrators, field controls, uncertainty tests, timing forecasts, orbital fits, whole-campaign deletions and example tracks. The last line begins with `PASS`. [figure.py](figure.py) redraws [orbit.png](orbit.png) directly from the inputs. Panel C sorts by residualized prediction into eight bins of 17 visits. Error bars are the larger of the nominal mean error and a day-clustered error with a finite-group correction. All fits use unbinned visits.

## Input ledger

- [literature.csv](literature.csv) contains 170 measurements transcribed from the following tables. The columns are source, BJD minus 2450000, error in days and eclipse number from Parsons. Use the authors’ barycentric times as published. Individual early clock conversions cannot be audited here.
- [transits.csv](transits.csv) and [comparison.csv.gz](comparison.csv.gz) retain visit ID, accepted CCD count, BJD(TDB) minus 2450000, scan angle in degrees, parallax factor, along-scan position and error in mas, Gaia processing subsets and nuisance columns. [contacts.csv.gz](contacts.csv.gz) contains Gaia G photometry for the separate possible-contact check.
- [windows.npz](windows.npz) stores each well-covered TESS window as four rows of cycle number, seconds from predicted midpoint, flux and error in electrons per second. Keys give target, sector and cadence in seconds. `_pdc` is PDCSAP and `_null` uses phase 0.25. The JSON string `manifest` gives all ten filenames, TICs, time spans, crowding, row counts and original FITS SHA-256 hashes. Read with `numpy.load(..., allow_pickle=False)`.

| Ground ledger | Source | Rows | Pass error cut |
|---|---|---:|---:|
| WHT | [Parsons et al., Table A1](https://arxiv.org/abs/1005.3958), WHT g′, add 2400000.5 to the MJD | 4 | 4 |
| A2-1, A2-2, A2-3 | Same work, Table A2, retaining its source codes | 22 | 9 |
| WASP | [Lohr et al., Table A.19](https://arxiv.org/abs/1405.6001), selected SuperWASP minima | 95 | 0 |
| Han | [Han et al., Table 1](https://arxiv.org/abs/1811.08625), barycentric column | 29 | 29 |
| Pulley | [Pulley et al., appendix](https://arxiv.org/abs/2206.06919), add 2400000 to the tabulated BJD | 17 | 17 |
| TUG | [Şimşir et al., Table 1](https://doi.org/10.55064/tjaa.1937418), DE CVn primaries | 3 | 3 |

[joint.py](joint.py) uses ≤0.0004 d, averages rows sharing source and cycle and takes the largest of 1 s, the smallest reported error and half their range. This leaves 58 epochs (166 with the weak rows). A shared 3 s covariance term applies within a source and Julian year. TESS uses its own sector errors. The three retrospective BAV times in `bav()` are outside the ledger and all fits.

## Numerical conventions

1. [sky.py](sky.py) and [tests_sky.py](tests_sky.py) use north/east tangent coordinates, degrees east of north for scan angle and Julian years from J2017.5. Omit Sky Mapper. Take the median of finite astrometric-field measurements with positive formal uncertainties and absolute position below 100,000 mas. Use 1.2533 times the larger of median error and 1.4826 MAD divided by √N. Add the larger of 0.1 mas and the robust post-fit scatter in quadrature. The AGIS variant replaces the position with the median of ≥3 AGIS-used CCDs, retaining the original visit-level uncertainty estimate. Day groups split at gaps above one day.
2. [eclipses.py](eclipses.py) takes quality-zero SPOC times in BJD(TDB) minus 2457000. We approximate the integration by averaging over TIMEDEL, without modeling individual rejected onboard reads. The [journal](JOURNAL.md) records coverage, flanks, fit bounds and the amendment at calibration. The sector comparison uses the mean cycle of accepted windows, one vote per eclipse. RMS across sectors is unweighted.
3. The historical fixed-wave curve adds 28.08 sin(2π × 0.3641393156 E / (365.25 × 11.22) + 135.55°) seconds to the polynomial. Converting the centered coefficients printed by the verifier back to days from E = 0 gives −0.000170600716 + 1.45701185 × 10⁻⁷ E − 1.71819754 × 10⁻¹¹ E². The error band uses the coefficient covariance scaled by max(1, χ²/dof), holding the sine fixed. For Han’s printed ephemeris, `extreme()` sums absolute first-order marginal terms before combining with TESS in quadrature. The missing covariance precludes a formal tail probability.
4. For the joint search, solve Kepler’s equation for eccentric anomaly u. Fit two linear delay coefficients on cos u − e and √(1 − e²) sin u. Rotate the same pair into the sky at the trial node and inclination. Use the no-companion fitted parallax for scale. Scan period, eccentricity, phase at J2017.5, node and cos i within ±0.999 by differential evolution. Three starts for the main results, two for sensitivity runs. The printed spread is the range of final costs. A separate rotation matrix and bracketed Kepler solver check the best joint predictions. These are numerical optima within tested bounds, with no guarantee of uniqueness. Forecast dates use the nearest cycle to each Julian year start.

## Optional archive audit

```sh
python -m pip install requests==2.34.2
python investigations/de-cvn/obtain.py
```

[obtain.py](obtain.py) requests public [ESA Gaia DR4](https://gea.esac.esa.int/archive/) data with `VALID_DATA=false`, then applies the explicit cuts above. It ranks comparison stars using position, magnitude and color in a 3° cone, independently of fit quality. It converts the astrometric TCB times with the barycentric correction and linear TCB to TDB relation. Epoch photometry already uses barycentric times. It obtains the SPOC series from [MAST](https://mast.stsci.edu/), checks identities, and compares the reconstructed inputs with the tracked data without overwriting them. The ignored cache is `data/cache/de-cvn/`. Use a fresh clone to force a fresh fetch. A reissued archive product can change the provenance check even if the eclipse times agree. The published timing transcription and literature search require manual review.

This work uses ESA Gaia data processed by [DPAC](https://www.cosmos.esa.int/web/gaia/dpac) and NASA TESS data processed by SPOC and distributed by MAST at STScI. Credit the original timing observers listed above.
