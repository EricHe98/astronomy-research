# Replay FN Velorum

## Offline from a fresh clone

Python 3.12 with NumPy, SciPy and Matplotlib. The numerical check itself uses only NumPy and SciPy. No network, archive cache or catalogue credentials.

```sh
cd investigations/cepheid-scale
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 verify.py
python3 verify.py --details --figure /tmp/fnvel.png --table /tmp/fnvel.csv
diff --strip-trailing-cr controls.csv /tmp/fnvel.csv
```

Expected ending includes **PASS** for the numerical checks and **FAILED** for the original scientific control gate. The verifier tests synthetic orbits with both poles, three independent benchmarks, all control gains and injections, the grouped errors, both temperature choices, the future RV extrema and both ESO checks. The figure is regenerated from the packet. Rasterization and font differences can change its encoding. The ledger is output only. A Linux Python 3.12.14 clone without a cache passed both commands and gave a byte-identical ledger. We separately verified all 23 input file hashes and rebuilt the arrays and metadata from those saved inputs. The initial tests, benchmark decision and later external predictions are separate commits in this branch.

## Data definitions

[The packet](evidence.npz) contains reduced numeric arrays and a JSON string. The verifier pins its SHA-256. Read with pickles disabled.

```python
import json, numpy as np
with np.load("evidence.npz", allow_pickle=False) as a:
    meta = json.loads(str(a["meta"]))
    print(meta["ids"], meta["prior"], a["FN"][0], a["rv"][0])
```

- `FN`, `V1334`, `SU`, `V350` hold one row per usable scan. Columns in order are barycentric JD−2400000 (TCB), scan position angle north through east (deg), along-scan parallax factor, median coordinate (mas), standard error (mas), number of accepted CCDs, then median, error and count for all usable CCDs. If fewer than three survive the acceptance flag, the stored main summary uses the usable readings and the main fit excludes that row by count. Next come blended/multipeak indicator, G flux, BP−RP, gate, field code, colour factor and RP flux. Missing photometry is encoded as zero. `field0` through `field23` keep the first nine columns in ledger order. IDs are strings.
- `rv` contains every valid RVS transit, barycentric JD−2400000, velocity and formal uncertainty (km/s). Archive time in days is relative to JD 2455197.5. We keep the literature's published JD convention for the velocity elements. Minute-scale time-standard differences are immaterial compared with 0.36 d periastron uncertainty. Velocities are sampled at the reported transit times.
- `cp0/1` contain wavelength in metres, the two projected baseline vectors (u₁,v₁,u₂,v₂ in metres), closure phase and its error in degrees. `vis0/1` give wavelength, u,v, squared visibility and uncertainty. `cc` stores the five spectral-window cross-correlations for the two UVES dates versus HARPS at integer −75 to +75 km/s. The online extraction is required to change the windows.
- `meta` contains source identifiers, control metadata, the field cone, published DR4 orbital and mass fields, photometric classification, input counts and raw download hashes. Gaia and ESO retain the original observations.

## Analysis details

[orbit.py](orbit.py) solves Kepler's equation and fits two position terms, two proper motions and annual parallax at each trial. Sky Mapper is excluded. Per-transit uncertainty is 1.2533 times the larger of median CCD error and scaled MAD divided by √N. Add 0.045 mas in quadrature for FN Vel and local controls, 0.25 mas for the two G<7 benchmarks. Compare four free projected coefficients with a spectroscopic-phase solution. For each node angle solve linearly for the semimajor axis and its product with cos i, including face-on boundaries. Refine the best of 90 directions, restoring the sign using the node. The separate 3,601-frequency sinusoidal scan spans 100–2,500 days.

For velocities, fit the cosine and sine of true anomaly plus the published periastron angle with the eccentric offsets. The main pulsation fit uses four harmonics plus a constant. Refit these nuisance coefficients on training semesters at each fixed velocity forecast for the held-out RMS. Error bars in panel C are measurement errors with the floor, excluding uncertainty in the fitted pulsation. For the mass sensitivity use 100,000 seeded draws from the local fit covariance and the uncertainties described in the report. Do not pool the two Hubble scenarios. [figure.py](figure.py) uses first-order log-mass propagation for the companion-only ribbons. The broader numerical envelopes include the tilt stress test.

## Re-extract from public archives

Online only, add requests, pandas and Astropy. Run `python3 obtain.py /tmp/fnvel-rebuilt.npz` with a new destination. The original Windows environment used Python 3.12.14, NumPy 2.5.5, SciPy 1.18.1, pandas 3.1.2, requests 2.34.2, Astropy 8.0.3 and Matplotlib 3.11.2. The ignored download directory is `../../data/cache/cepheids/`. Use a fresh cache to refresh public inputs. TAP can return 503 or time out. The code retries and checks returned source sets. A service revision, row order, compression or changed archive header may change a byte hash. Compare the arrays by key and metadata by source ID before changing the reference.

- [obtain.py](obtain.py) includes the ADQL for [ESA Gaia DR4](https://gea.esac.esa.int/archive/), the DataLink retrieval types and the reducer. Use all-data mode to allow the alternate CCD test. The 3° controls are ordered by squared differences in G and BP−RP divided respectively by 0.35² and 0.5², then source ID. No orbit flag or fit statistic enters selection. Use groups of six for the comparison-star downloads.
- [eso.py](eso.py) identifies the [ESO products](https://archive.eso.org/scienceportal/home?pos=147.17282,-55.51953&r=0.006) by persistent product ID. The cone yielded two PIONIER observations, one HARPS spectrum and two paired UVES observations. Only the blue arms cover the three frozen helium windows. HARPS is barycentric. Apply the UVES header barycentric correction to the topocentric air wavelengths. The correlation uses mean-subtracted, unit-norm local flux on a 1.2 km/s sampling grid. No spectra enter the mass likelihood.
- Credit ESA/Gaia/DPAC, ESO programmes 106.210F.001, 108.229Z.002 and 109.238A.001, and the HST, VELOCE and interferometric teams cited in the [report](README.md) and [journal](JOURNAL.md). The Hubble calibration and ground-based orbital elements are published inputs. This replay does not reduce their underlying spectra.
