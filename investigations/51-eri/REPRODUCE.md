# Replay the 51 Eridani tests

## Offline from a clean clone

Use Python 3.12, NumPy 2.5.5, SciPy 1.18.1 and Matplotlib 3.11.2. No network requests, raw archive files or project cache are needed. From the repository root run

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
cd investigations/51-eri
python3 verify.py
python3 figure.py
git diff --check
```

The verifier exercises the orbit identities, refits the two benchmarks and comparison stars, repeats the full search and scrambles, checks both signed forecasts, compares imaging and velocities, replays injections and recalculates the entire ceiling table. It reports each control by zero-based index into the 48-star comparison roster. It recomputes the elongated-orbit counterexample by projecting a three-dimensional trajectory onto each scan, differentiating its line-of-sight component and refitting b’s visual orbit. It also checks the 48-velocity selection, TESS sector forecasts, frequency fits and spectral-shape controls. Allow a few minutes. Numerical tolerances accommodate last-place differences. Use `--export` only to intentionally replace the derived table. The figure reads that table and refits its other panels. Compare the numerical checks first. Font rendering may differ.

## What the files contain

* [design.npz](design.npz) records time, scan and parallax information without positions. `keys` and `missing` are transit IDs. [early.csv](early.csv) and [late.csv](late.csv) hold the measurements by ID. Read IDs as strings. Despite the short header, `jd_tcb` is **BJD TCB minus 2,450,000 days**. Position and error are mas on the local Gaia tangent plane. Scan components are north then east. AGIS centers with fewer than three usable samples have zero placeholders and never enter the restricted fit.
* [stars.npz](stars.npz) has `roster` (π Men, Gaia-4, then 48 comparison IDs), `selection` (comparison RA and Dec in degrees, G, BP−RP, ranking metric), `a0` through `a49` and rejected counts `loss0` through `loss49`. The first seven columns also define `design.npz`'s array `a`. They give barycentric and spacecraft days from JD 2450000, two sky projections of spacecraft position in au, scan components and along-scan parallax factor. Remaining columns follow the CSV from `along_scan` to `class`. Use NumPy with `allow_pickle=False`.
* [predictions.csv](predictions.csv) holds period, eccentricity, mean anomaly in cycles at JD 2457936.875 and four sky coefficients (mas). For an eccentric orbit the two basis functions are cos E − e and √(1−e²) sin E. E is the eccentric anomaly. Their coefficients are north/east pairs. The changing line of sight gives only one projected coordinate per visit.
* [limits.csv](limits.csv) gives angular ceilings (mas) at each fixed trial period for the free orientation, b's plane and opposite direction. Last three columns are the respective maxima over the stated number of reductions. Use `power.mass(period_days, ceiling_mas)` for a dark source. Values corresponding to luminous companions or the one-year degeneracy have no useful dark-planet interpretation.
* [checks.npz](checks.npz) includes the 49 long-baseline motions (target first, unmatched as NaN), named Gaia catalog columns in the order in [obtain.py](obtain.py), velocity and light rows with separate ID vectors, and only the three spectral windows. `rv` contains time, RV, formal error, outlier status, barycentric velocity correction, broadening, its error and validity, and RV systematic correction. Velocities are km/s. `wave` is the barycentric wavelength in nm. `flux` and `flux_error` follow the RV order. `phot` contains time and magnitude pairs for G, BP and RP.
* The `af` columns are zero-based time-sorted visit index, BJD TCB minus 2,450,000, scan angle (deg), AL position and uncertainty (mas), color factor and AGIS-use flag. The source excess noise (mas) is `agis_noise`. The other time series in checks.npz apart from the catalog elements use **BJD TCB minus 2,455,197.5 days**. Gaia periastron time is relative to J2017.5. `s5`, `s32`, `s98`, `s110` contain mean time, corrected and simple-aperture flux relative to sector median in parts per thousand, and number of good two-minute exposures in each occupied half-hour cell. Fits weight by counts. The half-hour averaging attenuates this 1.85-day signal by less than 0.03%. Each `rawN` stores total rows, kept rows and SHA-256 of time and both relative fluxes as little-endian float64 before binning, after converting TDB to TCB.
* [imaging.py](imaging.py) transcribes Balmer et al. [v2 Table 2](https://arxiv.org/abs/2611.25120v2) with times from MJD, east/north relative position, errors (mas) and correlation. We approximate those epochs as JD = MJD + 2400000.5 on the same time scale for the long-period checks. Minute-scale corrections are negligible here. The deliberately short comparison at 1.85 days uses exact TCB conversion instead.

## Optional public archive rebuild

In a disposable clone, also install requests, pandas and Astropy. Run `python3 obtain.py` from this folder. It writes the input snapshots and saves archive replies in the ignored repository cache. Then rerun the offline commands without exporting. Compare the unpacked arrays and science digests, since archive containers and calibrations can change. The prospective split cannot be made blind again.

The online script uses [ESA Gaia DR4](https://gea.esac.esa.int/archive/) TAP and DataLink, including invalid rows for explicit filtering, [Brandt's HGCA via VizieR](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/ApJS/254/42), and public NASA TESS SPOC light curves at [MAST](https://archive.stsci.edu/missions-and-data/tess) through its public S3 store. The target is Gaia 3205095125321700480 and TIC 298810162. The exact four filenames, database columns and comparison query are in obtain.py. The pool query returned 905 rows. We ranked epoch-enabled comparisons by squared distance in G, color and absolute ecliptic latitude with scales 0.13 mag, 0.15 mag and 28°, centered on the target photometry and 24°. No orbital quality score entered this cut. The 48 nearest are fixed.

The chronology is in [JOURNAL.md](JOURNAL.md). Commits `fad376c`, `d1a2c7b`, `f15c614`, `04bfa74`, `7272411` and `d7d212f` record the original question, calibration, signed predictions, imaging extension, spectroscopic diagnostic and TESS test respectively. These are design records in the branch history. Later diagnostics remain retrospective.

This work uses observations from the ESA Gaia mission processed by DPAC and NASA's TESS mission processed by the Science Processing Operations Center, with archival services from CDS and MAST. See the [Gaia acknowledgements](https://www.cosmos.esa.int/web/gaia/credits) and [MAST data acknowledgments](https://archive.stsci.edu/publishing/mission-acknowledgements). Credit for the imaging and proposed inner companion belongs to Balmer et al. and their collaborators.
