# Reproduce the KOI-54 comparison

## Offline from a clean clone

Use Linux Python 3.12. Tested with NumPy 2.5.5, SciPy 1.18.1, Astropy 8.0.3 and Matplotlib 3.11.2. Once installed there is no network or archive-cache requirement. Run from the repository root.

```sh
cd investigations/koi54-tides
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python3 verify.py
python3 verify.py --audit
python3 figure.py
git diff --check
```

The first command that runs Python recomputes [seasons.csv](seasons.csv), including the block tests, injections and controls, and checks every numeric field in the stored rows. It also fits the alternative close frequency. The audit adds the frequency search, thresholds, forecast comparisons, heartbeat times, passband tests, alternative reductions, trough and temporal split checks. The figure uses the verified ledger, refits the Kepler-only rival and reads the two archived response curves. Rendering may change across fonts or library versions. Only use `python3 verify.py --write` to deliberately replace the numerical reference after a reviewed change.

## Files and conventions

- [products.csv](products.csv) lists 47 inputs. K is [Kepler](https://archive.stsci.edu/missions/kepler/lightcurves/0081/008112039/), T is [TESS-SPOC](https://archive.stsci.edu/hlsp/tess-spoc), S is the two-minute SPOC check and Q is the [Quick-Look Pipeline](https://archive.stsci.edu/hlsp/qlp). N is the QLP check on TIC 272489100. Both QLP series use v02 in sectors 74–75 and v01 elsewhere. [obtain.py](obtain.py) constructs each MAST URI from its key and verifies the object, observing interval, time reference and cadence.
- [curves.npz](curves.npz) contains only the retained series and two response curves. For each light curve the first row gives consecutive elapsed milliseconds starting at zero. Cumulatively sum and add `t0_ms` from the ledger to obtain milliseconds since BJD TDB 2455103.5490. The other rows are corrected and aperture fluxes in hundredths of a part per million relative to their separate good-cadence medians. `Kepler` and `TESS` give wavelength in nm and throughput from the [SVO Filter Profile Service](https://svo2.cab.inta-csic.es/theory/fps/) profiles Kepler/Kepler.K and TESS/TESS.Red.
- [measure.py](measure.py) fits flux as a sum of cosines with **plus** phase. The time column `t` is the mean of good cadences before the orbital mask in days since the reference. Counts `n`, `outside_pulse` and `fitted` are successive stages. Amplitudes are semiamplitudes in ppm. All phases are cycles. `opposition` is the minimum divided by maximum fitted beat amplitude. Forecasts are comparisons with the relative phase `beat`.
- [tests.py](tests.py) defines the windows, forecasts and recovery tests. Block, omission and method columns are uncertainty diagnostics. Injection columns are empty for Kepler. In TESS, `null_pref` and `drift_pref` count preferences for drift out of 128 each. `ratio_recovered_min` is the lower **median** of two 128-trial batches. `ratio_lower` counts recoveries at or below the measured ratio across those batches. `control_max` is the largest individual off-grid amplitude in ppm. [physical.py](physical.py) contains the retrospective comparisons.

## Optional archive rebuild

With internet access, Requests 2.34.2 and the packages above, run `python3 obtain.py` from this directory. It caches MAST FITS and SVO profiles in the ignored repository directory `data/cache/koi/`, rebuilds the compact evidence there, then compares the product ledger and every packed array to the checked-in versions. It stops on missing required files. Use `python3 obtain.py --write` only to replace the local reference products. Archive updates should be investigated before doing that.

The SHA-256 is over each complete sequence of TIME, corrected flux, SAP_FLUX and quality values in that order, each as little-endian float64 with canonical NaNs before any filtering. Corrected is PDCSAP_FLUX except for QLP, where KSPSAP_FLUX or DET_FLUX is used. Quality is SAP_QUALITY for Kepler and QUALITY otherwise. The digest excludes FITS headers. The replay cannot independently check raw pixels, the original archive flags, catalog cones or priority queries without archive access.

Data credit goes to NASA’s Kepler and TESS missions, the mission processing teams, MIT QLP, [MAST at STScI](https://archive.stsci.edu/), and the [Spanish Virtual Observatory](https://svo2.cab.inta-csic.es/theory/fps/). Stellar and source data also use [ESA Gaia and DPAC](https://www.cosmos.esa.int/web/gaia/credits), CDS VizieR and AAVSO VSX.

The default replay also prints `seasonal_reference` from [physical.py](physical.py). The two switches are aperture flux instead of corrected flux and subtraction of the fitted oscillations before fitting the flash. Rows give the two quarter numbers and three percentage changes (flash scale, 90/flash and 91/flash). For Q1–17, quarter modulo four maps to channels 59, 67, 27, 19 in that order. The archive rebuild checks each FITS CHANNEL, including Q0 separately. See the [selection and complete table](JOURNAL.md#same-detector-test-of-the-two-amplitudes).
