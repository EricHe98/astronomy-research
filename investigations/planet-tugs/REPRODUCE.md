# Reproduce the HD 206893 comparison

## Offline from a clean checkout

Use Python 3.12. The analysis was developed with NumPy 2.5.5, pandas 3.1.2, SciPy 1.18.1 and Matplotlib 3.11.2. With those libraries installed, run from the repository root. One BLAS thread is usually faster on these small matrices.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cd investigations/planet-tugs
python3 verify.py
python3 figure.py
python3 verify.py --stress
```

The first command after changing directory checks the input digests, orbit derivatives, tighter integration tolerance, benchmark, controls, actual prediction errors, orientation of the velocity change, single-orbit alternatives, joint fit and observing predictions. The second regenerates [motion.png](motion.png). The extended check takes several minutes and adds the year deletions, changed calibration and mass constraints. The verifier prints the fitted quantities. Run without Python's optimization flag so assertions remain active. These commands also work with script paths from the repository root.

## What is in each file

| File | Evidence or operation |
|---|---|
| [gravity.csv](gravity.csv) | 13 B and four c relative positions, east and north in mas, one-sigma errors and correlation. Transcribed from [Kral et al. D.2](https://arxiv.org/abs/2511.20091) at polynomial order six. See the [disputed first c point](JOURNAL.md#what-moves-the-masses). |
| [controls.csv.gz](controls.csv.gz) and [star.csv.gz](star.csv.gz) | One row per returned transit, including exclusions. IDs are strings. Counts n, finite and agis give accepted, finite and globally used AF centroids. For n ≥ 3, al is median along-scan position in mas, angle is degrees east of north, par and color are projection factors. all_al and agis_al test selection. |
| [baseline.csv](baseline.csv) | 62 matches to the [EDR3 Hipparcos–Gaia catalogue](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/ApJS/254/42). HIP 107412's motion and coordinate epochs are constants in dynamics.py. |
| [harps.csv](harps.csv) | ESO product, program, UTC midpoint MJD, exposure seconds, S/N, barycentric correction in km/s, SHA-256, Sun altitude, recovered injection and 23 differential velocities in m/s. Column v4380 starts at 4380 Å. |
| [orbit.py](orbit.py), [calibrate.py](calibrate.py), [forecast.py](forecast.py) | Published orbit constants, projection, controls and later-scan predictions. |
| [dynamics.py](dynamics.py), [velocity.py](velocity.py) | Three-body equations and variational derivatives, covariances, timing and single-orbit rivals. |
| [verify.py](verify.py), [figure.py](figure.py) | Recompute the tests and chart from the ledgers. Panel D's printed study intervals and deletion annotation are summaries. The extended replay checks the latter. |

The digests cover the uncompressed CSV content with LF line endings. The raw archives and per-pixel spectra are excluded. A clean replay checks calculations from these ledgers. It does not independently validate the archive calibrations or the published table transcription.

## Optional rebuild from public products

This step uses the network, Requests (tested with 2.34.2) and Astropy (8.0.3). Use a separate checkout. The commands overwrite the corresponding ledgers. The cache is under `data/cache/planet-tugs` at repository root.

```sh
cd investigations/planet-tugs
python3 obtain.py calibrate
python3 obtain.py host
python3 obtain.py catalogs
python3 spectra.py
python3 verify.py
```

[obtain.py](obtain.py) contains the exact DR4 queries, nearest-control scoring, [ESA TAP](https://gea.esac.esa.int/archive/) polling, DataLink requests and VizieR cone search. Gaia source IDs are 594989417312890368 for HD 72946 and 6843672087120107264 for HD 206893. Request all epoch astrometry with VALID_DATA=false to audit failed visits. Omit Sky Mapper, require finite positive errors and zero low four processing bits. Aggregate at crossing level. The optional weighting uses 1.253 times the larger of median formal error and scaled within-crossing scatter divided by √n. Primary weights are equal. Add the supplied barycentric time correction to TCB, then apply the linear TCB-to-TDB transformation. The orbital reference is MJD 59000, with 365.25 days per year. Gaia's own alternative uses J2017.5 plus 341.734 days for periastron.

[spectra.py](spectra.py) queries [ESO ObsCore](https://archive.eso.org/tap_obs/) for HARPS 1D spectra in a 0.015° cone and keeps starts before MJD 59865. It verifies target, time, resolving power and barycentric wavelengths. The orbital changes are on year scales. For velocities we use UTC exposure midpoints directly, neglecting the sub-day time-system and light-time difference. We never apply a second barycentric wavelength correction.

Resample smoothed spectra onto a common 0.04 Å grid in three ranges (4380–4780, 4930–5230 and 5360–5810 Å). Within each 50 Å interval, project out a constant, slope and line strength, then measure displacement against the smoothed template derivative. Bound isolated residuals at 5% of the continuum. Use median interval velocity per spectrum, then median per local night grouped by floor(MJD + 0.3). The 200 m/s injection shifts observed spectra by interpolation. The line model assumes small shifts and does not model pulsation line shapes.

A changed archive selection, updated FITS headers, IERS tables or numerical libraries can alter regenerated bytes. Compare IDs, timestamps and the numerical measurements before changing any digest. Re-reducing GRAVITY visibilities, reconstructing the exact Hipparcos scan sampling and recreating either original study's orbit samples are outside the replay.

## Credit

The European Space Agency's Gaia mission and DPAC produced the scan data and catalogue solutions. This work uses ESO La Silla HARPS products from programs 098.C-0739(A), 192.C-0224(C), 099.C-0205(A), 1101.C-0557(A), 0104.C-0418(A), 105.20N0.001 and 110.241K.001. Relative positions are the GRAVITY team's published measurements. We used Brandt's calibrated cross-mission catalogue and the SIMBAD and VizieR services at CDS.
