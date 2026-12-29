# Replaying the Patroclus and Menoetius test

## From a clean checkout, without archive access

Run from the repository root with Python 3.12.14. The analysis and figure require no network or data cache once dependencies are installed. The archive clients import Requests and Astropy even on the offline path.

```sh
python -m pip install numpy==2.5.5 pandas==3.1.2 scipy==1.18.1 matplotlib==3.11.2 astropy==8.0.3 requests==2.34.2
cd investigations/patroclus
python verify.py
python figure.py
```

On Windows the same commands work with the environment’s Python. For deterministic CPU use, set OPENBLAS_NUM_THREADS and OMP_NUM_THREADS to 1. The verifier checks the three data digests, refits Hubble doubles and implants, recomputes the target CCD selection, calibrates on Orcus and comparison blocks, reproduces both versions of the planning exercise, and fits the Gaia and ground alternatives. The expected last line starts with `PASS`. The figure writes [balance.png](balance.png). Panel B subtracts the least-squares fit of the same six orbital columns from each axis separately. Panel C shows the east component with the same site-segment linear projection applied to both axes. Errors on binned means hold the segment projection and site weights fixed under deletion of each common year block. The main fits do not bin separations.

### Evidence map

- [frames.csv](frames.csv) gives the exposure order, HST root names, programme, UTC start and end MJD, seconds and filter for WFC3/UVIS GO 14928 and 15144. FLT subarrays were cut around the smoothed peak in a 63-pixel box around the header target. [evidence.npz](evidence.npz) holds 19 × 19 calibrated stamps (`a`), flags, off-source sky 55 rows away (`bg`), the local two-axis transformation `cd` in mas/pixel and raw-file SHA-256s. `expected` is the east/north vector at exposure midpoint. DQ bit 256 inside squared pixel radius 30 flags saturation. Primary fits use a robust loss and that veto. A separate flagged-pixel sensitivity excludes additional DQ bits. Shapes and identifiers are inspectable with NumPy, without pickles.
- `bundle.unpack(p['obs'])` for `p = numpy.load('evidence.npz')` returns all 261 Gaia DR4 measurements, including failures. `meta` contains the DR4 heliocentric state, `xy` the signed Horizons separation in mas at each time-sorted transit median, `planning` the two Horizons tracks at the first clean CCD of each initially eligible visit. `ctrl` contains comparison transit medians, `orcus` its separate benchmark ledger and `brown` the nine published offsets and viewing geometry. `verify.inputs(p)[0]` gives every Patroclus transit with its count, projected separation and residual. To audit the discarded planning cosine against the correct one, compare the two outputs of `verify.calibration`.
- [positions.csv.gz](positions.csv.gz) gives 4,055 MPC identifiers, sites, catalogues, modes, UTC exposure times, measured RA/Dec in degrees and the astrometric Horizons system prediction `zra,zdec,zau` in degrees and au. The columns `u,v` are Menoetius minus Patroclus east and north in mas. `bundle.restore` reconstructs measured minus calculated coordinates, and `earth.nights` returns all 1,029 site-dates. The final selection is `length >= 5`. In the printed ground estimates the columns are slope, internal error, low-minus-equal cost, then three triples (jackknife, minimum, maximum) deleting year, site and segment respectively.

### Coordinate and timing conventions

Gaia source −4284961126 in [gaiadr4.sso_source and sso_observation](https://gea.esac.esa.int/archive/) uses TCB epoch days relative to JD 2455197.5 for state propagation and epoch_utc for Horizons reception times. We use orbit-fit along-scan residuals in mas, checking against the sky components projected by (sin PA, cos PA). In [dynamics.py](dynamics.py), the six tangent columns integrate solar two-body variational equations about the catalogued state with an approximate one-step light-time correction. Only the nuisance correction uses that approximation. The archived residuals and Horizons tracks retain their parent dynamics. For a scan or Hubble frame we approximate the observer by the geocentre for the differential vector only. A 0.01 au baseline at 5 au changes a 190 mas vector on the order of 0.4 mas. MPC astrometry uses actual site codes. East includes cos(declination).

### Optional online rebuild

Run `python bundle.py` in this directory with network access. It can retrieve 96 FITS files and perform asynchronous TAP queries. It populates the ignored repository path `data/cache/patroclus/` and compares the rebuilt measurement arrays against the committed evidence. It never replaces that evidence. Raw FITS headers, a revised orbit solution, a change in catalogue ordering or an MPC withdrawal can break the comparison. Inspect the mismatch before interpreting it as a scientific change. Use an empty cache to force fresh queries.

- [archive.py](archive.py) retrieves the named FLTs from [MAST](https://mast.stsci.edu/). [hubble.py](hubble.py) supplies the WCS and fit. [scans.py](scans.py) gives literal Gaia queries, including every control number and the exclusions. Control data are compressed to transit statistics. Their CCD reductions require the online path.
- [ground.py](ground.py) requests [MPC ADES_DF for 617](https://data.minorplanetcenter.net/api/get-obs) and reproduces the selection through 29 December 2026. Use the recorded observation IDs to keep later submissions out of the historical comparison. [Horizons](https://ssd-api.jpl.nasa.gov/doc/horizons.html) observer tables use quantities 1 and 20, component codes 920000617 and 120000617, and system code 20000617 specifically for JPL #82. The component solution was `tnosat_v001_20000617_jpl082_20230601`. A bare numbered-asteroid query can pick a different orbit. The primary offset of −0.220231 times the separation is an identity of these data products. It provides no independent mass estimate.
- The Brown control positions are transcribed in [bundle.py](bundle.py) with fixed observer geometry. No access to another unmerged PR is necessary. Literature identification and the Orbit/Horizons fits themselves are outside offline replay.

Data credit goes to the NASA/ESA Hubble Space Telescope, STScI and the original programme teams, [ESA Gaia and DPAC](https://www.cosmos.esa.int/web/gaia/credits), [JPL Solar System Dynamics](https://ssd.jpl.nasa.gov/), and the observing teams reporting to the [IAU Minor Planet Center](https://www.minorplanetcenter.net/), particularly ATLAS. See the [journal](JOURNAL.md) for which photons and orbit solutions overlap.
