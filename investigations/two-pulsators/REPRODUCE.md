# Reproduce the two-clock measurements

## Offline from a clean clone

Use Linux Python 3.12 with NumPy 2.5.5, SciPy 1.18.1, pandas 3.1.2 and Matplotlib 3.11.2. Limit BLAS threads to one for the many small fits. No network, cache, raw spectra, FITS files or credentials are needed.

```sh
cd investigations/two-pulsators
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
python3 verify.py
python3 verify.py --audit
python3 figure.py
git diff --check
```

The first command recomputes the early coefficients, scores the later visits **using the stored predictions**, checks all 24 decisions, remeasures the signed delays and spectral trends, tests both mass pairs and refits every TESS sector for the signed-delay test. The default check now includes target-specific inclination coverage and floor sensitivity. The audit also reruns the eclipsing controls, injections, interval coverage, entire null surveys and rival orbits. The chart is drawn from the measurements. Exact raster agreement depends on fonts and plotting versions. `verify.py --write` explicitly regenerates only the decision ledger. Never regenerate the frozen forecast as part of verification.

## Data dictionary

- [orbits.csv](orbits.csv) contains four velocity controls followed by all 24 [Murphy et al. systems](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/MNRAS/474/4322/orbits2). Coordinates in degrees, P in days, w in radians, tp in BJD, a1 and a2 in projected light-seconds, E and e prefixes for upper and lower errors. Keep identifiers as strings. The training step used the published elements before CSV rounding.
- [sky.npz](sky.npz) contains one array per KIC. Columns are BJD TDB − 2450000, scan position angle in degrees, along-scan parallax factor, position and internal error in mas, count of astrometric CCDs, blend/multipeak bit, median gate and field code. Empty for 11152054. [forecast.csv](forecast.csv) holds the models and coefficient order described in the [journal](JOURNAL.md). The split uses whole JD − 0.5 days, assigning the boundary day to the reserve. [decisions.csv](decisions.csv) gives raw losses or improvements at the stated floor. The suffixes 08 and 30 mark alternative full-fit floors in hundredths of a mas.
- [pulses.npz](pulses.npz) stores each KIC’s segment mean time, median quarter and count (`time`), cycles/day (`freq`), fitted complex coefficients (`coef`, `alias`) and SHA-256 of the selected photometry array (`digest`). The input is a row-major little-endian float64 matrix of BJD TDB − 2450000, relative flux minus one and quarter. The offline analysis starts with coefficients, not pixels.
- [tess.npz](tess.npz) contains 18 KIC_sector entries. Row 0 is time increments in milliseconds, beginning at zero. Add the last metadata item to the cumulative sum, divide by 86400000 and add 2457000 for BJD TDB. Row 1 is relative flux minus one in units of 10⁻⁸. The five `_meta` entries are original and quality-selected counts, effective cadence (days), median flux in product units and first timestamp (ms). Two rejected footprints have empty series. The `_digest` fingerprints TIME, QUALITY and the input flux vector or cube in order as little-endian float64 with standardized NaNs.
- [published.csv](published.csv) includes all 24 Gaia comparisons, with the DR4 identifier and flags read as strings. Empty catalog fields can mean no matching solution or a missing parameter. Check the source ID and table column. KIC 11152054 could not be mapped. Periods are days, inclinations degrees, angular sizes and parallaxes mas and masses solar. The five-target spectra are a separate subset. [velocities.csv](velocities.csv) contains valid transit IDs, BJD TDB − 2450000, Gaia RV and uncertainty (km/s), derivative shifts (km/s), variance-proxy changes and formal regression scales (km²/s²) at two smoothing widths. Sign flips and velocity projections are offline. Line-shape extraction needs the archive.

## Rebuild from public archives

Add Astropy 8.0.3 and requests. Run from the same directory, retaining the tracked packets. These commands use `../../data/cache/`, ignored by Git. Use a new clone for an entirely new download. The scripts compare rebuilt measurements with the tracked ones. No access to a private data store is needed. If a public service is unavailable, retry the same command. Inspect differences before updating any evidence.

```sh
python3 obtain.py
python3 pulses.py
python3 spectra.py
python3 tess.py  # compare all 18 MAST products and the reconstructed TESS series
```

1. [VizieR](https://vizier.cfa.harvard.edu/) supplies the orbits and 12″ Gaia DR3 cones. [ESA TAP](https://gea.esac.esa.int/tap-server/tap) supplies DR3–DR4 links and reference comparisons. [Epoch astrometry](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html) comes via ESA DataLink. Apply the barycentric correction in ns, then convert TCB to TDB. Drop Sky Mapper and CCDs unused by AGIS. Require three good CCDs. Scale the larger of median formal error or robust CCD scatter by 1.2533/√N. `forecast.py --train` reads the rebuilt clipped packet. The original predictions are protected against overwrite.
2. [MAST Kepler light curves](https://archive.stsci.edu/missions-and-data/kepler) via STScI’s public S3 mirror. List all `_llc.fits` files at each exact KIC, check quarter order, object and time system, use actual irregular times, and solve for the phase coefficients in [pulses.py](pulses.py). Long-cadence integration attenuates the oscillation amplitudes. At fixed frequency a symmetric integration preserves phase. We do not infer intrinsic amplitudes.
3. [Gaia DR4 epoch spectra](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_epoch_spectrum.html) use a barycentric 846–870 nm grid at 0.025 nm steps. `obs_time_rv` already includes the barycentric correction. Convert from TCB once. [spectra.py](spectra.py) also queries the orbit and mass tables, including supplementary solutions. Secondary literature checks can be repeated with the positions in the roster and 6″ cones in III/286/allvis and V/164/dr5, 10″ in B/vsx/vsx. These do not enter the mass fit.

This work uses public NASA Kepler and TESS data archived at MAST (including the TESS-SPOC team, MIT Quick-Look Pipeline and STScI TESSCut), the ESA [Gaia mission](https://www.cosmos.esa.int/gaia) processed by the [Gaia Data Processing and Analysis Consortium](https://www.cosmos.esa.int/web/gaia/dpac/consortium), and CDS VizieR and SIMBAD. Funding for DPAC has been provided by national institutions, in particular the institutions participating in the Gaia Multilateral Agreement. The linked works and archive products retain their original credits.
