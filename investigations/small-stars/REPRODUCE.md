# Replaying KIC 6449358

Use a clean clone of this branch, Python 3.12, NumPy 2, SciPy, pandas and Matplotlib. No downloads are needed after dependency installation. From the repository root run

```sh
cd investigations/small-stars
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python3 verify.py
python3 figure.py
```

The development environment used Python 3.12.14, NumPy 2.5.5, SciPy 1.18.1, pandas 3.1.2 and Matplotlib 3.11.2. Set the thread variables to 1 in PowerShell with `$env:OPENBLAS_NUM_THREADS="1"` and `$env:OMP_NUM_THREADS="1"`. Use normal Python mode with assertions enabled. The last line starts with `PASS: six calibrators`. The second command writes [orbit.png](orbit.png). Font rasterization can vary.

## Where the numbers come from

- [stars.csv](stars.csv) gives catalog keys, mid-eclipse times in BJD TDB minus 2454833, period in days, inclination in radians and eccentricity vector. [visits.csv](visits.csv) fixes the DR17 manifest, using negative IDs only as control labels. [velocities.csv](velocities.csv) contains the measured barycentric date, applied barycentric correction, instrument configuration, exposure in seconds, orbital factor, model velocities, local fits, **formal** local errors in km/s and median line scales. Use the larger errors in the [journal](JOURNAL.md) for interpretation. The orbit fit works on detector pixels, not these local velocities.
- [bench.py](bench.py) replays the velocity search on [standards.npz](standards.npz) (per-visit correlation curves and development injection responses), [fields.npz](fields.npz) and [diluted.npz](diluted.npz) (two treatments of eight matched fields). Keys t, u, p with a field number are injected and fitted bright-system parameters, phase factors and residual dot product, power and unit injection response. Axis order for fresh fields is channel, detector, visit, trial velocity (−240 through 240 km/s). Controls keep sufficient statistics, not the hundreds of input spectra. Their full extraction requires the online step.
- [measure.py](measure.py) tests [fit.npz](fit.npz) and [reserve.npz](reserve.npz) using [orbit.py](orbit.py). The latter file defines the velocity convention. In each NPZ, meta holds the first five visit columns, raw is the summed bright-star correlation, u the phase factor, tr the locked A zero, A amplitude and C zero and p the per-detector numerator and power. [science.npz](science.npz) encodes the reduced spectra as log wavelength differences at 1 m/s precision, continuum residuals and weights. [models.npz](models.npz) supplies the instrument-smoothed 1 km/s grid. [lines.py](lines.py) recomputes the score peaks with and without masks. [triple.py](triple.py) directly refits all three stars by projecting out line strengths and iterating on Doppler shifts. [empirical.py](empirical.py) instead fits regularized spectra at trial velocities.
- [red.npz](red.npz) holds 35 continuum-filtered Gaia spectra and weights, template grids, BJD TDB, barycentric correction, pipeline velocity, error and original BJD TCB minus 2455197.5. [red.py](red.py) uses a barycentric grid from 846 to 870 nm with 0.025 nm spacing. The correction is recorded, not applied twice. Velocities from the strongest match to A agree with the pipeline to a median absolute difference ~1 km/s, versus ~8–9 if shifted again in either direction.
- [events.npz](events.npz) contains the local primary and secondary windows (near), quarter-period control centers (wrong), the Kepler short-cadence check (short), synthetic photon integrals and Doppler coefficients (colour), and four-harmonic fits per usable orbit (waves). Window columns are group, half cycle, hours from predicted center and fractional losses in simple and corrected flux. Groups −1 to −18 mean Kepler Q0–17, −30 means short Q3, positive groups are QLP sectors and 100 + sector means SPOC two-minute. [photometry.py](photometry.py) retains good flags, positive finite flux in both reductions, at least five samples in each sideband and three rounds of clipping only in those sidebands. [shape.py](shape.py) integrates the occulted rings at nine substeps per exposure and fits 4.5-minute bins. [timing.py](timing.py) uses the native windows. [physics.py](physics.py) replays the 14 published RVs, masses, tidal and beaming scales.

## Rebuilding from public archives

This optional step needs requests, Astropy (development version 8.0.3) and network access. Use a disposable checkout. The following **replaces** derived inputs, including the two test files. The branch history preserves the [original forecast](https://github.com/EricHe98/astronomy-research/commit/449966690ef18c92a4f37ce0cb8132b4ca32a6c8). The split is by plate. A fresh reduction is a reproduction of that test, never a second blind experiment.

```sh
python3 obtain.py models cal field control
python3 extract.py cal field control
python3 bench.py
python3 obtain.py fit
python3 extract.py fit
python3 -c "import measure; measure.measure('fit')"
python3 obtain.py reserve
python3 extract.py reserve
python3 -c "import measure, numpy as np; measure.measure('reserve',np.load('fit.npz')['tr'],113)"
python3 -c "import extract; extract.package()"
python3 -c "import photometry; photometry.rebuild()"
python3 verify.py
python3 figure.py
```

- [SDSS DR17](https://data.sdss.org/sas/dr17/apogee/spectro/redux/dr17/visit/) and the [Göttingen PHOENIX library](https://phoenix.astro.physik.uni-goettingen.de/data/HiResFITS/) are located by [obtain.py](obtain.py). [extract.py](extract.py) checks IDs and dates and converts JD-MID UTC at Apache Point to BJD TDB. It uses the exposure midpoint, masks bad pixels, strong sky, transmission ≤0.96, chip edges and high errors, then divides by a continuum smoothed over 85 km/s. The velocity fits use midpoints with no additional orbital-smearing kernel. Over the longest 3,003 s exposure B could move ~4.3 km/s, smaller than a resolution element. Flux weighting within a visit is unknown.
- [MAST](https://mast.stsci.edu/) supplies Kepler 006449358 and TESS 138430438, including QLP versions 02 in sectors 74–75 and 01 otherwise. Use [SVO](https://svo2.cab.inta-csic.es/theory/fps/) Kepler/Kepler.K and TESS/TESS.Red. For Gaia source 2077707544892676736 [DataLink](https://gea.esac.esa.int/data-server/data) requests EPOCH_PARAMETERS_RVS_SINGLE and EPOCH_SPECTRUM_RVS with VALID_DATA=false for completeness. All returned epochs pass the stated flags. For catalog comparisons use `SELECT * FROM gaiadr4.nss_two_body_orbit WHERE source_id=2077707544892676736` and substitute gaia_source, nss_masses, nss_multiple_orbits, nss_two_body_orbit_supp, nss_acceleration_astro, nss_acceleration_astro_supp and nss_non_linear_spectro. Catalog comparisons and external papers are not retested offline.
- Raw files stay under the ignored repository data/cache/small-stars directory. The original survey selections are fixed by the manifest. A fully fresh run can pick up changed archive products, barycentric tables or filter curves. Compare the physical outputs and the assertions before interpreting any changed byte hashes.
