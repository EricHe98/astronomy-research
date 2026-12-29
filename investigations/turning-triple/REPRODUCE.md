# Reproduce the HD 144548 measurement

## Offline from a clean checkout

Python 3.12 with NumPy, SciPy and Matplotlib. The comparison used NumPy 2.5.5, SciPy 1.18.1 and Matplotlib 3.11.2 on Windows. No catalog, credentials or FITS cache needed. Start in the repository root with those packages installed.

```sh
cd investigations/turning-triple
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python3 verify.py
python3 verify.py --full
python3 figure.py
```

The short command checks a digest of every array, recovers both periods, fits the development models, scores TESS, reconstructs all nine passages, tests period drift, drops whole campaigns and prints the joint model. Expect gains 22.69 and about 19.6, rate 9.62°/yr, sidereal period 33.8692 d. The full command adds noise simulations, injections, numerical three-body integrations, forecast intervals, orbital rivals, profile and line-blending stresses. Allow several minutes on one core. The figure command recalculates its inputs and replaces [orbit.png](orbit.png). Small optimizer and font differences can change the last decimals and rendering.

## Inspect the data behind the figure

[readings.npz](readings.npz) contains normalized measurements, no fitted curves. The six historical velocities are transcribed in [motion.py](motion.py) from [Alonso et al. (2015), Table 1](https://arxiv.org/abs/1510.03773). Column order below is zero-based from the left. To print the complete velocity and event tables in the project directory, run

```python
from verify import data, KMS
from motion import A15, fit
from compare import events
d = data()
print(A15, d["rv"], sep="\n")
_, prediction, _ = fit(d["rv"], d["sky"])
table, profiles = events(d, prediction)
print(table)
print(abs(table[:, 1]) * KMS)
print(profiles["C3"][3])  # binned time, observed light, best free-speed fit
```

| Key | Columns and selection |
|---|---|
| rv | Barycentric time, radial velocity, reported error and line broadening (km/s). All 19 valid single-source Gaia RVS visits, no outlier flags. Grouping with gaps >1 d gives 17 independent units for the period search. |
| sky | Barycentric time, scan angle (rad), along-scan parallax factor, median position and uncertainty (mas), CCD count, median restricted to AGIS-used samples or NaN, blend/multipeak indicator, G. 54/58 transits with ≥3 finite positive-error CCDs after skipping Sky Mapper. Error = 1.253 times the larger of median CCD error and 1.483 MAD divided by √N, before the 0.08 mas floor. |
| g | Barycentric time, G, BP, RP. All 54 Gaia epoch rows, context only. |
| k, tess | Barycentric time and median-normalized simple-aperture flux. Finite positive flux and zero quality code. 109,176/115,680 K2 campaign 2 short-cadence and 12,535/19,780 TESS sector 91 two-minute points. Reported target aperture fractions 1.000 and 0.993. No duplicate long-cadence stream. |
| ch2DEFAULT to ch5DEFAULT, ch2R30 to ch5R30 | CHEOPS midtime and flux divided by the visit’s 90th percentile. Status and event zero, finite positive flux. DEFAULT counts 3,397/3,466, 4,777/5,029, 2,650/2,719, 2,109/2,161 in target-number order. R30 reuses the photons. |

All times are in days minus 2454833. K2/TESS use BJD(TDB). Gaia’s TCB epoch days (origin JD 2455197.5) are converted to TDB with Astropy. For astrometry we first add the barycentric correction to the median CCD time in nanoseconds. CHEOPS uses the supplied BJD_TIME at exposure midpoint, with header TIMESYS = TT. TT–TDB differences below 2 ms are negligible here. The six published BJD values are taken as printed. A minute of absolute-clock error is smaller than the outer timing allowance. Do not use these approximations for precise light-time work.

## Calculation map

- [motion.py](motion.py) uses relative position of the pair with respect to A. Positive line-of-sight coordinate is toward the observer. Solve Kepler’s equation with mean motion 2π/P_sid − dω/dt. A’s receding velocity is K[cos(ν + ω) + e cos ω] + γ. Sky coefficients and proper motion are fit by weighted least squares at each nonlinear step. The model approximates a slowly rotating ellipse, with separate velocity zero points.
- [eclipses.py](eclipses.py) times ordinary eclipses with the overlap of equal disks plus local polynomial terms. Require ≥10 samples each before −0.1 d, after +0.1 d and within ±0.065 d of trial center. [reserve.py](reserve.py) excludes the outer events from the TESS inner clock. [calibrate.py](calibrate.py) repeats the same K2 timing comparison with ±0.84 d exclusions, draws forecasts and runs seeded tests.
- [occult.py](occult.py) and [front.py](front.py) integrate visible azimuth over 32 radial quadrature nodes with linear limb darkening, counting overlapping silhouettes only once. Use published scales, locally straight tracks, and evaluate each six-minute bin at its mean time. No exact integration over 59 s, 120 s or 25 s exposures. The primary front fit regularizes the local polynomial and depth as the contacts can be missing. The rear fit includes the ordinary eclipse phase prior. [compare.py](compare.py) reports timing and signed speed (negative in front), floors, adjacent cycle slips, block deletions and alternatives. [gravity.py](gravity.py) independently checks the dynamical scale.
- [figure.py](figure.py) uses the joint solution for A. For B–E it uses the initial fit for Gaia, K2 and TESS and the original post-TESS, pre-CHEOPS forecast speeds in [reserve.py](reserve.py) for CHEOPS. The analytic refit checks those speeds within 0.00025/day. C and D re-fit nuisance parameters at those speeds. F shows only the ordinary TESS eclipses. [JOURNAL.md](JOURNAL.md) preserves the numerical forecasts and amendments.

## Optional archive reconstruction

Install Astropy, pandas and requests in addition (tested with 8.0.3, 3.1.2 and 2.34.2). Run `python3 obtain.py` from the same directory. [obtain.py](obtain.py) caches remote products under `data/cache/turning-triple` at the repository root, builds a separate reconstructed archive there and checks all columns against the tracked data. It leaves the reference intact. Remote availability, new reductions and changes to archive interfaces can affect this online step. Read the printed raw hashes as provenance. The verifier checks the uncompressed science arrays in sorted key order as little-endian float64.

| Archive | Public identifiers |
|---|---|
| [NASA MAST](https://archive.stsci.edu/) | EPIC 204506777 C02 SLC and TIC 48796694 S0091 SPOC 0288, exact paths in FILES. |
| [ESA Gaia](https://gea.esac.esa.int/archive/) | Source 6243302076522733056. Gaia DR4 epoch parameters RVS single, epoch astrometry and epoch photometry. Request VALID_DATA=false for inspection and apply the cuts above. For catalog context select that source_id from gaiadr4.gaia_source, nss_two_body_orbit, nss_two_body_orbit_supp, nss_multiple_orbits, nss_masses and rvs_two_body_orbit in the same schema. |
| [CHEOPS DACE](https://cheops.unige.ch/archive_browser/) | CH_PR230004, Hans Deeg. Targets 02, 03, 04, 05 correspond to ObsIDs 2048945, 2073879, 2106788, 2106675. Use V0300, pipeline 14.1.3, excluding duplicate V0200 reductions of 02 and 03. |

Credit to NASA’s Kepler/K2 and TESS missions, the SPOC and MAST teams, ESA’s Gaia mission and DPAC, the ESA and Swiss-led CHEOPS mission, its consortium, DACE and the observing team. Cite the original data and [Alonso et al.](https://doi.org/10.1051/0004-6361/201527109) alongside any reuse. Catalog context and bibliographic checks require the live sources. No external submission is part of replay.
