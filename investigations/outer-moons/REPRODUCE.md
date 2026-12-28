# Reproduce the outer-moon comparison

## Clean offline replay

Start in a clone of the PR branch. With Python 3.12, NumPy, SciPy and Matplotlib installed, the following uses no network, archive cache or credentials.

```sh
cd investigations/outer-moons
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python3 verify.py
python3 verify.py --audit
python3 figure.py
git diff --check
```

Reference environment is Linux Python 3.12.14 with NumPy 2.5.5, SciPy 1.18.1 and Matplotlib 3.11.2. Other fonts or renderers can change pixels. The verifier checks signed forecasts, the external orbit and sky positions, image fits, linear regression on synthetic motion, physical alternatives and full 8,192-draw phase tests. The audit also prints all sensitivity rows and runs control injections. The three frozen commits are listed in [JOURNAL.md](JOURNAL.md).

## Data and conventions

- **scans.csv** gives Gaia DR4 transit medians, with exact decimal transit IDs. Minor-planet number n maps to source_id = −4284967296 + 10n. Negative IDs −4283221626, −4283763826 and −4284062476 identify Varda, Salacia and Orcus. The [Gaia SSO data model](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_solar_system/ssec_dm_sso_observation.html) defines CCD residuals. The script checks the along-scan component against the tangent-plane east and north residuals. JD is epoch_utc + 2455197.5. Scan angle is degrees east of north, phase_angle in radians, ra and dec in degrees. delta is distance in au from JPL geocentric geometry corrected for Gaia’s geocentric vector. For the nine comparison bodies alone 43 au is a placeholder for the smooth correction. Within each transit n and ntotal count finite and all strips. kept/accepted use Gaia solar-fit acceptance. nclean/clean use al_pos_info = 2 and astrometric_outcome_ccd = 1. Scatter is 1.4826 × median absolute deviation in mas. A blank G is missing, never zero.
- **relative.csv** records the published relative astrometry in mas, dates as printed, and [Horizons](https://ssd.jpl.nasa.gov/horizons/) geocentric directions and distances at those dates. Transcribed inputs are [Brown et al. Table 1](https://web.gps.caltech.edu/~mbrown/papers/ps/orcus.pdf), [Proudfoot et al. Table 2](https://arxiv.org/abs/2605.28636) and [Collyer et al. Table 3](https://arxiv.org/abs/2509.02734). East already includes cos δ. The −90482 rows subtract the two [ALMA Table 1](https://arxiv.org/abs/2307.04848) coordinates, used only for checking quadrants. The first three use archive time-range midpoints and the last a representative 2457699.93569 for a combined observation. No formal uncertainties were assigned to these four rows.
- **sky.npz** contains cropped 2017 Band 7 continuum images rounded to integer µJy/beam, plus pixel size and major/minor beam FWHM in mas, beam angle, epochs and the SHA-256 of each original FITS stream. Arrays are centered on the map peaks, north up and east left. The 2016.1.00964.S ARI-L product for Varda uses MJD 57963.0962. The 2017.1.01120.S manual Salacia product spans 58078.9776–58082.0498. Predictions at 58079.01 and 58082.025 illustrate the two visits. They cannot split a combined image into exposures.
- **motion.py** holds the external elements in order JD, period in days, semimajor axis in km, eccentricity, inclination, node, argument of periapsis and mean anomaly in degrees. Evaluate at reception minus distance × 499.004784 s/au. Treat published dates as reception times, neglecting sub-two-minute clock differences against the ±3° test. Rotate from J2000 ecliptic to equatorial and project on the local sky. Fit one phase constant to each external orbit, with the larger of printed errors and 2 mas per coordinate. The sky-plane derivative design propagates three position and three velocity corrections around the sample center through the first solar tidal term. All transit votes have equal weight. A date group breaks at gaps >1 day.
- **tests.py** holds the frozen tests, **checks.py** implements retrospective stress tests and **beam.py** measures the independent maps. The Gaussian-peak response uses the stationary point reached from the brighter source, with [Holl et al. Eq. 6](https://arxiv.org/abs/2212.11971) outer and inner branches for the stellar example. The peak equation was cross-checked against [gaiamock](https://github.com/kareemelbadry/gaiamock/blob/56a0212106d0a272c94b667f917d4e1717398667/src/gaiamock/gaiamock.py#L718-L750). Long wings use βx/[1+(x/w)²]^1.35. Jackknife errors use √(N−1) times the population standard deviation of complete block deletions.

## Optional archive replay

Run `python3 obtain.py` from this directory with network access, pandas 3.1.2, requests 2.34.2 and astropy 8.0.3 in addition to the offline stack. The initial run downloads Gaia CCD tables, Horizons geometry and the ALMA products to the ignored repository-level `data/cache/`. It checks identifiers, original map hashes, cutouts and transit medians against the tracked evidence without overwriting it. A new orbit in Horizons can cause small differences. This step does not reproduce the authors’ orbit fits or ALMA visibility calibration. Relative positions and orbital elements remain literature inputs.

This work uses [ESA Gaia](https://www.cosmos.esa.int/web/gaia) data processed by the [Gaia Data Processing and Analysis Consortium](https://www.cosmos.esa.int/web/gaia/dpac/consortium), JPL Horizons and the [ALMA Science Archive](https://almascience.eso.org/). This work uses ALMA data ADS/JAO.ALMA#2016.1.00964.S and ADS/JAO.ALMA#2017.1.01120.S. ALMA is a partnership of ESO (representing its member states), NSF (USA) and NINS (Japan), together with NRC (Canada), NSTC and ASIAA (Taiwan), and KASI (Republic of Korea), in cooperation with the Republic of Chile. The Joint ALMA Observatory is operated by ESO, AUI/NRAO and NAOJ. Varda uses the [ARI-L imaging products of Massardi et al. (2021)](https://almascience.eso.org/alma-data/aril).
