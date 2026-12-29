# Reproducing the 2M1510 orbit

Run inside `investigations/2m1510-orbit/` in a clean checkout. The offline path uses Python 3.12.14, NumPy 2.5.5, SciPy 1.18.1 and pandas 3.1.2. Add Matplotlib 3.11.2 for the figure. These are tested versions. No credentials, archive packages or cache are needed for the numerical replay.

```sh
python3 verify.py
python3 verify.py --figure /tmp/2m1510.png
```

The second command includes all the first command's checks. It rebuilds the figure using the same lag sums and night means. A Linux clean clone and the Windows extraction environment can differ in rasterization and solver rounding. Compare the numeric assertions and figure content. The forecast is never resaved by the verifier.

## Offline evidence

- [velocities.csv](velocities.csv) contains one row per ESO red product including two control coadds. `start` is MJD UTC, `seconds` is integrated exposure, and `bjd` is mid-exposure BJD TDB **minus 2,400,000**. Use the latter directly with the orbital code. `split` is the unsigned km/s separation, `red_blue` the redder to bluer line strength ratio and `center` an arbitrary template lag in km/s, unsuitable for absolute velocities. `blue` and `red` are splits in shorter and longer red-arm intervals. `prox`, `narrow` and `broad` vary the reference or rotation kernel. `snr` is a preprocessing diagnostic. The keys are unique ESO product IDs. Raw inputs are linked by `raw`.
- [correlations.npz](correlations.npz) stores product IDs, cross-correlations `xy` (product × template × wavelength group × lag) and template autocorrelations `tt` (last three axes). Lags are −110…110 km/s. Order is Wolf 359, Proxima, narrower Wolf, broader Wolf. [lines.py](lines.py) replays every separation without consulting the timing. This is the first offline stage. Recreating the lag sums themselves requires the spectra.
- [injections.csv](injections.csv) gives all outcomes in km/s. `index` is the zero-based product row. Offline verification checks dispositions. Repeating the injections requires the original structured backgrounds. The two wide coadds share a night.
- [forecast.json](forecast.json) is the locked audit record. Each model stores its period, periastron epoch, eccentricity, angle in degrees, summed semi-amplitude and angle rate in arcsec/year. [forecast.py](forecast.py) propagates the early parameter covariance to a 13×13 prediction covariance for each fitted clock. [verify.py](verify.py) compares against the locked numbers before scoring. It contains the published comparison data (Triaud Table S2 and differences from Baycroft Tables 2–3). [orbit.py](orbit.py) and [physics.py](physics.py) fit the full orbit, aliases, season and model sensitivities. [figure.py](figure.py) plots the evidence.

- [sky.npz](sky.npz) contains the Gaia DR4 transit summaries for AB and the wide C and a 21 × 21 pixel ESO MUSE white-light stamp. Columns for each star are barycentric JD TCB − 2,400,000, scan angle in degrees east of north, along-scan parallax factor, median position and working error (mas), count of accepted AF samples, then the all-valid median and error. Use at least three accepted samples. The sensitivity run also admits visits with only three or more valid AF measurements. [sky.py](sky.py) implements the independent, retrospective companion tests.

[polar.py](polar.py) replays the two selected planet examples from the same velocities and Gaia visits. The default verifier also simulates a massless companion and checks the eclipse anchors, orbit hierarchy and fit scores. To repeat only this retrospective experiment with four times the circular phase sampling and tighter integration tolerances, run

```sh
python3 -c "from verify import data; from physics import nights; import polar; polar.check(*nights(data()), count=64, tol=2e-12)"
```

[eclipses.py](eclipses.py) tests the predicted timing departures on TESS sectors 11, 38 and 65 and checks the sector 91 gap. Run `python3 eclipses.py` for this part alone. The default verifier includes the control injections, event profiles and comparisons with and without the ground anchor. In [eclipses.npz](eclipses.npz), suffixes give eclipse cycle. `t` is minutes from the published line, `corr` the applied barycentric adjustment in seconds, `offset` the displacement in ten-hour blocks and `y` the relative flux by extraction, block and cadence. Extraction order is Gaussian, aperture, then TGLC for sector 11. Block zero is the event, followed by sixteen controls. Cycle 135 has only times and corrections.

## Optional public archive replay

Add Astropy 8.0.3 and requests 2.34.2. The offline commands above do not import [archive.py](archive.py). The following commands use the network on a fresh checkout and write only to the ignored repository cache under `data/cache/2m1510/`.

```sh
python3 lines.py
python3 forecast.py
python3 sky.py
python3 eclipses.py --archive
```

The fourth command compares a new extraction with the offline blocks. It downloads [MAST TESSCut](https://mast.stsci.edu/tesscut/) 11-pixel squares centered at 227.6988°, −28.3051° and the sector 11 [TGLC](https://archive.stsci.edu/hlsp/tglc) product for Gaia 6212595980928732032. Each `hash` in the compact archive is keyed by **sector**. SHA-256 covers TIME, TIMECORR, QUALITY and FLUX followed in sector 11 by TGLC cal_psf_flux, cal_aper_flux and TGLC_flags. Cast to little-endian float64 with canonical NaNs in C order. This avoids hashing volatile FITS metadata.

The third command refetches Gaia DR4 epoch astrometry for 6212595980928732032 and 6212595980924278144 from [ESA](https://gea.esac.esa.int/archive/), including flagged CCDs, and [ESO MUSE ADP.2021-07-26T20:53:10.901](https://dataportal.eso.org/dataPortal/file/ADP.2021-07-26T20:53:10.901). It rebuilds the transit arrays and image in the cache and compares them with the committed values.

The first downloads the 34 ESO [UVES](https://archive.eso.org/scienceportal/home) red products and two standards, checks IDs and array hashes, remeasures every exposure, compares correlation arrays and repeats 456 injections. The second independently regenerates the forecast in the cache from the saved early measurements and ESO metadata. No science outcome is withheld on a modern replay. For the actual development sequence see [b9f22ad](https://github.com/EricHe98/astronomy-research/commit/b9f22ad) and [66b82cd](https://github.com/EricHe98/astronomy-research/commit/66b82cd).

The exact ObsCore request is in `archive.roster`. The programs are 299.C-5046(A), 2100.C-5024(A), 0103.C-0042(A/B) and 111.24ZA.001. To audit all 72 raw arm records use [ESO TAP](https://archive.eso.org/tap_obs/sync) with the same sky box in `dbo.raw` using `ra, dec`, `instrument='UVES'` and `dp_cat='SCIENCE'`. The two archived standards are CN Leo and Proxima Cen. IDs and digests are in `lines.py`. SHA-256 covers the concatenated WAVE, FLUX_REDUCED and ERR_REDUCED arrays cast to little-endian float64 in that order. Dates, coordinates and identity are checked separately. The fixed roster intentionally stops on a changed release.

## Numerical conventions

Resample in log wavelength at 1 km/s. Smooth the continuum over 90 samples with two masking passes, downweight very noisy regions, remove a 32-sample smooth trend and bound normalized residuals to ±1.5. Cross-correlate 7000–7140, 7390–7500, 7740–8070, 8340–8580 and 8610–8890 Å. Strong telluric regions and the discovery Na doublet are outside these intervals. The first three and last two give separate checks. Shift the reference, broaden with a linear limb-darkening kernel (coefficient 0.6), and search the two lags jointly as in [Zucker & Mazeh 1994](https://doi.org/10.1086/173605). Optimize the sum of the two cross-correlations divided by the predicted template norm, using a stationary autocorrelation approximation at window edges. Try a 1 km/s grid, then refine the center, separation (0–46 km/s) and line ratio (0.6–1/0.6) with cubic interpolation. These scores are not pixel likelihoods.

Exposure times are midpoint approximations. For AB the start-to-end velocity change reaches 0.393 km/s. Averaging the fitted velocities at 31 points per exposure changes the midpoint prediction by <0.0002 km/s. Slit centering, blended profiles and template mismatch dominate. No correction based on timing residuals was applied.
