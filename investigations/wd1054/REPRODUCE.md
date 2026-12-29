# Replay the WD 1054−226 timing test

From the repository root in a clean clone, enter `investigations/wd1054`. Use Python 3.12 with NumPy, SciPy, Astropy and Matplotlib. Tested on Linux with NumPy 2.5.5, SciPy 1.18.1, Astropy 8.0.3 and Matplotlib 3.11.2. No archive cache, network, Pandas or Requests needed for these commands.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python3 verify.py
python3 figure.py
git diff --check
```

The verifier repeats the period-blind WD 1856 test, noise injections, through-time forecasts, control-star reductions, alias searches and intact-clock simulations. The verifier also prints the retrospective 130-harmonic comparison (`clock.harmonic_check`) and opposite-sign drift solutions with the last-season prediction (`aliases.drift_test`). The figure shows the original fixed-clock comparison. For an individual stage use `python3 predict.py early`, `later` or `final`. The timestamps, not the order of lines in the figure, determine each fit.

## Evidence and split

* [Choice and design](JOURNAL.md) at `9c1d05d`. Calibration locked in `41d621b`, signed forecasts in `b569ce8`, four-sector rivals in `74f4df5`, ground test in `f2c25a9`. These commits document our order of analysis. The public observations and published summaries already existed.
* `bench.npz`, `early.npz`, `later.npz` and `final.npz` have numeric sector keys. Each row contains BTJD (BJD TDB − 2457000), corrected flux and uncertainty. Science sectors also include simple aperture flux and uncertainty and aperture sky background, in electrons/s. Use `mN` for the original row count, cadence in days, CROWDSAP and FLFRCSAP, `shaN` for the hash of the pre-cut science columns in `obtain.get` (little-endian float64). No raw images.
* `checks.npz` holds fast-stream sufficient statistics by sector (time relative to BJD 2459000, cosine/sine fractional losses, normalized weight, component error), raw array digests, coverage, Gaia transit IDs and G series (relative BJD TDB, original Gaia TCB days from JD 2455197.5, sample count, flux and error). Reconstructing the individual 20 s cadences requires archive access.
* `sinistro.npz` preserves one row per LCO frame, keyed by numeric archive ID with instrument, site, observing date, duration in seconds, mid-exposure BJD TDB − 2459000, status and flux/error pairs (6″ then 4″, counts) for the Gaia IDs in `sources`, target first. Missing measurements are NaN. `ground.reduce` returns time, fractional loss, error, duration, visit and season indices and the exact input row number. `sha` hashes the ordered binary SHA-256 digests of the original FITS headers and catalog bytes (headers alone for unsolved frames without CAT).
* `clock.py` measures per-cycle coefficients. `predict.py` implements the signed test and the fixed-amplitude search. `ground.py` performs ensemble photometry and the matched-coverage test. `aliases.py` profiles changing amplitudes and competing clocks. `verify.py` prints the failed tests as well.

## Optional public archive rebuild

This overwrites local derived arrays. Use a disposable worktree. Install Pandas and Requests too. Allow several GB of local cache for LCO, which requires thousands of HTTP ranges. The download uses five workers and keeps temporary URLs out of Git. No credentials needed.

```sh
python3 obtain.py bench
python3 obtain.py early
python3 obtain.py later
python3 obtain.py final
python3 obtain.py checks
python3 lco.py
python3 catalogs.py
python3 verify.py
```

The exact [TESS SPOC](https://archive.stsci.edu/missions-and-data/tess) filenames and public S3 paths are in `obtain.py`. Credit NASA, the TESS team, SPOC and MAST. The integrations approximate the exposure response as a rectangle of the nominal cadence. Gaia DR4 positions and G measurements come from the [ESA archive](https://gea.esac.esa.int/archive/), credit ESA/Gaia and DPAC. The cone ADQL is `catalogs.QUERY`. Use only the target and eight listed references for the ground comparison. The auxiliary Gaia transit check requests VALID_DATA=false, admits all 105 finite G records and gives an optimistic unclustered scale.

[Las Cumbres Observatory](https://archive.lco.global/) programs IAC2022B-002, IAC2022B-004, IAC2023B-003, -006 and -007, IAC2024A-005 and IAC2025A-010. Credit the observers, LCO network and [BANZAI reduction team](https://lco.global/documentation/data/BANZAIpipeline/). Query LP 849-31, RLEVEL 91, 2022-12-01 through 2025-07-01 with exact IDs in the ledger. [CAT aperture definitions](https://lco.global/documentation/data/sep-catalog-headers/). We read the source tables in the reduced products, not aperture sums from an independent pixel reduction. DATE-OBS is UTC start, checked against archive metadata. Add half EXPTIME, convert to TDB, add light travel time at the site with Astropy's built-in ephemeris. The same site coordinates for nearby telescopes and fixed direction for the timing correction cost well below 0.1 s. Proper motion is included separately for source matching. The archive and time tables can change. Inspect differences in product identities and hashes before comparing any regenerated fits.
