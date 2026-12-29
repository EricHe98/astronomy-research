# Reproduce the two-suns comparison

## Offline, no telescope access or local cache

From a clean checkout with Python 3.12 and NumPy, SciPy and Matplotlib installed, use the following commands. The replay was developed with NumPy 2.5.5, SciPy 1.18.1 and Matplotlib 3.11.2. The numerics do not require Astropy or network access.

```sh
cd investigations/two-suns
python verify.py
python figure.py
python verify.py --integrate
```

The first command verifies the two evidence hashes, remeasures individual events, repeats the timing and control comparisons, checks velocities and fits ZTF. Look for the final PASS line. The second redraws `eclipses.png`. The last also recomputes all six main integrations, at greater cost. The integrator is sensitive to roundoff over hundreds of revolutions. The check allows 0.3 seconds, well below the timing floors. All commands resolve files relative to the script. Set OPENBLAS_NUM_THREADS and OMP_NUM_THREADS to 1 for predictable run time.

### Where the numbers come from

* `timings.csv` gives the original measured delays before the retrospective two-sector correction. Add delay_s / 86400 to reference_BJD_TDB_minus2450000, then add 2450000. Cycle zero is separate for each eclipse type. Usable is the number of flux samples. A blank timing is a failed window. Empty windows between observing runs are counted by the verifier but omitted from the CSV. Errors here are local, before empirical calibration. The `fast` and `sc` entries are checks using overlapping observations.
* `evidence.npz` loads with allow_pickle=False. Suffixes 34 and 35 identify the stars. `lc` and `tess` contain the local windows and the mission endpoints. Columns are time (BJD TDB − 2450000), aperture flux and error, corrected flux and error, quality bits, quarter or sector and cadence in seconds. `lows` contains the blind-search input times and normalized low fluxes. `sc` and `fast` summarize higher-cadence timing fits with columns secondary, cycle, quarter/sector, delay and local error. These use split-sector baselines.
* `cal` holds the 360 control injections as system, sector, type, position index, center, imposed seconds, duration factor, timing error in seconds (recovered minus input), reported error and fitted depth. `fake` contains target-background insertions as system, season, type, cycle, translation index, imposed seconds, recovered minus input, reported error and imposed depth. `width` repeats those trials with one-unit profile errors. Failed fits have missing values. The offline test resamples their outcomes. Fresh insertions need the full backgrounds.
* `motion` gives the three calculations in order of no turn, relativity, and planet plus relativity. Index the remaining axes by type and cycle. Values are seconds relative to the same reference used in the CSV. `extend` continues the latter two to BJD 2461500 for the ground comparison. `shift` stores the ten orbit perturbations in sensitivity.py. The default replay uses these arrays. The full acquisition path regenerates them.
* `ztf` contains the ten reduced DR24 series. Columns are ID index in ascending order per star, filter (g/r/i = 0/1/2), reconstructed midpoint MJD UTC, HJD, exposure seconds, magnitude, magnitude error, flags, barycentric midpoint and calendar year. `ground.py` turns those into two cost comparisons. The six service IDs provide measured exposure lengths. See JOURNAL for the four nominal durations and the HJD convention test.
* `files` gives Keck observation IDs in time order. `keck` has one row per spectrum for each of planar dispersion, quadratic dispersion, broader templates and oxygen-only offset. The last dimension gives starting velocities A/B, center-of-mass velocity, internal scale, fitted velocities A/B with shared weights, ten order centers and three dispersion coefficients in km/s. The verifier checks the velocity combination, empirical external errors and published velocities. Extraction from original spectra is an optional online step.

### Optional full source rebuild

Install Astropy, Requests and PyArrow in addition to the replay packages. Use Astropy 8.0.3 and PyArrow 26.0.1 as reference versions. From the same directory run

```sh
python obtain.py lc sc controls tess fast
python reduce_data.py
```

Both write beneath the ignored repository directory `data/cache/two-suns/`. They do not replace either tracked evidence file. The second command is substantially slower than verification. It downloads spectroscopy, atmospheric and stellar models and about a gigabyte of DR24 fields. A first archival rebuild depends on each service being available. The row counts, object IDs, identities, flux flags, cadence and timestamp checks guard against silently missing files. Bulk ZTF fields are checked against the release MD5 list. A changed release should be audited before replacing evidence.

To compare a fresh rebuild to the release, use the following from the investigation directory. This also avoids relying on timestamps or ZIP container details.

```sh
python - <<'PY'
import numpy as np
from obtain import CACHE, HERE
with np.load(HERE/'evidence.npz') as a, np.load(CACHE/'evidence.npz') as b:
    assert set(a.files) == set(b.files)
    for key in sorted(a.files):
        x,y = a[key], b[key]
        if x.dtype.kind == 'U':
            np.testing.assert_array_equal(x,y)
        else:
            assert x.shape == y.shape
            np.testing.assert_array_equal(np.isfinite(x),np.isfinite(y))
            print(key, np.nanmax(abs(x-y)))
PY
```

Review discrepancies by physical units. Exposure identities and rejection decisions should agree exactly. The original frozen forecast remains in [the recorded design](https://github.com/EricHe98/astronomy-research/blob/3c90cff03f7bf560ad2ffcaae14bdd0282294b8d/investigations/two-suns/JOURNAL.md). Rebuilding now is a replay.

### Sources

[Kepler and TESS at MAST](https://archive.stsci.edu/), [SPOC target lists](https://tess.mit.edu/public/target_lists/2m/), [Keck Observatory Archive](https://koa.ipac.caltech.edu/), [PHOENIX](https://phoenix.astro.physik.uni-goettingen.de/), [ESO SkyCalc](https://www.eso.org/observing/etc/skycalc/skycalc.htm) and [IRSA ZTF DR24](https://irsa.ipac.caltech.edu/data/ZTF/docs/releases/dr24/ztf_release_notes_dr24.pdf). Kepler and TESS are NASA missions. Data from W. M. Keck Observatory and the Zwicky Transient Facility retain their original attribution and terms. See the report and journal for the source orbits, published timings and competing analyses.
