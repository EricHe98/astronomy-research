# Reproduce J0952−3827

Run from this directory in a clean Python 3.12 environment with internet access. Public requests need no keys. Use `python -m pip install -r requirements.txt` and set `OPENBLAS_NUM_THREADS` and `OMP_NUM_THREADS` to 1. Keep Python assertions enabled. Versions are those used in the analysis. A fresh checkout is the safest way to rule out old intermediate results.

## Rebuild the candidate

```sh
python search.py
python clock.py
python validate.py
python rivals.py
python diagnostics.py
python physical.py
python physical.py repeat
python figure.py
python tess.py
```

1. The first command downloads the Gaia DR4 per-detector batch and epoch image windows for the selected star. It redetects individual events and solves for the period without a period argument. Expect 14 image-supported events, a winning interval near 381.859 s and a flux gain near 666. The 500 best seeds go into the cache. Run this before importing the timing modules.
2. The second fits the pulses, tests shapes and resamples time blocks. It checks the result against the original [prediction](prediction.json). That file is an input to the reserved tests. Do not regenerate it by fitting the other telescopes. Its epoch is in **TDB seconds from JD 2459000.5**, followed by interval in seconds and derivative in seconds per second. In the covariance matrices the units are 1 s, 10⁻⁵ s and 10⁻¹² s/s. The last array gives the displacements from changing eclipse shape in the same units. See `clock.distances` for the cycle convention.
3. Validation requests Gaia visit photometry, NOIRLab NSC DR2 measurements, exposure records and local stars, then Australian SkyMapper DR4 photometry. It writes [all tests](checks.csv). Check the `aper2` row for 23 exposures, six nights, scale 0.952 and jackknife error 0.188. The `Gaia-all` row must also be retained. Its fixed gain is negative. The randomized comparisons print to the console.
4. The rival search refits aliases, including steady periods, then repeats the primary clock with strict flags and the ESA error table. Diagnostics writes the event centers, field-star tests and forecast comparisons. The physical runs use two independent scrambled Sobol designs. The second is a numerical convergence check. These stages can take several minutes.
5. The figure uses the diagnostics and validation caches. The optional TESS command retrieves only selected ranges from four large public full-frame cubes, plus position-dependent response functions and JPL Horizons spacecraft vectors. It refuses full cube transfers. The expected combined rate is **1.59 ± 1.79 electrons/s**. If a proxy drops Range headers, report this test as missing.

## Rebuild the search and calibration

```sh
python screen.py panel
python screen.py search
python calibrate.py all
python diagnostics.py summary
```

Use these commands in addition to the candidate run for a full replay. [The manifest](sources.csv) freezes the exact denominator and the mapping of anonymized tags to source IDs. Read the IDs as strings. The panel is separate from the southern search. The manifest retains the original acquisition groups. The two screening runs write per-source decisions under the cache, including misses. Expect 234 panel entries and 3,179 search entries. The summary combines the simulation, timing and model results into [evidence.json](evidence.json).

Allow several hours for the full run. Every eligible simulated system and each of 128 timing controls gets its own period search. The code caches completed trials. Calling `calibrate.py` without `all` is a smoke test only and replaces the null summary with one row. Rerun with `all` before building the evidence file. Changing code, release, seeds or settings requires a new cache. Results can vary slightly with linear algebra libraries or archive updates.

## Provenance

- All downloads and intermediate tables stay in `data/cache/gaia-j0952/` from the repository root, ignored by Git. No raw photometry, images or spectra are versioned. The three generated products in this directory are the figure, checks and evidence. The other two data files are the fixed inputs.
- SHA-256 with LF line endings for `prediction.json` is `e07a7c775055fc88c6dafe5e8511d0b65eee984e79cea23b9f3c6d2f8bad47e4`. For `sources.csv` it is `48c0fa422c8c4873eaf30ae6d85444da17721f74b0a7ab8ac70cb7b7e36493b2`.
- [ESA Gaia and DPAC](https://gea.esac.esa.int/archive/) provide DR4 epoch measurements, windows, source properties and [error coefficients](https://www.cosmos.esa.int/web/gaia/dr4-coefficients-for-photometric-error-renormalization). [NOIRLab Astro Data Lab](https://datalab.noirlab.edu/data/nsc) serves NSC DR2 photometry from DECam at the Víctor M. Blanco telescope. [ANU SkyMapper](https://skymapper.anu.edu.au/) provides its separate southern survey.
- The TESS check uses NASA mission data from [MAST](https://archive.stsci.edu/missions-and-data/tess), [flight response functions](https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/start_s0004/) and [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/). The scripts contain the queries, spacecraft identifier, cube names and checks on time conventions.
- Literature checks are dated in [the journal](JOURNAL.md#prior-work-check). Repeat those separately for priority. A numerical replay cannot certify that a result is new.
