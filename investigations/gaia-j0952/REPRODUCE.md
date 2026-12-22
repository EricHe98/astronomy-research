# Reproduce J0952−3827

Run from this directory in a clean Python 3.12 environment with internet access. Public requests need no keys. Use `python -m pip install -r requirements.txt` and set `OPENBLAS_NUM_THREADS` and `OMP_NUM_THREADS` to 1. Keep Python assertions enabled. Versions are those used in the analysis. A fresh checkout is the safest way to rule out old intermediate results.

## Rebuild the candidate

```sh
python search.py
python clock.py
python validate.py
python rivals.py
python rivals.py ensemble
python diagnostics.py
python physical.py
python physical.py repeat
python physical.py check
python physical.py converge
python physical.py light
python physical.py uv
python tess.py
```

1. The first command downloads Gaia DR4 per-detector photometry and epoch image windows for the selected star. It redetects individual events and solves for the period without a period argument. Expect 14 image-supported events, a winning interval near 381.859 s and a flux gain near 666. The 500 best seeds go into the cache. Run this before fitting the clock. The frozen validation and TESS functions can be imported without a fitted candidate.
2. The second fits the pulses, tests shapes and resamples time blocks. It checks the result against the original [prediction](prediction.json). That file is an input to the reserved tests. Do not regenerate it by fitting the other telescopes. Its epoch is in **TDB seconds from JD 2459000.5**, followed by interval in seconds and derivative in seconds per second. In the covariance matrices the units are 1 s, 10⁻⁵ s and 10⁻¹² s/s. The last array gives the displacements from changing eclipse shape in the same units. See `clock.distances` for the cycle convention.
3. Validation requests Gaia visit photometry, NOIRLab NSC DR2 measurements, exposure records and local stars, then Australian SkyMapper DR4 photometry. It writes `checks.csv` in the ignored cache. The [evidence file](evidence.json) includes all rows under `checks`. Check the `aper2` row for 23 exposures, six nights, scale 0.952 and jackknife error 0.188. The `Gaia-all` row must also be retained. Its fixed gain is negative. The randomized comparisons print to the console.
4. The rival search refits aliases, including steady periods, then repeats the primary clock with strict flags and the ESA error table. Diagnostics writes the event centers, field-star tests and forecast comparisons. The ensemble run refits four competing families with consistent uncertainty propagation and produces the observing timetable. The first two physical runs reproduce the initial randomized integrations. The check command compares direct quadrature over the light ratio with the analytic integral at 64 geometries per period for two noise levels. The convergence command marginalizes over light fraction and runs four higher precision designs with importance weights. These stages can take several minutes.
5. Run `physical.py light` after diagnostics and validation. It fetches the May 2026 [Montréal DA and DB tables](https://www.astro.umontreal.ca/~bergeron/CoolingModels/) and checks both hashes. The optical inputs are in [the journal](JOURNAL.md#brightness-and-orbital-motion). Verify the historical means and extinction against source 5432156408416880256 in the [Warwick table](https://warwick.ac.uk/fac/sci/physics/research/astro/research/catalogues/gaiaedr3_wd_main.fits.gz), compressed SHA-256 `34cec4e27c229c15c459554b2c0170330148c1efcbcd8a7a1c495a29de1ecf6c`. It is unnecessary to download that whole file to reproduce the fits. For SkyMapper take the clean PSF measurements for images 20180508094621, 20180507093540 and 20180507093741. The two g measurements enter as one mean. For the free-reddening fit check the recalibrated central pixel of [the IRSA dust map](https://irsa.ipac.caltech.edu/cgi-bin/DUST/nph-dust?locstr=148.226079%20-38.451840%20equ%20j2000&regSize=2).
6. Run `physical.py uv` for GALEX field AIS_438_sg23. The code checks hashes for the count, high-resolution response, sky and flag images before extraction. Use [MAST](https://mast.stsci.edu/) observation 40868 and catalog ID 6386326535160201505 to check the field and catalog comparison. The fit does not read the ultraviolet images. The four files total 16,704,475 bytes.
7. The optional TESS command retrieves only selected ranges from four large public full-frame cubes, plus position-dependent response functions and JPL Horizons spacecraft vectors. It refuses full cube transfers. The expected combined rate is **1.59 ± 1.79 electrons/s**. If a proxy drops Range headers, report this test as missing.

## Check priority and images

```sh
python -m pip install pyarrow==26.0.1
python archive.py
python decam.py get
python decam.py raw
python decam.py
python figure.py
```

PyArrow is only needed for the catalog and image work. The first two commands install it, fetch the Gaia DR4 field and cross-check the identification in the ESA Parquet archive. The field files are also used for the r-band color comparison. The files and their SHA-256 checksums are in `archive.prior_work`. We used the release’s region 9123 tables. Repeat the live SIMBAD, VSX and literature checks separately.

The [NOIRLab archive](https://astroarchive.noirlab.edu/) queries in `decam.py` select DECam object exposures public by 2026-12-22. They match raw and pipeline-calibrated frames by exposure number and prefer the v1 calibration where available. Search a bounding box, keep pointing centers within approximately 1.17° and inspect all detector rectangles. Skip a frame only when at least 60 detectors have complete footprints and the nearest bounding rectangle misses the position by over 0.002° in at least one coordinate. Missing metadata forces inspection. Verify archive MD5 on download, then use the calibrated WCS to locate the source. Budget tens of GB and several hours. Rerun an interrupted download with the same command. The photometry step requires all selected files. `partial` is a diagnostic only.

Expect 106 matching exposure numbers, 74 outside the detectors and 32 on chip. The photometry step retrieves the 32 matching data-quality masks. It checks raw and calibrated header times and flags under the target. It builds `forced.csv`, a coverage ledger, seven lists of red-filter comparison stars and `image_scores.json`. Expect 31 accepted exposures including 23 previously tested. A failed ten-star reference cut must exclude 653664 even though the calibrated measurement remains in the table. The figure requires these measurements, the 2023 calibrated exposure, the timing fits and the validation tables. To verify a cached FITS product independently, compute its MD5 and compare with the archive identifier in `image_scores.coverage`. A different archive revision needs review.

## Rebuild the search and calibration

```sh
python screen.py panel
python screen.py search
python calibrate.py all
python diagnostics.py summary
```

Use these commands in addition to the candidate run for a full replay. [The manifest](sources.csv) freezes the exact denominator and the mapping of anonymized tags to source IDs. Read the IDs as strings. The panel is separate from the southern search. The manifest retains the original acquisition groups. The two screening runs write per-source decisions under the cache, including misses. Expect 234 panel entries and 3,179 search entries. The summary combines the simulation, timing and model results into [evidence.json](evidence.json).

The CCD helper retries disconnected five-source requests in smaller groups and checks source membership. The original 69 batches cover all 3,413 source IDs in 315,642 distinct source and transit pairs. Both unusable search sources had data. An absent source on replay indicates a transfer or archive discrepancy. Inspect the named cache file and reacquire it before interpreting the screen.

Allow hours for the calculations and possibly days for fresh archive transfers. Every eligible simulated system and each of 128 timing controls gets its own period search. The code caches completed trials. Calling `calibrate.py` without `all` is a smoke test only and replaces the null summary with one row. Rerun with `all` before building the evidence file. Changing code, release, seeds or settings requires a new cache. Results can vary slightly with linear algebra libraries or archive updates.

## Provenance

- All downloads and intermediate tables stay in `data/cache/gaia-j0952/` from the repository root, ignored by Git. No raw photometry, images or spectra are versioned. The generated products in this directory are the figure and evidence. The other two data files are fixed inputs.
- SHA-256 with LF line endings for `prediction.json` is `e07a7c775055fc88c6dafe5e8511d0b65eee984e79cea23b9f3c6d2f8bad47e4`. For `sources.csv` it is `48c0fa422c8c4873eaf30ae6d85444da17721f74b0a7ab8ac70cb7b7e36493b2`.
- [ESA Gaia and DPAC](https://gea.esac.esa.int/archive/) provide DR4 epoch measurements, windows, source properties and [error coefficients](https://www.cosmos.esa.int/web/gaia/dr4-coefficients-for-photometric-error-renormalization). [NOIRLab Astro Data Lab](https://datalab.noirlab.edu/data/nsc) serves NSC DR2 photometry from DECam at the Víctor M. Blanco telescope. [ANU SkyMapper](https://skymapper.anu.edu.au/) provides its separate southern survey.
- The TESS check uses NASA mission data from [MAST](https://archive.stsci.edu/missions-and-data/tess), [flight response functions](https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/start_s0004/) and [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/). The scripts contain the queries, spacecraft identifier, cube names and checks on time conventions.
- Literature checks are dated in [the journal](JOURNAL.md#prior-work-check). Repeat those separately for priority. A numerical replay cannot certify that a result is new.

## How to read the evidence

- `inputs` records SHA-256 fingerprints of normalized tables. For Gaia sort by transit ID as text, serialize the target rows with the pinned pandas version and LF endings, and omit the index. For ground tables sort the CSV body lines and keep the header first. DataLink can return the same rows in a different order.
- `centres` gives the transit index, integer count and time residual with lower and upper limits in seconds. Reconstruct BJD TDB as 2459000.5 + (epoch + k × interval + oc) / 86400 using the first two elements of the frozen epoch vector. `diagnostics.center_check` includes both polynomial fits and all group deletions.
- Following the [AAS data guide](https://journals.aas.org/data-guide/), `figure` gives the data behind panels B–F. The fold contains seconds, percent of baseline and group-aware errors. Timing points are in the same order as `centres`, with errors including the 1 s allowance. The DECam table gives exposure identifiers, barycentric midpoints, lengths in seconds, field counts, percentages and asymmetric errors. Panel A uses `physical.derived.2`. For panel E, `figure.field` specifies the public frame, detector extension, sky position and display geometry. `figure.red` contains percentages, measurement errors, 5% calibration stress bars and forecast means and standard deviations for panel F.
- `image_scores.coverage` gives exposure numbers and archive hashes for raw, calibrated and mask products where applicable, UTC starts, chip coordinates in zero-based pixels and extraction status. In `target` and `companions`, flux 1 means the light of a magnitude 20 field star in that filter. Negative values are retained. `t` is the barycentric midpoint in TDB seconds since JD 2459000.5, `dt` is the exposure in seconds, `pred` the frozen fractional loss. `campaign` is the integer part of UTC MJD minus 0.5. The cached `forced.csv` includes both apertures on the neighbors.
- For each image reduction and aperture, `old`, `all`, `without2018` and `new` give scale tests. `transfer` and `night_floor` compare the eight extra frames against brightness levels inferred from the original 23. `new_ids` indexes the fractional predictions. The per-exposure `points` give predicted flux, predictive standard deviation including measurement error and the standardized residual. Joint scores include the shared uncertainty in brightness. `omit_2023` and `floor_omit_2023` remove the most influential new image. `r_color` compares 1194211 with every other red frame.
- `ensembles` stores epoch seconds relative to JD 2459000.5 TDB, interval in seconds, its derivative in s/s, two fractional depths, baseline loss and profile width in seconds. Covariance units are 1 s, 10⁻⁵ s, 10⁻¹² s/s, three dimensionless fractions and 1 s. Gaussian widths are standard deviations, cosine widths are half durations. `forecast` lists mean and scatter of centered log losses, per-cell gains and rejected fractions. The first two physical designs and `convergence` store numerical integration diagnostics.
- `light.solutions` contains all 80 feasibility fits. `mult` is the number of dip intervals per orbit. `drift` enables the radiation penalty. A null `av` means fitted reddening. `apparent` and `fraction` give magnitudes and star 1 light fractions in G, BP, RP, Australian g, r and far UV. `dp` is the predicted derivative of the dip **interval** in s/s. `outer` gives third-body solar mass, AU, years and timing RMS in seconds. Positive acceleration is away from us. `tide_scale` is the light-weighted sum of companion-to-star mass ratio times cubed radius in separation units times sin² inclination, before darkening coefficients.
- `light.harmonics` gives offset, cos φ, −sin φ, cos 2φ, sin 2φ in fractional loss, with 25, 35 or 45 seconds excluded on both sides of conjunction. φ is zero at the eclipse of star 1. The `sm` label here denotes Gaia’s sky mapper. `ultraviolet` contains zero-based image coordinates, radii in arcseconds, counts, background, response in seconds, rates and scatter in counts/s, and magnitudes before the aperture uncertainty.
- `timetable` contains eleven consecutive nominal dip centers near each listed time. For each family the cycle nearest the nominal prediction in its Gaussian fit is held fixed across draws. `offset_s` gives the 2.5, 16, 50, 84 and 97.5 percentiles in seconds relative to that row’s frozen BJD. `center_s` and `depth` refer to the Gaussian point fit. The same rival cycle can occur on several rows. Errors across rows are correlated. The two orbital interpretations share the bright-dip times. Longer-term light travel effects and wrong integer assignments are outside these intervals.
- Astropy iteratively converts each predicted BJD TDB to UTC at longitude −70.815°, latitude −30.165°, elevation 2,200 m, with a 1 ms numerical residual check. Future UTC assumes the available leap-second table. Earth orientation beyond the IERS table is approximate. The printed digits support phase arithmetic and do not imply millisecond predictive accuracy.

## Replay record · 22 December 2026

An isolated checkout at `9e629be` started with no archive cache. The original multi-source DataLink requests disconnected. A single-source GET recovered all 129 CCD rows, 130 image records and 129 visit records, identical to the original tables after sorting. We ran the solver without cached cycles. Its top 500, shape fits, jackknives, covariance, 14 event centers, 23 DECam measurements, validation table, period comparisons and both original physical integrations reproduced byte for byte. The fresh TESS run used a new pixel and response cache. The combined result again rounded to 1.591 ± 1.793 electrons/s. Small differences in the 103 daily summaries remained. This is a replay by the same analyst using the same code, with revised retrieval and diagnostics. Only the independent instruments supply new photons.

The full-sample replay has a different provenance. After batch requests stalled, we reran both screens from the original 69 public CCD downloads and 167 image downloads in a separate directory with no derived files. All 234 panel decisions and all 3,179 search decisions reproduced byte for byte. The timing benchmark again returned 711.27445 s. All 672 injection decisions and 128 null-search match counts agreed. Some cached period and score columns had previously been rounded. The maximum changes were 0.0000037 s in recovered interval, 0.00129 cycles in the injection error and less than 5 × 10⁻¹⁰ in null gain. No recovered cycle error exceeded 0.182, and the closest miss exceeded 63. For fresh transfers the code now retrieves five stars per request and reconstructs each manifest batch. We also redownloaded the complete 234-source panel in 47 requests plus 23 image series. All five reconstructed photometry batches and 23 image series agreed after sorting. The 234 decisions were byte-identical. Fresh transfer of the 3,179-source search sample remains unverified.

The image extension used fresh public downloads. We checked all 96 raw, calibrated and mask files again against their archive MD5 values after extraction, totaling 26,624,666,880 bytes. The seeing-scaled calibrated fit to all 31 accepted frames gives 1.127 ± 0.228. Under the extra 5% error test the 381.859 s changing model scores 3.913 on the additional exposures and 0.490 without 1194211. These are retrospective checks. No image measurement changes the original prediction.
