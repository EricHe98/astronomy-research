# Reproduce J0952−3827

## Quick offline check

From the public repository root, use Python 3.12 and NumPy. Only the optional chart requires Matplotlib. Choose a new output path for it.

```sh
python3 investigations/gaia-j0952/verify.py
cd investigations/gaia-j0952
python3 verify.py --figure /tmp/j0952-check.png
```

Keep assertions enabled. The default path uses only NumPy and the standard library. The optional figure shows the Gaia timing residuals and 80 La Silla frames. It is separate from the illustrated report. [CI](../../.github/workflows/j0952.yml) runs both working directories with Python network sockets blocked.

* [The verifier](verify.py) authenticates the prediction and every [reduced array](readings.npz), including its name, little-endian dtype and shape. The Gaia arrays give seconds TDB from JD 2459000.5, unclipped fractional loss, uncertainty, zero-based visit index and detector. The 223 BP/RP rows add campaign and band labels. The La Silla arrays give Gaia identifiers and median-normalized fluxes and errors for 193 stars × 80 frames. The two delay vectors store the difference in seconds between the barycentric and CTIO UTC clocks, each measured from MJD 59000 in its respective time scale.
* It refits the 14 dip centers, recomputes all four clipped and raw Gaussian costs, checks every possible endpoint cycle count from 120 to 10,800 s, and backcasts the 2010 event. No steady solution fits all centers within 15 s. Short aliases enter at 20 s. It also reproduces the failed color check, the comparison-star floor, the 23 catalog and 31 forced DECam measurements, April 2023 leverage, conditional gravitational-wave and eclipse scales, and the 44 frozen, joint and rival predictions.
* The starting points are reduced data and previously chosen visits, clock solutions and rival parameters. This does not rediscover the sample, repeat the full alias likelihood integration or search for third bodies. Site delays come from the archive pipeline. Recomputing the 44 conversions checks their application without independently deriving Earth's orbit. The 2023 color comparison uses the stored blue-star summary.
* After the full archive workflow below, use `python3 verify.py --archive` to re-extract the Gaia readings, comparison curves and site delays and compare them numerically, or `python3 verify.py --export /tmp/j0952-rows.npz` to regenerate the bundle. These paths require the archive dependencies and original WFI frames. Archive regeneration may differ in the least significant digits across library versions. The digest guards the distributed values.

### Regenerate Figure 3 offline

From the repository root, run `python3 investigations/gaia-j0952/figure3.py` with NumPy and Matplotlib installed. It overwrites [Figure 3](figures/fig3_rats_2010.png) using [prediction.json](prediction.json) and the `rats.photometry.sky_primary` results in [evidence.json](evidence.json).

Panel A places each point halfway through its UTC exposure. The bands span the actual shutter intervals. For selection and folding, use the archived barycentric midpoints and the frozen Gaia phase law. Averaging the exposure-integrated profile over the shared timing uncertainty predicts more than 8% loss on frames 1, 5, 38, 42, 46, 50, 54, 58, 62 and 66. Panel B averages the model curves over the 80 recorded durations at each offset. Neither curve uses a La Silla fit.

Panel C uses all 80 exposures for each star. Fit a constant, a linear trend and a scale multiplying the timing-averaged dimming by weighted least squares. Divide the scale by the largest of its formal error, residual-inflated error, 960 s block jackknife error and the common comparison-star scatter floor. The script checks the same rule against all 194 archived scores. The offline verifier above independently refits the target and the 193 comparison light curves using the reduced measurements.

### Regenerate Figure 4 offline

From the repository root, run `python3 investigations/gaia-j0952/figure4.py` with NumPy and Matplotlib installed. This overwrites [Figure 4](figures/fig4_timing.png). The separate `figure.py` builds the older composite, `eclipses.png`.

The blue curve inverts the phase law in `clock.distances` using only [prediction.json](prediction.json). At assigned cycle *k*, subtract the constant reference time *E + kP* from each observed or predicted arrival. The ±1σ band uses `verify.forecast_error`, which combines the largest projected variance with the squared maximum shift from changing the eclipse shape. It assumes the adopted cycle counts.

`verify.centers` fits the dashed line to the 14 Gaia midpoints in [evidence.json](evidence.json). Both RMS values use inverse-variance weights with the 1 s Gaia allowance. The La Silla diamond represents one epoch with 2 s extraction and 5 s clock errors in quadrature. At cycle −570363 the observed O−C is −460.966 s and the Gaia brightness prediction is −459.466 s, a 1.50 s early arrival.

The linear midpoint fit predicts the assigned eclipse 418.84 s late. Its nearest eclipse, one cycle earlier, is 36.98 s late. The 153–154 s early prediction in the journal comes from a different constant-period model fitted to brightness.

### Regenerate Figure 7 offline

From the repository root, run `python3 investigations/gaia-j0952/figure7.py` with Matplotlib installed. This overwrites [Figure 7](figures/fig7_lisa.png).

The repository did not include numerical samples for the LISA sensitivity curve or the two comparison systems. The script uses the [archived chart](figures/lisa_panel.png) from the [original Figure 6](https://github.com/EricHe98/astronomy-research/blob/fbbbc18f5d3ea80838c994ea84c2c513cae9d216/investigations/gaia-j0952/figures/fig6_timing_lisa.png) at native resolution. It adds the title and sensitivity annotation and updates the J0651 label while preserving the curve and all three strain markers.

## Full archive setup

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
python physical.py spin
python tess.py
```

1. The first command downloads Gaia DR4 per-detector photometry and epoch image windows for the selected star. It redetects individual events and solves for the period without a period argument. Expect 14 image-supported events, a winning interval near 381.859 s and a flux gain near 666. The 500 best seeds go into the cache. Run this before fitting the clock. The frozen validation and TESS functions can be imported without a fitted candidate.
2. The second fits the pulses, tests shapes and resamples time blocks. It checks the result against the original [prediction](prediction.json). That file is an input to the reserved tests. Do not regenerate it by fitting the other telescopes. Its epoch is in **TDB seconds from JD 2459000.5**, followed by interval in seconds and derivative in seconds per second. In the covariance matrices the units are 1 s, 10⁻⁵ s and 10⁻¹² s/s. The last array gives the displacements from changing eclipse shape in the same units. See `clock.distances` for the cycle convention.
3. Validation requests Gaia visit photometry, NOIRLab NSC DR2 measurements, exposure records and local stars, then Australian SkyMapper DR4 photometry. It writes `checks.csv` in the ignored cache. The [evidence file](evidence.json) includes all rows under `checks`. Check the `aper2` row for 23 exposures, six nights, scale 0.952 and jackknife error 0.188. The `Gaia-all` row must also be retained. Its fixed gain is negative. The randomized comparisons print to the console.
4. The rival search refits aliases, including steady periods, then repeats the primary clock with strict flags and the ESA error table. Diagnostics writes the event centers, field-star tests and forecast comparisons. The ensemble run refits four competing families with consistent uncertainty propagation and produces the observing timetable. The first two physical runs reproduce the initial randomized integrations. The check command compares direct quadrature over the light ratio with the analytic integral at 64 geometries per period for two noise levels. The convergence command marginalizes over light fraction and runs four higher precision designs with importance weights. These stages can take several minutes.
5. Run `physical.py light` after diagnostics and validation. It fetches the May 2026 [Montréal DA and DB tables](https://www.astro.umontreal.ca/~bergeron/CoolingModels/) and checks both hashes. The optical inputs are in [the journal](JOURNAL.md#brightness-and-orbital-motion). Verify the historical means and extinction against source 5432156408416880256 in the [Warwick table](https://warwick.ac.uk/fac/sci/physics/research/astro/research/catalogues/gaiaedr3_wd_main.fits.gz), compressed SHA-256 `34cec4e27c229c15c459554b2c0170330148c1efcbcd8a7a1c495a29de1ecf6c`. It is unnecessary to download that whole file to reproduce the fits. For SkyMapper take the clean PSF measurements for images 20180508094621, 20180507093540 and 20180507093741. The two g measurements enter as one mean. For the free-reddening fit check the recalibrated central pixel of [the IRSA dust map](https://irsa.ipac.caltech.edu/cgi-bin/DUST/nph-dust?locstr=148.226079%20-38.451840%20equ%20j2000&regSize=2).
6. Run `physical.py uv` for GALEX field AIS_438_sg23. The code checks hashes for the count, high-resolution response, sky and flag images before extraction. Use [MAST](https://mast.stsci.edu/) observation 40868 and catalog ID 6386326535160201505 to check the field and catalog comparison. The fit does not read the ultraviolet images. The four files total 16,704,475 bytes.
7. Run `physical.py spin` to check the accretion alternative. This fetches two [HEASARC](https://heasarc.gsfc.nasa.gov/docs/srg/erosita/archive/) catalog cones per field and eight compressed eRASS1 files totaling 697,184,742 bytes. The pinned hashes in `archive.xray_file` cover both fields’ upper-limit tables and J0952’s images and exposure maps. The HEALPix indices use ICRS, nested order and nside 65,536. Expect 40472719307 at the target. The program recomputes the 99.87% limits from the counts and sky, checks the confusion flag and requires a detection at EX Hya. Rerun the same command after a failed transfer. The three-survey endpoint did not respond, so this test uses only the first survey.
8. The optional TESS command retrieves only selected ranges from four large public full-frame cubes, plus position-dependent response functions and JPL Horizons spacecraft vectors. It refuses full cube transfers. The expected combined rate is **1.59 ± 1.79 electrons/s**. If a proxy drops Range headers, report this test as missing.

## Check priority and images

```sh
python -m pip install pyarrow==26.0.1
python archive.py
python decam.py get
python decam.py raw
python decam.py
python archive.py wfi
python validate.py wfi
python validate.py wfi target
python diagnostics.py wfi
python diagnostics.py locate
python diagnostics.py locate target
python diagnostics.py triple
python diagnostics.py positions
python figure.py
```

PyArrow is only needed for the catalog and image work. The first two commands install it, fetch the Gaia DR4 field and cross-check the identification in the ESA Parquet archive. The field files are also used for the r-band color comparison. The files and their SHA-256 checksums are in `archive.prior_work`. We used the release’s region 9123 tables, including XpSummary for the number of useful spectral coefficients. Repeat the live SIMBAD, VSX and literature checks separately.

### Repeat the bibliography check

On 22 December 2026 we used [SIMBAD TAP at IDIA](https://simbad.idia.ac.za/simbad/sim-tap). Submit this ADQL to the synchronous endpoint with `REQUEST=doQuery`, `LANG=ADQL` and `FORMAT=csv`. Expect one source on two rows, once per reference. A later query can legitimately add papers. The same service recovered Algol and the DR2 and DR3 identifiers.

```sql
SELECT b.main_id, b.ra, b.dec, b.otype, b.nbref, r.bibcode
FROM basic AS b
LEFT JOIN has_ref AS h ON h.oidref = b.oid
LEFT JOIN ref AS r ON r.oidbib = h.oidbibref
WHERE 1 = CONTAINS(POINT('ICRS',b.ra,b.dec),
                   CIRCLE('ICRS',148.226079,-38.451840,10.0/3600.0))
```

Match Gaia identifier 5432156408416880256 in [the DR2 white dwarf table](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/MNRAS/482/4570/gaia2wd&-c=148.226079%20-38.451840&-c.rs=10&-out.all=1) and [the EDR3 table](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/MNRAS/508/3877/maincat&-c=148.226079%20-38.451840&-c.rs=10&-out.all=1). Read `Pwd`, `TeffH`, `MassH` and their available errors. The separations are those reported by the 10″ VizieR queries.

### Image and timing checks

The WFI step uses [ESO's raw archive](https://archive.eso.org/tap_obs/examples/) and needs GNU `gzip` with support for Unix compress files. Use `gzip` on PATH or the bundled copy in Git for Windows. Downloading requires no account for this public programme. Run `python archive.py wfi` again to resume a transfer. The code checks the ordered exposure list and the FITS checksum and data sum of every HDU, then caches chip 8. The 100 observations comprise 80 White frames on the field, five twilight flats, five screen flats and ten biases. Use a fresh cache to verify downloads again. The three single-filter images are excluded as [specified before extraction](JOURNAL.md#a-prediction-for-the-rapid-temporal-survey).

Run `python validate.py wfi` **before** `python validate.py wfi target`. The first pass omits the target aperture, saves each control fit and runs the injections. The second checks those control results, applies the identical photometry to J0952 and writes `wfi/test.json`. The field stars come from the same ESA region as the priority check. The comparison with the four Gaia models also requires `python rivals.py ensemble`. Run `python diagnostics.py wfi` after those tests and before making the figure. It reads the 14 Gaia centers, evaluates the steady-clock bounds and recomputes the predictive mixtures, including both convergence runs. Expect 80 retained frames, 193 control stars, 145 aligned recoveries, scale 1.418, block error 0.363 and a nominal changing-minus-steady score difference near 35.17. This step may take several minutes.

The retrospective regression checks require the nearby steady cosine campaign score at zero jitter to be within 0.5 of 40.87 and the 1,154 s steady family with 15 s jitter to be within 0.5 of 3.97. The reference run gives 41.04 and 3.98. For a higher-resolution check of the first cell, repeat `wfi_predict` with power 14 and (integration, pilot) seeds (239, 10578) and (587, 10926). We isolated `local/cos_campaign` at zero jitter and obtained 41.0398 and 41.0449.

For the clock check, compare archived `exp_start` with `date_obs`, then subtract Astropy’s apparent sidereal time at each `DATE-OBS` and `ESO TEL GEOLON` from primary header `LST` in seconds.

Run the two `locate` steps in order. The first calibrates simulated blends in 193 field stars. The second repeats those controls before measuring the missing light. The `triple` step needs the stellar fits, Gaia centers, DECam and WFI results. Run `positions` last. It retrieves Gaia DR4 EPOCH_ASTROMETRY for J0952 and 64 controls and checks the published solutions. A clean run should yield 1,017 accepted positions for J0952 and the offsets in the [research record](JOURNAL.md#which-star-loses-light).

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

- Downloads and intermediate tables stay in the ignored `data/cache/gaia-j0952/` directory. The fixed prediction and source list are inputs. The tracked derived products are the report figure, `evidence.json` and the reduced arrays in `readings.npz`. Original archive photometry, images and spectra stay outside Git.
- SHA-256 with LF line endings for `prediction.json` is `e07a7c775055fc88c6dafe5e8511d0b65eee984e79cea23b9f3c6d2f8bad47e4`. For `sources.csv` it is `48c0fa422c8c4873eaf30ae6d85444da17721f74b0a7ab8ac70cb7b7e36493b2`.
- [ESA Gaia and DPAC](https://gea.esac.esa.int/archive/) provide DR4 epoch measurements, windows, source properties and [error coefficients](https://www.cosmos.esa.int/web/gaia/dr4-coefficients-for-photometric-error-renormalization). [NOIRLab Astro Data Lab](https://datalab.noirlab.edu/data/nsc) serves NSC DR2 photometry from DECam at the Víctor M. Blanco telescope. [ANU SkyMapper](https://skymapper.anu.edu.au/) provides its separate southern survey.
- The TESS check uses NASA mission data from [MAST](https://archive.stsci.edu/missions-and-data/tess), [flight response functions](https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/start_s0004/) and [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/). The scripts contain the queries, spacecraft identifier, cube names and checks on time conventions.
- The X-ray comparison uses the German eROSITA consortium’s [eRASS1 public release](https://erosita.mpe.mpg.de/dr1/AllSkySurveyData_dr1/) from the SRG mission, retrieved from [NASA HEASARC](https://heasarc.gsfc.nasa.gov/FTP/srg/data/erosita/erass1/obs/). The catalog queries use ERASS1MAIN and ERASS1HARD. The flux bounds follow [Tubín-Arenas et al.](https://arxiv.org/abs/2401.17305).
- Literature checks are dated in [the journal](JOURNAL.md#prior-work-check). Repeat those separately for priority. A numerical replay cannot certify that a result is new.

## How to read the evidence

- `inputs` records SHA-256 fingerprints of normalized tables. For Gaia sort by transit ID as text, serialize the target rows with the pinned pandas version and LF endings, and omit the index. For ground tables sort the CSV body lines and keep the header first. DataLink can return the same rows in a different order.
- `centres` gives the transit index, integer count and time residual with lower and upper limits in seconds. Reconstruct BJD TDB as 2459000.5 + (epoch + k × interval + oc) / 86400 using the first two elements of the frozen epoch vector. `diagnostics.center_check` includes both polynomial fits and all group deletions.
- Following the [AAS data guide](https://journals.aas.org/data-guide/), `figure` gives the data behind panels B–G. The fold contains seconds, percent of baseline and group-aware errors. Timing points are in the same order as `centres`, with errors including the 1 s allowance. The DECam table gives exposure identifiers, barycentric midpoints, lengths in seconds, field counts, percentages and asymmetric errors. Panel A uses `physical.derived.2`. Panel C uses `figure.rats` for raw relative light and error bars in percent, a highlight flag and two model means with their standard deviations. Each mean has a fitted linear baseline for display. The bars show marginal predictive spread with that baseline fixed. For panel F, `figure.field` specifies the public frame, detector extension, sky position and display geometry. `figure.red` contains percentages, measurement errors, 5% calibration stress bars and forecast means and standard deviations for panel G.
- `rats.photometry.sky_primary.table` contains all 80 measurements. `i` is ESO's sequence number, `date` is the UTC start, `t` is midpoint BJD TDB in seconds from JD 2459000.5, `dt` is duration in seconds, `pred` is the fixed fractional dimming, and `relative` and `err` are in units of the median response-corrected flux. `phase` is seconds from the nearest predicted dip. `digest` is the SHA-256 of the compressed original. `calibration` identifies all 20 auxiliary exposures. `control` gives the individual comparison scores.
- `rats.checks` records the full steady-spacing test, alternative counts, cadence effects, depth contrast and third-body examples. In `rats.forecast`, keys like `15_1_1.5` mean timing jitter in seconds, response multiplier and error multiplier. `gain` is twice the log predictive likelihood ratio and `ess` the inverse sum of squared normalized weights. The 2010 comparison stands on its own. The original DECam forecast uses the same Gaia models and a different integration method.
- `rats.integration` records separate pilot and integration seeds and the two smaller runs’ per-component gains. Compare these with `rats.forecast.<family>.blocks.<shape_covariance>.case` at 4,096 points per proposal. Each block’s `arrival` gives fixed-shape quadrature at two resolutions, the peak and the full fit’s weighted mean arrival shift. The quadrature checks where to look for modes. Its score need not match the full integral.
- `localization` lists WFI control IDs, positions of the missing light in arcseconds east and north, and both time trends. Offsets are indexed by injected separation in the two coordinates. Motion arrays end with the target.
- `triple.fields` describes each row. Periods are in years, lengths in AU, masses in Suns and delays in seconds. The delay terms multiply 1 − cos(ωt) and sin(ωt) − ωt. A positive step moves the negative 2010 cycle number toward zero. Each third-light example gives costs for G, BP and RP shares in that order. Columns give Gaia, WFI, DECam and DECam with a 5% floor.
- `astrometry` gives all position tests. Angles and errors are in milliarcseconds. Wobble rows identify radius in AU, mass in Suns and count step, then report changes in χ² at the best, median and worst node angles. Position controls include the failed sparse case.
- `image_scores.coverage` gives exposure numbers and archive hashes for raw, calibrated and mask products where applicable, UTC starts, chip coordinates in zero-based pixels and extraction status. In `target` and `companions`, flux 1 means the light of a magnitude 20 field star in that filter. Negative values are retained. `t` is the barycentric midpoint in TDB seconds since JD 2459000.5, `dt` is the exposure in seconds, `pred` the frozen fractional loss. `campaign` is the integer part of UTC MJD minus 0.5. The cached `forced.csv` includes both apertures on the neighbors.
- For each image reduction and aperture, `old`, `all`, `without2018` and `new` give scale tests. `transfer` and `night_floor` compare the eight extra frames against brightness levels inferred from the original 23. `new_ids` indexes the fractional predictions. The per-exposure `points` give predicted flux, predictive standard deviation including measurement error and the standardized residual. Joint scores include the shared uncertainty in brightness. `omit_2023` and `floor_omit_2023` remove the most influential new image. `r_color` compares 1194211 with every other red frame.
- `ensembles` stores epoch seconds relative to JD 2459000.5 TDB, interval in seconds, its derivative in s/s, two fractional depths, baseline loss and profile width in seconds. Covariance units are 1 s, 10⁻⁵ s, 10⁻¹² s/s, three dimensionless fractions and 1 s. Gaussian widths are standard deviations, cosine widths are half durations. `forecast` lists mean and scatter of centered log losses, per-cell gains and rejected fractions. The first two physical designs and `convergence` store numerical integration diagnostics.
- `light.solutions` contains all 80 feasibility fits. `mult` is the number of dip intervals per orbit. `drift` enables the radiation penalty. A null `av` means fitted reddening. `apparent` and `fraction` give magnitudes and star 1 light fractions in G, BP, RP, Australian g, r and far UV. `dp` is the predicted derivative of the dip **interval** in s/s. `outer` gives third-body solar mass, AU, years and timing RMS in seconds. Positive acceleration is away from us. `tide_scale` is the light-weighted sum of companion-to-star mass ratio times cubed radius in separation units times sin² inclination, before darkening coefficients.
- `light.harmonics` gives offset, cos φ, −sin φ, cos 2φ, sin 2φ in fractional loss, with 25, 35 or 45 seconds excluded on both sides of conjunction. φ is zero at the eclipse of star 1. The `sm` label here denotes Gaia’s sky mapper. `ultraviolet` contains zero-based image coordinates, radii in arcseconds, counts, background, response in seconds, rates and scatter in counts/s, and magnitudes before the aperture uncertainty.
- `spin` contains the catalog neighbors within 120″ of each center. `024` covers 0.2–2.3 keV and `023` covers 2.3–5.0 keV. `UL_B` and `UL_S` use sky alone and sky plus catalog sources, respectively, in erg cm⁻² s⁻¹. Aperture offsets start north and step eastward by 45°. The exposure triple gives minimum, mean and maximum seconds inside 40″. Pointing times are the mean MJD TT of camera 1 attitude samples within 0.5° in each crossing, separated by gaps over 1,000 s. These are approximate observing dates only. The model envelope rows give limiting energy fraction, mass in solar units, inertia coefficient, parallax in mas and dip derivative in s/s. `flux_cgs` is the gravitational power scale divided by 4π distance squared.
- `timetable` contains eleven consecutive nominal dip centers near each listed time. For each family the cycle nearest the nominal prediction in its Gaussian fit is held fixed across draws. `offset_s` gives the 2.5, 16, 50, 84 and 97.5 percentiles in seconds relative to that row’s frozen BJD. `center_s` and `depth` refer to the Gaussian point fit. The same rival cycle can occur on several rows. Errors across rows are correlated. The two orbital interpretations share the bright-dip times. Longer-term light travel effects and wrong integer assignments are outside these intervals.
- `observer_update.events` joins to that untouched table by `k`. The frozen 95% half-width is 1.959964 × `frozen_sigma_s`. The joint clock adds a quadratic in k/100,000 to the frozen **linear** ephemeris. `correction_s` lists coefficients in ascending order and `covariance_s2` gives their covariance. `joint_sigma_clock1_s` and `joint_sigma_clock15_s` vary the observatory clock allowance. The nominal value uses 5 s. Both offsets refer to the original BJD. `triple_k` names the nearest cycle in the 22.06-year example.
- Astropy iteratively converts each predicted BJD TDB to UTC at longitude −70.815°, latitude −30.165°, elevation 2,200 m, with a 1 ms numerical residual check. Future UTC assumes the available leap-second table. Earth orientation beyond the IERS table is approximate. The printed digits support phase arithmetic and do not imply millisecond predictive accuracy.

## Replay record · 22 December 2026

An isolated checkout at `9e629be` started with no archive cache. The original multi-source DataLink requests disconnected. A single-source GET recovered all 129 CCD rows, 130 image records and 129 visit records, identical to the original tables after sorting. We ran the solver without cached cycles. Its top 500, shape fits, jackknives, covariance, 14 event centers, 23 DECam measurements, validation table, period comparisons and both original physical integrations reproduced byte for byte. The fresh TESS run used a new pixel and response cache. The combined result again rounded to 1.591 ± 1.793 electrons/s. Small differences in the 103 daily summaries remained. This is a replay by the same analyst using the same code, with revised retrieval and diagnostics. Only the independent instruments supply new photons.

The full-sample replay has a different provenance. After batch requests stalled, we reran both screens from the original 69 public CCD downloads and 167 image downloads in a separate directory with no derived files. All 234 panel decisions and all 3,179 search decisions reproduced byte for byte. The timing benchmark again returned 711.27445 s. All 672 injection decisions and 128 null-search match counts agreed. Some cached period and score columns had previously been rounded. The maximum changes were 0.0000037 s in recovered interval, 0.00129 cycles in the injection error and less than 5 × 10⁻¹⁰ in null gain. No recovered cycle error exceeded 0.182, and the closest miss exceeded 63. For fresh transfers the code now retrieves five stars per request and reconstructs each manifest batch. We also redownloaded the complete 234-source panel in 47 requests plus 23 image series. All five reconstructed photometry batches and 23 image series agreed after sorting. The 234 decisions were byte-identical. Fresh transfer of the 3,179-source search sample remains unverified.

The image extension used fresh public downloads. We checked all 96 raw, calibrated and mask files again against their archive MD5 values after extraction, totaling 26,624,666,880 bytes. The seeing-scaled calibrated fit to all 31 accepted frames gives 1.127 ± 0.228. Under the extra 5% error test the 381.859 s changing model scores 3.913 on the additional exposures and 0.490 without 1194211. These are retrospective checks. No image measurement changes the original prediction.

The 100 compressed La Silla files totaled 6,862,142,964 bytes. We checked decimal kilobytes against the archive estimate, matched identifiers, start times and integrations, and verified all 900 FITS checksums and data sums. Separate downloads of science frames 1, 24, 50 and 80 and calibration frames 83, 88 and 91 matched their compressed SHA-256 digests. Alternate apertures and calibrations use the same exposures.

A second Gaia epoch astrometry transfer reproduced all 130 transit rows at the target. Sorting by source ID and transit ID and writing unindexed CSV with LF endings gave SHA-256 `3b7be6532c1a41e7ff85f18607b559c96f3c90731af2527103a47510a702998c` on both transfers. The 64 comparison stars contributed 7,108 transit rows.
