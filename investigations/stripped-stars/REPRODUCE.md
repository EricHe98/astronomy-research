# Reproduce the 28 Cygni comparison

## Offline from a fresh clone

Use Python 3.12 and install the numerical packages once. No archive credentials, queries or local data files are needed for either script.

```sh
cd investigations/stripped-stars
python -m pip install numpy==2.5.5 scipy==1.18.1 pandas==3.1.2 matplotlib==3.11.2
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python verify.py
python figure.py
```

In PowerShell use `$env:OPENBLAS_NUM_THREADS='1'` and `$env:OMP_NUM_THREADS='1'` instead of the export line. Keep Python assertions enabled. The scripts also accept invocation by path from the repository root. Figure rendering uses Agg. Results should agree numerically across platforms even if PNG compression differs.

* [verify.py](verify.py) tests the 53 position signs, two period scans, injection and real-field tails, exact early predictions, split chronology, six dispositions, Hipparcos costs, nuisance variants, catalog orbit, physical propagation, historical selection, velocity amplitudes, season predictions and atmosphere brackets. Look for the final PASS. It checks numerical results, not bibliographic priority.
* [figure.py](figure.py) creates [orbit.png](orbit.png). A uses CHARA relative vectors centered on the primary and a fitted photocenter model centered on the barycenter. B plots inverse-variance group means after weighted projection on the late plate. Horizontal extent is half the prediction range and the vertical scale is the larger of visit scatter and median visit error. Scores use individual transits. C uses instrument-night means after fitting spectrograph offsets, with bands from Gaia group deletions at each light fraction. D shows paired group errors and the range across the registered orbit’s alternative reductions.
* [forecast.csv](forecast.csv) is the numerical record. The verifier recomputes it without overwriting it. The [journal](JOURNAL.md) identifies the earlier commits. The full file history documents our recorded analysis order, not a third-party blind test.

## What is in the checkout

| Inputs | Units, provenance and use |
|---|---|
| [Resolved positions](chara.csv) | Transcribed from [Klement et al.](https://arxiv.org/abs/2312.08252), Table A1. HJD minus 2400000, separation and ellipse axes in mas, angles in degrees east of north. Table 5 elements and IDs in [orbit.py](orbit.py). Preserve printed ellipse columns, fit equal total weight per night. |
| [Benchmarks](bench.csv.gz), [field](field.csv), [controls](controls.csv.gz), [early](early.csv.gz), [late](late.csv.gz) | ESA/Gaia/DPAC DR4 epoch astrometry. One row per transit including failures. Read source and transit IDs as strings. Gzip CSVs include counts, along-scan medians and errors in mas, angle in degrees, dimensionless parallax factor and color coefficient. Use the low-four-bit mask for the primary, not the fallback finite count. |
| [Detector rows](af.csv.gz), [photometry](light.csv), [source and NSS](gaia.csv) | Gaia AGIS-used AF readings with errors and color factors for 28 Cyg, same-transit G/BP/RP magnitudes, selected main and supplementary NSS columns. Empty tables contribute no rows. See [obtain.py](obtain.py) for the complete table list. |
| [Earlier mission](hip.csv.gz) | ESA Hipparcos new reduction, intermediate residuals with scan geometry, Julian years from 1991.25, mas and rejection flags. [hip.py](hip.py) checks the ESA archive digest, reconstructs parallax and refits offsets and motions. |
| [Velocities](rv.csv) | Published [Harmanec et al. tables 3 and 4](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/A%2BA/699/A321), HJD minus 2400000 and km/s. Instrument codes as published. [velocity.py](velocity.py) also transcribes the 25 IUE rows in [Wang et al.](https://arxiv.org/abs/1801.01066), Table 3. |
| [Surface fluxes](colors.csv) | Photon-response weighted means of STScI CK04 surface flux per Å and CALSPEC Vega reference, integrated with SVO filters by [colors.py](colors.py). No spectra or raw satellite archives are tracked. |

[obtain.py](obtain.py) reads all rows with VALID_DATA=false and explicitly selects finite AF readings with positive errors. Exclude Sky Mapper. Require three usable CCDs. Median error is 1.2533 times the larger of median formal error and 1.4826 × median absolute deviation divided by √N. Add 0.10 mas per visit in quadrature. Gaia time in TCB nanoseconds since MJD 55197 plus the archive barycentric correction is converted to TDB MJD using the linear rate and offset. The partition tests the median TCB time before reading positions and checks the converted time on export. For long orbits we neglect the seconds-to-minutes difference between BJD TDB and historical HJD conventions. The conversion between MJD and the published reduced Julian date includes the half day.

[calibrate.py](calibrate.py) uses contiguous groups with gaps over four days, and six year blocks for 28 Cyg. [audit.py](audit.py) fixes the orbit sign, removes the same plate columns from every competing amplitude and tests the strong-signal rule on real backgrounds. With a free late plate and positive early amplitude, beating zero and the reversed orbit requires the unconstrained late amplitude to exceed half the early one. [detector.py](detector.py) changes the aggregation and nuisance terms. [physical.py](physical.py) propagates correlated sky shifts through distance, mass and velocity, with 1 AU = 149597870.7 km. Instrument-nights are grouped by integer reduced HJD and seasons by 365.25-day blocks from J2000. No velocity phase selection.

## Optional acquisition in a disposable checkout

Install requests 2.34.2 and astropy 8.0.3. Run in the study directory with network access. This rewrites evidence files in that checkout. Archive updates, text order and gzip containers may differ. Compare parsed results with `verify.py`. Keep the pinned forecasts for an audit.

```sh
python obtain.py bench controls early
python -c "from forecast import freeze,load; print(freeze(load('early')).to_string(index=False))"
python obtain.py late
python -c "import obtain,hip,detector,velocity,colors; obtain.light(); obtain.catalog(); hip.export(); detector.export(); velocity.fetch(); colors.export()"
python verify.py
python figure.py
```

These commands require the ESA archive (TAP asynchronous and DataLink), ESA’s Hipparcos distribution, VizieR, SVO and STScI. Cached raw files go under the ignored repository directory `data/cache/stripped-stars/`. The original source tables for CHARA positions, infrared ratios, stellar diameter, the 2MASS comparison and UV velocities require a manual transcription check. The software cannot reproduce the observatories’ calibrations from the reduced evidence.
