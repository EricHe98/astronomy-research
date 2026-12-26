# Reproduce the clock test

This study sits in `investigations/lmc/snapshots`. Run the commands from the repository root. The only code dependency outside that directory is the unchanged [Roman range reader](../../../scripts/roman_cutout.py). The [root lock file](../../../requirements.lock) supplies the tested packages. The analysis used Python 3.12.14 on Windows, including NumPy 2.5.5, pandas 3.1.2, SciPy 1.18.1, Astropy 8.0.3, Astroquery 0.4.12, PyArrow 26.0.1 and Matplotlib 3.11.2. The scripts also work from an activated environment using a forward-slash project path.

## Offline audit

With dependencies installed, no network or raw cache is needed for the compact checks.

```sh
python investigations/lmc/snapshots/check.py
python investigations/lmc/snapshots/shape_repeat.py
python investigations/lmc/snapshots/anchor_free.py
python investigations/lmc/snapshots/clock_quality.py
python investigations/lmc/snapshots/comparison_figure.py
python investigations/lmc/snapshots/october_figure.py
```

The first command tests the Julian-date convention, sign, mean flux normalization, ambiguity, flag and radius rules, reconciles parent and file counts and recomputes rms, block intervals and gates. It does not recover pixel values or refit the full model. The additional commands reproduce the shape comparison, the direct November contrast and the exploratory clock-quality split, then rebuild the comparison and October charts.

## Full replay

Use a fresh checkout or an empty project cache if testing ingestion. The cache needs several gigabytes and a full replay involves thousands of public archive requests. There is no authenticated service. Set `OPENBLAS_NUM_THREADS=1` and `OMP_NUM_THREADS=1` before running for single-threaded matrix fits. No metadata from the eclipse work is required. For Windows PowerShell, use `$env:OPENBLAS_NUM_THREADS="1"` and `$env:OMP_NUM_THREADS="1"`.

```sh
python -m pip install -r requirements.lock
python investigations/lmc/snapshots/census.py --fetch --check
python investigations/lmc/snapshots/reduction.py
python investigations/lmc/snapshots/november.py
python investigations/lmc/snapshots/october_catalogues.py
python investigations/lmc/snapshots/october_match.py
python investigations/lmc/snapshots/october.py
python investigations/lmc/snapshots/field_check.py
python investigations/lmc/snapshots/field_figure.py
python investigations/lmc/snapshots/shape.py
python investigations/lmc/snapshots/october_catalogues.py --reserve --workers 8
python investigations/lmc/snapshots/shape_columns.py
python investigations/lmc/snapshots/reserve_match.py
python investigations/lmc/snapshots/reserve.py
python investigations/lmc/snapshots/shape_repeat.py
python investigations/lmc/snapshots/anchor_free.py
python investigations/lmc/snapshots/clock_quality.py
python investigations/lmc/snapshots/comparison_figure.py
python investigations/lmc/snapshots/october_figure.py
python investigations/lmc/snapshots/check.py
```

Most downloads resume from `data/cache/lmc/rr`. Program 1018 geometry is shared at `data/cache/lmc/geometry.json`. The catalogue readers cache five columns per file with two additional shape and warning fields for the repeat and extra diagnostics for the named field. These intermediates and images stay outside version control. Scripts that generate derived ledgers overwrite their respective products. Review `git diff` after a replay. PNG rendering and low-order floating-point differences may depend on fonts, numerical libraries and platform.

## Data trail

- [OGLE](https://www.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/rrlyr/) supplies ident.dat, RRab.dat, RRc.dat and remarks.txt. [Census fingerprints](input_census.json) include SHA-256 of those bytes and sorted MAST file names, polygons, processing levels and start times. The MAST mission is roman_wfi. Inspect archive changes before regenerating a locked selection. The count and hash checks intentionally stop on a different release.
- [November input](reduction.json) pins the external reduction revision, file hashes, schema and row counts. Only source position, ID and detector are read from its variable list. We take light-curve flux, uncertainty, flag and exposure start from the five partitions. [Measurements and attrition](november_ledger.csv), [per-star score terms](november_test.csv) and [model coefficients and resamples](november.json) document the transformation.
- [October](october_catalogues.json) and [reserve](reserve_catalogues.json) list detector-level keys, dates, row counts and hashes. Prepend `s3://stpubdata/roman/public/{program}/L4/` and append `_cat.parquet` to the name. Hash the concatenated little-endian float64 representations of ra_psf, dec_psf, psf_flux, psf_flux_err and psf_flags in file order. They fingerprint the columns analysed, not the complete remote objects. [October match audit](october_counts.csv) and [repeat audit](reserve_counts.csv) distinguish competing, shared and bad detections. A failed visit need not remove a star. In the reserve ledger, det24 denotes the second date's modal detector even when that date is in November.
- [Shape diagnostics](shape_ledger.csv) include flags and median goodness of fit. [October column hashes](shape_hashes.csv) cover is_extended, psf_gof and warning_flags for finite sky positions, plus the seven additional columns in [shape.py](shape.py) on the example frames. [Repeat hashes](shape_reserve_hashes.csv) cover is_extended and warning_flags in file order. Both use the same little-endian float64 convention. [Repeat counts](shape_reserve_ledger.csv) record the number affected among accepted broad matches per date.
- [Image provenance](field.json) includes identifiers, header hashes, object tags, origins, local transforms and array hashes of 61 × 61 pixel data, dq and err patches. Use the same key under L2 with suffix `_cal.asdf`. Older program 1008 lacks dq2. The local reader restricts itself to the three common planes. [Field measurements](shape_example.csv) are included. The field figure needs the raw patches.

## Checks actually performed

The full sequence ran from the public study worktree using an existing copy of the 1018 metadata and fresh independent catalogue projections. A separate checkout based on public main fetched the four OGLE files and all mission footprints from scratch with `census.py --fetch --check` and reproduced the committed census. The checked compact tables are the source for the offline replay. We did not duplicate the full multigigabyte transfer in that second checkout.

The [anchor comparison](anchor_free.json) uses det18 and det24 as the first and second **November** detector labels in the interval calculation. [Its ledger](anchor_free.csv) spells them out as det09 and det10. Removing the common magnitude does not remove sample selection on the October position. The [drift diagnostic](clock_quality.json) compares groups with a paired detector bootstrap. The 0.03-cycle threshold was exploratory. The [shape repeat](shape_repeat.json) also reports count-stratified outcomes and invalid resamples, if any.

## Applying the fitted relation

The following coordinates and magnitudes are **illustrative**. Supply an independently identified fundamental-mode star, its OGLE I maximum as HJD minus 2450000, a period and formal error in days, peak-to-peak I amplitude in magnitudes, and the Roman exposure **midpoint** in MJD UTC.

```sh
python investigations/lmc/snapshots/predict.py --ra 80.35 --dec -69.55 --period 0.56 --period-error 0.000001 --maximum 6000.3 --amplitude 0.55 --mid-mjd-utc 61361.7 --ab 19.50
```

This gives a signed departure of about +0.126 mag and an illustrative estimated mean of 19.374 AB. The command uses the full fitted population coefficients. It is unsuitable for reproducing the held-out score, which requires dropping the test detector. The scatter and failed transfer tests in the [report](README.md) apply. A fitted mean alone has no calibrated distance interpretation.
