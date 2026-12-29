# Reproduce the HD 37776 timing test

From the root of a clean checkout, use a Python 3.12 environment with NumPy, SciPy, Astropy and Matplotlib. The Linux replay used Python 3.12.14, NumPy 2.5.5, SciPy 1.18.1, Astropy 8.0.3 and Matplotlib 3.11.2. No internet, raw images, repository-wide scripts or archive cache are required for the following commands.

```sh
cd investigations/stellar-spin
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
python3 verify.py
python3 verify.py --audit
python3 figure.py
git diff --check
```

The first command refits the three observing windows, checks the [timing table](timings.csv), forecasts, rival alignments, alternative extractions, block errors, source localization, Gaia cycle count and dark-companion bounds. The audit prints all runs of incompatible dark-companion periods on a 1–30 yr grid at three calibration floors, allowing parallax and projected displacement to vary together. It also repeats the period-blind benchmark searches, injection trials and 16,384 phase scrambles per comparison. The figure command writes [spin.png](spin.png). Fonts or rendering libraries can affect pixels. Only `verify.py --write` replaces the reference timing table.

## What travels with the report

- [products.csv](products.csv) gives the SPOC filenames, science-array SHA-256 digests, sector, camera, CCD, cadence totals, aperture sizes and first retained time in centiseconds since BJD TDB 2457000. B denotes σ Ori E (TIC 11286209), H denotes HD 37776 (TIC 11400909). The digits give the sector.
- `series.npz` holds the data needed for offline fitting. Each B or H series has rows for elapsed centiseconds since the previous row (initial zero), aperture flux, enlarged aperture flux and pipeline-corrected flux. Fluxes are median-relative in 0.1 ppm, with −2³¹ for missing values. B repeats its original aperture in row three. `archive.load()` restores days and ppm.
- `H*_xy` stores zero-based predicted image positions for the star and neighbor. `H*_pixels` stores x, y, median flux, then 30 real and 30 imaginary harmonic coefficients per aperture pixel. These reproduce the projected image, not a new pixel extraction.
- `gaia` stores G, BP and RP time (TCB days since 2455197.5), flux and error for all 77 returns in transit-ID order. `sky` holds median barycentric time (TCB days since 2457000), scan angle in degrees, parallax factor, along-scan position and error in mas and accepted CCD count for each usable Gaia passage. Both are from source 3217413606922372992.
- [timings.csv](timings.csv) gives one row per sector and harmonic range. The start, mean and end times are BJD TDB minus 2457000. Positive advance means earlier arrival relative to sector 6. Its own zero is by construction. The sector errors include the template epoch when propagated through the contrast. These six rows share observations.

## Archive rebuild

Install `requests` as well. Run `python3 archive.py` from the same directory. This downloads missing public inputs to `../../data/cache/`, extracts both TESS apertures, checks SAP agreement, rebuilds the per-pixel coefficients and Gaia tables, and compares the ledger and numerical arrays to the tracked packet. It never overwrites the references by default. `--early` builds only the pre-forecast subset in the cache. `--write` is for an intentional reference refresh. Use a fresh cache if testing a new release.

The source URLs are the [STScI public bucket](https://stpubdata.s3.amazonaws.com/) and [MAST](https://mast.stsci.edu/) fallback, with exact paths constructed in `archive.path`. The hashes cover TIME, QUALITY, and either FLUX and the aperture image or SAP_FLUX and PDCSAP_FLUX. `archive.stamp` uses little-endian floating arrays and canonical NaNs. A change in processing can require review. Gaia [DataLink](https://gea.esac.esa.int/data-server/data) requests use `DATAMODEL_GAIA`, CSV, Gaia DR4, `EPOCH_PHOTOMETRY` with valid data requested and `EPOCH_ASTROMETRY` with all CCDs requested before the explicit acceptance cuts. Original database identifiers are strings.

The reader can reproduce the Gaia frequency lookup in the [Gaia archive](https://gea.esac.esa.int/archive/) with `SELECT source_id, ls_frequency, hybrid_frequency FROM gaiadr4.vari_classifier_feature WHERE source_id=3217413606922372992`. This metadata check and the literature search are outside the numerical verifier.

## Attribution

This work uses public NASA TESS observations processed by SPOC and distributed by MAST. Funding for the TESS mission is provided by NASA’s Science Mission Directorate. It also uses data from the [European Space Agency Gaia mission](https://www.cosmos.esa.int/gaia), processed by the [Gaia Data Processing and Analysis Consortium](https://www.cosmos.esa.int/web/gaia/dpac/consortium). Funding for DPAC has been provided by national institutions, in particular those participating in the Gaia Multilateral Agreement. Catalogue checks used CDS VizieR and the AAVSO International Variable Star Index. The original measurements and interpretations are credited in the [report](README.md) and [journal](JOURNAL.md).
