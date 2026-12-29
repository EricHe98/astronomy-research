# Reproduce

## Offline check, no cache and no packages

A fresh clone can verify the original survey counts, because
`verify.py` reads only the committed CSV and JSON files beside it through the
standard library.

```sh
python3 negative-results/desi-tde/verify.py
```

That check covers the 1,049 exposure rows, the 58-of-864 green thirty-day
flares and 62-of-675 seven-day flares, the control rates, the calibration
numerators, and the requirement that every strong flare has a ledger row with
a verdict and a reason. It can't tell whether an archive would return the same
spectrum today, and it doesn't pretend to.

## Replay the follow-up offline

Run from the root with Python 3.12. The extended checks used Linux Python 3.12.14. The last command needs no archive cache or network.

```sh
python3 -m venv .review
.review/bin/python -m pip install numpy==2.5.5 pandas==3.1.2 scipy==1.18.1 astropy==8.0.3 requests==2.34.2 matplotlib==3.11.2
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
case_dir=negative-results/desi-tde
.review/bin/python "$case_dir/verify.py" --details --figure /tmp/flares.png --tables /tmp/flares
```

This recomputes the transfer rule for 183 objects and independently evaluates the eight retained template scores for each of seven worked examples. It refits the separate Hsiao, Nugent and line models, repeats and host wings, position profiles, three-band photometric forecasts and alternative light curves.

| Export | Meaning |
| --- | --- |
| `all.csv` | 124 ledger rows plus 59 labelled comparison spectra keyed by 10000 + one-based [Table 2](https://doi.org/10.3847/1538-4357/ae7083/data1) row. Read TARGETIDs as strings. Blank comparison windows mean missing data. |
| `matches.csv` | Five distinct blue winners, best non-Ia, joint winner and nearest catalogue-shift winner per object. They can overlap. |
| `images.csv`, `rejected.csv`, `fields.csv` | Signed fluxes in µJy, errors and dates, six failed frames and control fits on nine i images. `repeat` marks the 23 extra image checks. |
| `astrometry.csv`, `epochs.csv`, `seasons.csv` | Local east/north offsets in arcseconds (800 denotes rank 8 before DESI), Hα bands at each ledger redshift, and individual field repeat windows. |

Read `review.npz` with `numpy.load(..., allow_pickle=False)`. Template sections in `segments` correspond to `measured` indices into the UTF-8 `matches` table. Reduced spectra are in `spectra` in `cohort` order. Entries r1, r2, r3, r8, r9, r11 and r18 hold coadded wavelength, flux density and inverse variance for the second analysis. The manually checked `citations` hold KiDS host data, the four Gaia alert magnitudes and the corresponding broker and Transients Survey checks.

Add `--library` for the full ranking on the reduced spectra. It obtains only the [SNID 2.0 template library](https://people.lam.fr/blondin.stephane/software/snid/) if missing, checks its SHA-256 and compares each winning object, phase, shift and score.

## Refresh the follow-up from archives

Keep the previous environment for numeric replay. Use the separate SPARCL environment with the NumPy 1 and pandas 2 pins below for `earlier.py`. This can take hours and transfer several GB. The original catalogue search is unnecessary for the follow-up.

```sh
# From the root, after creating both environments
.review/bin/python -m pip install pyarrow
.venv/bin/python negative-results/desi-tde/earlier.py
.review/bin/python negative-results/desi-tde/repeats.py
.review/bin/python negative-results/desi-tde/difference.py
.review/bin/python negative-results/desi-tde/verify.py --rebuild /tmp/fresh.npz
```

- `earlier.py` retrieves SPARCL records around all 124 positions plus comparison spectra. For four ambiguous main-survey TARGETIDs the exact release redshift identifies the intended coadd before fitting. Epoch wings require ≤1″ offset and exclude overlapping EDR data. SPARCL dates and selection MJD are in UTC.
- `repeats.py` retrieves the [ZTF DR24](https://irsa.ipac.caltech.edu/Missions/ztf.html) index and reads rows from public light-curve partitions. Retain matching IDs within 2″ with at least three good detections. Exclude flagged measurements and errors outside (0, 0.5) mag. Night boundaries use integer heliocentric MJD. Ignore the small heliocentric shift relative to DESI UTC only in the 60/400-day comparisons. The original catalogue summaries are unchanged.
- `difference.py` retrieves IBE difference stamps and PSFs. Dates use observed JD minus 2400000.5, lags use the recorded DESI start. Reject patches with absolute medians over 100 image units. Interpolate the projected PSF response on a 9×9 integer lattice to 0.10″ steps. The night jackknife alone omits the empirical offset floor. Resume interrupted downloads and inspect failures.
- `--rebuild` uses those files in `data/cache/` and obtains any missing [Nugent](https://c3.lbl.gov/nugent/nugent_templates.html), [Hsiao and P48](https://sncosmo.github.io/data/) files. It writes a comparison packet and checks numerical agreement, including rejections. The manually cited context is copied. To verify it separately query ESO TAP `safcat.KiDS_DR5_0_ugriZYJHKs_cat_fits` within 4″ of both ledger positions for ID, RAJ2000, DECJ2000, Z_B, Z_B_MIN and Z_B_MAX. Check [Gaia21fum](https://gsaweb.ast.cam.ac.uk/alerts/alert/Gaia21fum/) and [ALeRCE](https://alerce.online/object/ZTF22aaaeohh). Hall’s final CSV has SHA-256 `e031a4d6e54a03670764cfbc1937c5d45844ca27e6b74d5c8563408754aa3867`.

The [original plot and script](https://github.com/EricHe98/astronomy-research/tree/a769a498f4cbee58b34672851f559ccf18e35f3c/negative-results/desi-tde) are pinned there. The current `figure.py` redraws the follow-up.

## Original survey inputs

Three template spectra and one transient table arrive by hand, since neither
archive offers a stable scripted route that I trusted.

Known DESI transients come from the DESI Transients Survey release at
https://doi.org/10.5281/zenodo.18234629. Download `DTS_DATA.7z` from
https://zenodo.org/api/records/18234629/files/DTS_DATA.7z/content, check it
against MD5 `da806e7bb46b31c8d4a0bf837c1e8407`, and unpack it so the table
lands at `data/raw/dts/x/DTS_DATA/final_table_all.csv`. Later Zenodo records
carry the identical archive with the same checksum, so the DOI above pins the
version this run used rather than whichever one is newest.

The injection templates come from WISeREP at https://wiserep.weizmann.ac.il/,
which serves them through its search interface rather than direct file URLs,
so the table below identifies each spectrum by object, date and instrument
and gives the checksum of the file this run used. Save them under
`data/raw/wiserep/` with exactly these names.

| File | Spectrum | Rows | MD5 |
| --- | --- | --- | --- |
| `ASASSN-14li_2015-01-03_IMACS.txt` | ASASSN-14li, 2015-01-03, Magellan-Baade IMACS | 5,310 | `825f1fa6374bd39339f92fd869b6e0e8` |
| `AT2019qiz_2019-10-20_EFOSC2.txt` | AT2019qiz, 2019-10-20, NTT EFOSC2 | 1,010 | `cde0f898817cc398095b3603bb8840cd` |
| `AT2019qiz_2019-11-19_EFOSC2.txt` | AT2019qiz, 2019-11-19, NTT EFOSC2 | 1,009 | `4f640a4dcd9727d5312a1e963481ee17` |

## Full replay, which needs the archives

Create the project environment with Python 3.12, then run the stages in
order. Downloads are large and the archives are slow, so expect hours rather
than minutes; every stage caches what it fetched under `data/raw/`.

The versions below are pinned because the unpinned install doesn't work.
`sparclclient` holds pandas back to the 2.1 series, pip then pairs that with
a NumPy 2 release, and pandas dies on import with `numpy.dtype size
changed`. Leaving pyarrow unpinned breaks the set a second way, since current
pyarrow requires NumPy 2, so I pinned it as well and tested the whole set
together on Python 3.12, SPARCL import included. This environment is separate
from the repository's `requirements.lock`, which serves the M13G report and
carries a NumPy the SPARCL client can't use.

```sh
python3.12 -m venv .venv
.venv/bin/pip install 'numpy==1.26.4' 'pandas==2.1.4' 'scipy==1.15.3' \
  'astropy==7.1.1' 'matplotlib==3.11.2' 'requests==2.34.2' \
  'pyarrow==17.0.0' 'sparclclient==1.3.1'
.venv/bin/python negative-results/desi-tde/calibrate.py
.venv/bin/python negative-results/desi-tde/hunt.py 0 6000
.venv/bin/python negative-results/desi-tde/hunt.py 6000 20000
.venv/bin/python negative-results/desi-tde/hunt.py 20000 49794
.venv/bin/python negative-results/desi-tde/impostors.py
.venv/bin/python negative-results/desi-tde/completeness.py
.venv/bin/python negative-results/desi-tde/shortlist.py
.venv/bin/python negative-results/desi-tde/crossmatch.py 1000
.venv/bin/python negative-results/desi-tde/check_many.py 1000
.venv/bin/python negative-results/desi-tde/exposures.py
.venv/bin/python negative-results/desi-tde/ledger.py
.venv/bin/python negative-results/desi-tde/classify.py
.venv/bin/python -m unittest discover -s tests -p test_desi_tde.py -v
```

Catalogue rows come from NOIRLab's public DESI DR1 mirror, with the screen in
`tap.py` running server-side. Anyone who'd rather check that screen offline
can fetch the 8.7 GB catalogue itself from
https://data.desi.lbl.gov/public/dr1/vac/dr1/agngal/v1.0/agngal_desi.fits,
described at https://data.desi.lbl.gov/doc/releases/dr1/vac/agngal/. Coadded
spectra come from SPARCL through `retrieve.py`, ZTF DR24 light curves from
IRSA through `ztf.py`, and broker alerts from ALeRCE through
`crossmatch.py`.

`completeness.py` draws its own non-screened sample now, instead of expecting
a file nobody could regenerate. The query selects the columns in `tap.py`
from `desi_dr1.agngal` where the eligible condition holds and the screen
doesn't, ordered by `random_id` with a limit of 3,000, which matches how
`calibrate.py` draws its controls.

## What a fresh run won't reproduce exactly

The cached ZTF light curves determine the tested set, and that cache grew
across repeated runs at different depths while the archive rate-limited the
work. A single `check_many.py 1000` therefore won't return exactly the 1,049
leads in the committed `exposures.csv`, which reaches rank 1,210 and includes
a few leads outside the [O III] cut that earlier cache states had fetched.
`exposures.py` regenerates the committed lead table exactly from that cache,
and `ledger.py` rebuilds `dispositions.csv` from it, but the cache itself
isn't in the repository.

Treat the committed `exposures-controls.csv` as an archived snapshot.
`exposures.py --controls` now builds a control table through the same
`cleaned()` and `windows()` helpers as the leads, reading coordinates and
exposure dates from `measured.csv` by targetid, but the snapshot records an
earlier cache state that no fresh run can regenerate row for row. Running the
builder over today's larger control cache returns 125 rows rather than 114,
with a few different epochs for targets that appear in two survey phases, and
the green thirty-day rates move from 0 of 41 quiet and 3 of 44 active-nucleus
controls to 1 of 46 and 3 of 53. That's why `--controls` stays out of the
replay sequence above. The rates in the report belong to the committed table,
and `verify.py` checks them there, so a replay that wants fresh controls
should expect to update both.

Intermediate tables stay out of git for size. `measured.csv`, `vetted.csv`,
`impostors-known.csv`, `injections.csv` and `nonscreened-measured.csv` all
regenerate from the stages above, while `archives.csv` records archival
judgements that no script made. The manual entries in `ledger.py` carry those
judgements into the ledger, so a rerun can't quietly promote an untested flare
into a rejection.
