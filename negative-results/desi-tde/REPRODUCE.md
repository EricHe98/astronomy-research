# Reproduce

## Offline check, no cache and no packages

A fresh clone can verify every count the report's boundary rests on, because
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

## Manual inputs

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

Create the project environment, then run the stages in order. Downloads are
large and the archives are slow, so expect hours rather than minutes; every
stage caches what it fetched under `data/raw/`.

```sh
python3 -m venv .venv
.venv/bin/pip install numpy scipy astropy matplotlib pandas requests pyarrow sparclclient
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
.venv/bin/python negative-results/desi-tde/figure.py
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

`exposures-controls.csv` is older still. It records the control light curves
as they stood when the table was made, and rerunning the same window code over
today's larger control cache returns more rows with a few different epochs for
targets that appear in two survey phases. The committed control rates, 0 of
41 quiet and 3 of 44 active-nucleus controls in green within thirty days,
belong to the committed table, and `verify.py` checks them there.

Intermediate tables stay out of git for size. `measured.csv`, `vetted.csv`,
`impostors-known.csv`, `injections.csv` and `nonscreened-measured.csv` all
regenerate from the stages above, while `archives.csv` records archival
judgements that no script made. The manual entries in `ledger.py` carry those
judgements into the ledger, so a rerun can't quietly promote an untested flare
into a rejection.
