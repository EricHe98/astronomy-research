# Reproduce

Create the project environment, then run the stages in order. Downloads are
large and the archives are slow, so expect hours rather than minutes; every
stage caches what it fetched.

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
.venv/bin/python negative-results/desi-tde/figure.py
.venv/bin/python negative-results/desi-tde/classify.py
```

The ZTF check runs through `check_many.py`. Its archive rate varies a lot,
so the cached light curves under `data/raw/ztf/` determine exactly which
leads were tested in this run. `check_many.py` writes `ztf-many.csv`, and
`exposures.py` turns the cached curves into `exposures.csv`.
`dispositions.csv` joins the top forty vetted leads to those exposures,
broker alerts and known classifications, while `archives.csv` records the
archive verdict for each deciding object.
Real ASASSN-14li and AT2019qiz spectra come from WISeREP, while known DESI
transients come from the Transients Survey Zenodo table.

`exposures.py` is the deciding ZTF test. It keeps one clean nearby source per band and uses short windows around the actual DESI exposure dates, rather than the earlier 240-day median that hid short flares.
