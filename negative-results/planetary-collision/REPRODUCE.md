# Reproduce

Run commands from the repository root with the project virtual environment. Archive stages cache under `data/raw/gaia-epoch/` and `data/raw/wise-collision/`, and rerunning a stage resumes missing files. Expect several hours for a cold cache, mostly Gaia epoch photometry and NEOWISE cones; the archives reset connections often, and the scripts retry.

1. `.venv/bin/python negative-results/planetary-collision/query_dippers.py` queries Gaia DR4 `vari_summary` in chunks, joins `gaia_source`, and writes `dippers.csv` (12,834 main-sequence dippers; the identifier chunks run to 7×10¹⁸).
2. `.venv/bin/python negative-results/planetary-collision/fetch_epoch.py` applies the trimmed-range and colour–magnitude band cuts and downloads 5,243 epoch light curves. `epoch.py` first caches the three benchmark curves that classification prints.
3. `.venv/bin/python negative-results/planetary-collision/classify.py` measures sustained dips and prints the three benchmark light curves first. The archived `classified.csv.gz` is this stage's output.
4. `.venv/bin/python negative-results/planetary-collision/ir.py` fetches NEOWISE, AllWISE, and 2MASS for all 1,556 sustained-dip stars and writes `ir.json` with every visit. Then `.venv/bin/python negative-results/planetary-collision/ledger.py` applies the non-overlapping baseline test and builds `leads.csv`.
5. `.venv/bin/python negative-results/planetary-collision/inject.py` injects synthetic dips into real quiet curves. It needs the epoch cache from stage 2.
6. `.venv/bin/python negative-results/planetary-collision/vet.py` pulls ZTF DR24 series for the top leads, and `.venv/bin/python negative-results/planetary-collision/spherex.py HD166191 ASASSN-21qj 2995576720721521280` measures the SPHEREx spectra.
7. `.venv/bin/python negative-results/planetary-collision/figure.py` rebuilds the figure offline from the archived CSV files.

Only the figure replays without archive access. The decision ledger and SPHEREx tables let a reader check every number in the report, but rebuilding them from scratch needs Gaia, IRSA, and VizieR.
