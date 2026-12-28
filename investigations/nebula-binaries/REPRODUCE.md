# Reproducing the nebula binaries

Use Python 3.12 or later with NumPy, SciPy, pandas, Astropy, Matplotlib,
requests and lxml. The repository's `requirements.lock` covers all of those.
From `investigations/nebula-binaries` in a clean clone:

```sh
python3 verify.py
python3 test_nebula.py
```

`verify.py` needs no network and no archive cache. It recomputes the census
counts, all 13 blind orbit refits from the committed transits, the alignment
angles and every Part B template test, then checks them against
`evidence.json` and redraws the figure. Bootstrap intervals and injections
aren't in that check because they take minutes; `python3 analyse.py`
regenerates `evidence.json` in full, offline, in about two minutes.

## What's committed

| File | Contents |
|---|---|
| `sample.csv.gz` | The frozen union, DR4 mapping, source diagnostics and catalogue flags |
| `catalogue.json.gz` | DR4 and DR3 non-single-star and variability rows, neighbours, sensitivity set |
| `transits.csv.gz` | Raw along-scan transit medians for every hit, plus NGC 3132's white dwarf |
| `velocities.csv.gz` | Gaia epoch radial velocities where they exist |
| `visits.csv.gz` | G-band epoch photometry for all 2,306 mapped sources |
| `screen.csv.gz` | Part B period, power and sign-flip result for 1,891 searched stars |
| `external.csv.gz` | ASAS-SN and ZTF series for the 25 nominations, controls included |
| `tess.csv.gz` | TESSCut forced photometry, control apertures and trend components |
| `evidence.json` | Every number the report quotes |

Identifiers stay text throughout. Times are TCB days since JD 2455197.5 in the
Gaia files, and the external files were converted into the same convention so
phase comparisons don't absorb a time-system offset.

## Rebuilding from the archives

```sh
python3 obtain.py all        # census, photometry, screen, follow-up
python3 analyse.py
python3 verify.py
```

Expect this to take hours from a cold cache. Gaia DataLink is the bottleneck,
because epoch photometry comes one source at a time and batches hang. The
screen caches each star atomically, so an interrupted run resumes where it
stopped, and archive downloads cache by a hash of the full query.

You'll also need the `asassnV3` client for ASAS-SN. IRSA's ZTF endpoint returned
proxy errors for many cones during our run; failures are recorded in
`external.json` rather than retried forever, so a rebuild on a better network
may legitimately gain ZTF rows we didn't have. David Jones's catalogue has no
machine-readable download and no licence, so the committed data keeps only what
the crossmatch used, with the fetch hash in `catalogue.json.gz`. Cite Jones &
Boffin (2017) and Boffin & Jones (2019), as his page asks.
