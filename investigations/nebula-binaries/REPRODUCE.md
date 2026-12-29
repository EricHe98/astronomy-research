# Reproducing the nebula binaries

Use Python 3.12 or later with NumPy, SciPy, pandas, Astropy, Matplotlib,
requests, beautifulsoup4 and html5lib. The repository's `requirements.lock` covers all of those.
From `investigations/nebula-binaries` in a clean clone:

```sh
python3 verify.py
python3 test_nebula.py
```

`verify.py` needs no network and no archive cache. It reads `evidence.json`,
refits all 13 orbits blind from the committed transits, reruns the Part B
tests and all retrospective checks, evaluates the profile at each reported edge, checks the data size and redraws the figure. It
doesn't recompute the census or alignment from scratch. `python3 analyse.py`
regenerates `evidence.json` in full, offline, in about five minutes.

## What's committed

| File | Contents |
|---|---|
| `sample.csv.gz` | The frozen union, DR4 mapping, source diagnostics and catalogue flags |
| `catalogue.json.gz` | DR4 and DR3 non-single-star and variability rows, neighbours, sensitivity set |
| `transits.csv.gz` | Raw along-scan transit medians for every hit, plus NGC 3132's white dwarf |
| `velocities.csv.gz` | Gaia epoch radial velocities where they exist |
| `visits.csv.gz` | G-band epoch photometry for all 2,306 mapped sources |
| `screen.csv.gz` | Part B period, power and sign-flip result for 1,891 searched stars |
| `external_tests.csv`, `crowding.csv` | Fixed-waveform ASAS-SN, ZTF and Gaia-neighbour tests, plus crowding cones |
| `tess.csv.gz`, `tess_centroids.csv` | TESSCut forced photometry, controls, trends and difference-image centroids |
| `ptb19-ps1.csv` | Both 1.25″ DR2 detection cones, including rejected rows, with original image and detection IDs |
| `evidence.json` | Fit results, comparisons and the separately labelled retrospective sensitivities |

Identifiers stay text throughout. Times are TCB days since JD 2455197.5 in the
Gaia files, except for the original Pan-STARRS [Detection.obsTime](https://outerspace.stsci.edu/spaces/PANSTARRS/pages/298812205/PS1%2BFAQ%2B-%2BFrequently%2Basked%2Bquestions) values stored as TAI mid-exposure MJD. The offline code applies a Haleakalā barycentric correction and converts to the Gaia convention. TESS times are already converted. Run `python3 obtain.py ps1` for the two MAST detection cones alone. The analysis uses the deposited image IDs, coordinates and fluxes without any online ephemeris or Earth-orientation downloads.

## Rebuilding from the archives

```sh
python3 obtain.py all        # census, photometry, screen, follow-up, PS1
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
