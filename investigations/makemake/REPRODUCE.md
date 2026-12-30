# Reproduce the Makemake reconstruction

## Offline, clean clone

Use Python 3.12 with NumPy, SciPy, Astropy, requests and matplotlib. The replay includes no archive calls. Install dependencies once if needed. The numerical reference environment used NumPy 2.5.5, SciPy 1.18.1 and matplotlib 3.11.2. Run from the repository root.

```sh
cd investigations/makemake
python verify.py --calibrate
python figure.py
```

The default `python verify.py` skips only the 612 detector injections and off-source control search. It remeasures all 17 visits, repeats the early-only orbit search, forecasts both families and scores the four later visits with their full correlated prediction errors. It tests alternatives and Webb contrasts, fits the stellar occultation, simulates both spin periods, reconstructs the event seasons and checks the observing log. The image is `shadows.png`. Set `OPENBLAS_NUM_THREADS=1` on high-core-count systems. Font rasterization can vary.

To export an archival working list from the eccentricity-allowed fixed-plane fit, including geometric misses, run the following in this folder with a new output path outside Git.

```sh
python verify.py --calendar /tmp/makemake-events.csv
```

The 441 successive near and far conjunctions between emission MJD 54500 and 58480 each have Earth and Sun rows. Times are **geocentric arrival UTC MJD** for both. Near side = 1 means the moon could transit or cast a shadow. Far side = 0 means it could be hidden or eclipsed. Impact is sky-plane center spacing in km. The marginal intervals and fraction below 800 km come from the same 512 correlated orbit draws. These exclude pole drift. Do not use the list as detections, as a weather/visibility calendar or as probabilities of a measurable signal.

## Inputs and conventions

* `hst.npz` stores the median and two interleaved median stacks per Hubble visit in electrons/s, exposure seconds, individual midpoints in MJD UTC and local WCS matrices in mas per pixel. `detect.py` searches these stacks. `forecast.py` reproduces the old-data forecasts. Moon angles are east and north relative to the dwarf. T0 is emission MJD 58178 TDB, with reference tangent point ICRF (195.84°, 24.61°). The plane basis and continuous eccentricity parameters are in `orbit.py`.
* `geometry.csv` gives observer epochs, emission times and JPL Horizons astrometric directions and ranges. Hubble uses the geocenter and Webb uses spacecraft −170. `sightlines.npz` contains the sampled Earth and Sun directions. `encounters.py` refines projected minima near both quarter phases, then converts them back to reception times. `photometry.csv` contains only the published timings, filters, sites and errors from Hromakina et al. Table A.1.
* `webb.npz` holds median 19 × 19 cutouts in two half bands, the full band and a comparison region, plus per-cube SHA-256 provenance. No Webb fluxes enter the Hubble orbit. `occult.npz` holds Horizons geometry and projected station positions and rates. Contact data and coordinates are transcribed in `silhouette.py`.

## Optional raw rebuild, online

Use a separate checkout to avoid overwriting the reference derivatives. Install pypdf (tested with 7.4.2) as well. Allow several GB in ignored `data/cache/makemake`. The commands below run in this directory.

```sh
python obtain.py early reserve
python cutouts.py early reserve
python detect.py
python geometry.py
python encounters.py
python silhouette.py
python webb.py
python verify.py --calibrate
python figure.py
```

[MAST](https://mast.stsci.edu/portal/Mashup/Clients/Mast/Portal.html) supplies public WFC3/UVIS FLCs (13668, 15207, 15500 and 18006) and JWST NIRSpec IFU S3D cubes (1254 and 9453). The raw-download branch checks the public selection and frame counts. Pipeline reprocessing can change file hashes, masks and centroids. Start empty when comparing archive vintages. The offline boundary is **after** centering and image registration, cube collapse and generation of the sightlines. The observing log rebuild uses [arXiv v1](https://arxiv.org/pdf/1904.03679v1). The [Horizons API](https://ssd-api.jpl.nasa.gov/doc/horizons.html) target is numbered body 136472. Astropy uses its bundled Earth orientation and Solar System ephemerides. No proprietary observations are required.

Credit NASA/ESA Hubble, NASA/ESA/CSA Webb, STScI/MAST, NASA/JPL Horizons, the original observing teams and the authors of the published timing tables. The ancillary Gaia coverage query used ESA/Gaia/DPAC. The [journal](JOURNAL.md) records remaining access limits.
