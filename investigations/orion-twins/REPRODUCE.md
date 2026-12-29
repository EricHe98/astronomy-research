# Replay the changing eclipse gap

## Offline

Use Python 3.12 in a fresh environment. The replay takes no credentials and reads no archive cache. The tested environment used Python 3.12.14 and the following packages. After installation, disconnect the network.

```sh
python -m pip install numpy==2.5.5 scipy==1.18.1 pandas==3.1.2 astropy==8.0.3 matplotlib==3.11.2 requests==2.34.2
cd investigations/orion-twins
python verify.py
python figure.py
python verify.py --full
```

The first command in the investigation prints the controls, every TESS time, missing cycles, timing shifts and competing models. Look for 22 timings, **23.45** held-out gain and **0.2654°/yr** conditional on the published geometry. The figure command redraws `eclipses.png`. The slower last command also regenerates all translated signals on real TESS residuals and all 256 infrared residual flips. Allow several minutes. Offline reproduction begins at extracted photometry and event maps. Re-extracting the sky images is a separate test.

## Evidence

[observations.npz](observations.npz) is an ordinary NumPy archive. The verifier checks its SHA-256 before loading. All times named `t` are BJD(TDB) minus 2450000 in days. Timing residuals in hours refer to A = 3376.74284 + 9.77959835 × cycle and B = A + 3.244. Negative means early.

- `old_*` holds every published ground measurement, original HJD, band, differential magnitude, I error and observation code. Codes are retained even where they disagree with the date ranges in Stassun's Table 3. `benchmark.py`, `early.py` and `geometry.py` recover and fit the original clock. [VizieR I](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/ApJ/664/1154) and [JHK](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/ApJ/699/1196).
- `bd98_t` and `bd98_y`, for example, contain the time and three extracted fluxes in electrons/s. Columns are the deblended series, target-only fit and deblended fit without temporal components. `image` is one flattened 15×15 loss map per passing eclipse in cycle order. `psf`, `xy`, `nei` and `pos` describe the target response, pixel position and neighbor responses and coordinates. `par` and `jw` label the two benchmark binaries. [TESSCut](https://mast.stsci.edu/tesscut/) times are already barycentric. Use the median cadence per sector for the exposure, 30, 10 and 3⅓ min, with nine integration points. The science hash uses TIME converted to the common day scale, FLUX, QUALITY and the target's fractional detector location, excluding generated archive metadata.
- `static` and `moving` hold phase translation in days, counts of A and B, error in recovered gap (hours), and the smaller mean depth S/N across the two types in unmodified off-phase data. See `trials.py` and `campaign.py`. The simulations test the downstream timing algorithm on extracted residuals. They cannot test light lost in the pixel extraction.
- `wbd`, `wpar`, `wjw` contain IRSA catalog photometry. `ir_*` identifies [NEOWISE](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec2_2.html) exposures for forced photometry. `forced[frame,method,star]` has column-corrected and plain-plane relative flux for the target (star 0) and 35 field objects. NaN marks unusable cutouts. `stars_*` gives their sky positions and brightness. `signs` gives fitted differential shift and gain per null realization. The converted times include the [NEOWISE midpoint correction](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec2_2.html) (subtract 1.57 s before MJD 57196.47882488 and 0.57 s thereafter). Use Earth's center for light travel time. Subsecond spacecraft terms and seconds-long integrations are negligible here.
- `gaia_*` and `ztf_*` are ancillary. Gaia times are converted from BJD(TCB) − 2455197.5. ZTF and legacy HJD are assumed UTC. The original clocks and quality fields remain available. [Gaia archive](https://gea.esac.esa.int/archive/) source 3017245105609559168, [ZTF DR24](https://irsa.ipac.caltech.edu/docs/program_interface/ztf_lightcurve_api.html) ID 408204400007673.

For example, inspect the raw numbers behind the last TESS point from this directory.

```python
from verify import FILE, table_data, np
from timings import stats
v = table_data(np.load(FILE), 110)
print(stats(v["t"], v["y"], 110).query("phot == 0"))
```

## Re-extract with network access

```sh
python build.py ../../data/cache/orion-bd/rebuilt.npz
python verify.py --compare ../../data/cache/orion-bd/rebuilt.npz
```

The builder writes into the ignored cache and a separate output file. Public endpoints can time out or revise products. The ledger's `archives` records raw tabular and engineering-file hashes. `strips` identifies WISE intensity cutouts by content, position and zero point in inventory order. The comparison checks all array names, hashes, shapes and non-numeric values, allowing small floating-point tolerances. Investigate mismatches before using new products.

To repeat the companion check, query Gaia DR4 `gaia_source` for parallax, parallax_error, ruwe and ipd_frac_multi_peak at the source ID above. Check the ID in `nss_two_body_orbit` and `nss_acceleration_astro` and both corresponding `_supp` tables. Those context queries are outside the offline timing fit.

This research uses NASA TESS data at MAST, NASA/IPAC IRSA's WISE and NEOWISE products, ESA Gaia data processed by DPAC, ZTF, and published tables served by CDS VizieR. [Gaia acknowledgments](https://www.cosmos.esa.int/web/gaia/acknowledgements) · [IRSA acknowledgments](https://irsa.ipac.caltech.edu/ack.html) · [MAST data use](https://archive.stsci.edu/publishing).
