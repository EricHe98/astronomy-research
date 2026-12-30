# Reproduce KIC 9832227

## Offline

Run in a fresh checkout with Python 3.12. Install the packages before disconnecting. The two scripts only read this directory and the figure script replaces `clock.png`.

```sh
cd investigations/red-nova-clock
python3 -m pip install numpy==2.5.5 pandas==3.1.2 scipy==1.18.1 matplotlib==3.11.2
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 verify.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 figure.py
```

Keep assertions enabled. Expect a final PASS. The verifier tests the visit counts, benchmark search, 4,608 orbit additions, free period search with block flips, orbital mass and velocity geometry, Kepler timing extraction and comparisons, ground and TESS failures, uncertainty propagation and the actual long-orbit fits. It does not query an archive, reread any paper, recalibrate raw images or reproduce the Gaia consortium's pipeline. [The journal](JOURNAL.md) separates choices made before and after looking at data.

## Evidence and time conventions

* [File ledger](frames.csv) gives original FITS names, SHA-256, segment numbers and raw/used counts. The [Kepler](kepler.npz) and [TESS](tess.npz) arrays retain all finite, quality-zero long-cadence or sector measurements in the selected products. Arrays `t`, `ppm`, `id` store rounded (BJD TDB − 2455000) × 10⁷, relative SAP flux after dividing by the segment median and subtracting one in parts per million, and quarter/sector. Use `timing.light()` to decode. There are 59,463/69,778 and 149,359/160,836 samples. Kepler is Q0–17 at about 29.4 min. TESS is SPOC 120 s in S14/15, 40/41 and 54/55, QLP 200 s in S74/75 (v02) and 81/82 (v01). Use one product per interval. Symmetric integration reduces the harmonic amplitudes but preserves phase in a stationary waveform. The fits use free amplitudes and exposure midpoints. No deconvolution of changing spots or raw pixel analysis.
* [Historical timings](history.csv) transcribes all 39 rows of [Kovács et al. Table 1](https://arxiv.org/pdf/1909.00255). The first column is BJD − 2450000, the second is the rounded midpoint in BJD − 2455000, span is a half-range in days, and the five delays and their errors are minutes. The verifier checks the transcription's normalized SHA-256. The forecast uses the Table 3 coefficients in [sky.py](sky.py), sine then cosine. The timing ephemeris is 2454953.949183 + 0.4579515 E in BJD. The Villanova [comparison ledger](comparison.csv.gz) uses its own periods and epochs. Each row gives 24-day block, count, mean time, harmonic 2/4/6 delays (min) and relative second-harmonic amplitude. Only the clock extraction from those 65 full downloaded light curves requires the online rebuild.
* [Gaia target](target.csv.gz), [BH2](benchmark.csv.gz) and [field stars](controls.csv.gz) give one row per transit including failures. `n` counts retained AF CCDs, `angle` is the scan angle in degrees, `al` the median along-scan coordinate in mas and `par` the dimensionless parallax factor. Use only n ≥ 3. Epoch astrometry uses TCB ns since MJD 55197 plus the barycentric correction, transformed to reduced barycentric TDB in `mjd`. The orbital epoch is periastron relative to J2017.5 (MJD 57936.375 TCB). Apply the linear TCB–TDB scale to the period too. [Gaia's data model](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_non--single_stars/ssec_dm_nss_two_body_orbit.html) gives the column-major upper correlation triangle and the order for bit index 8191. [Orbit projection](orbit.py) uses east, north and away, with receding positive. The velocity dates are reduced BJD TDB around 00 h. The [36 RVS rows](rvs.csv) use archive `obs_time_rv` in days since MJD 55197. These are blended pipeline estimates.
* [ASAS-SN](asas.csv.gz) retains all 4,680 rows from the public V3 light curve for star 35358540. The fit uses supplied BJD, flux, uncertainty, camera, quality and band. Band and camera offsets absorb constant zero points. Only the variation within the ground series is used to check the short wave.

## Optional rebuild from public services

Use a separate checkout to avoid overwriting the archived data. Network access, archive availability and additional packages are required. The downloaded products go into the repository's ignored `data/cache/red-nova-clock/`. Leave the published history transcription in place.

```sh
python3 -m pip install requests==2.34.2 astropy==8.0.3
python3 obtain.py
python3 comparison.py
python3 verify.py
python3 figure.py
```

[obtain.py](obtain.py) contains the ESA DataLink requests with VALID_DATA=false, the TAP field and NSS queries, MAST inventories, URLs and filters. The mission positions are compressed before storage. The original CCD arrays, spectrum samples and image headers are not bundled. [comparison.py](comparison.py) uses the VizieR Kirk catalog and [Villanova](https://keplerebs.villanova.edu/) long-cadence data. [checks.py](checks.py) makes the 61-window series, [ground.py](ground.py) fits ASAS-SN and [alternatives.py](alternatives.py) tests the physical alternatives. If archive revisions change the input rows or product hashes, compare the ledger and derived arrays before adopting new results. Network access is also needed to repeat the literature checks.

## Credits

This work uses data from the [ESA Gaia mission](https://www.cosmos.esa.int/web/gaia) processed by DPAC, the NASA Kepler and TESS missions archived at [MAST](https://archive.stsci.edu/), the MIT Quick-Look Pipeline, [Kirk et al. 2016](https://doi.org/10.3847/0004-6256/151/3/68), CDS VizieR and SIMBAD, and the AAVSO International Variable Star Index.

ASAS-SN Sky Patrol V3, release `85548276addd484b`, serve ID `59a069d24cd114b7`. Credit Shappee et al. (V1.5 and V3, in preparation), [Kochanek et al. 2017](https://doi.org/10.1088/1538-3873/aa80d9) and [Shappee et al. 2014](https://doi.org/10.1088/0004-637X/788/1/48). [Survey acknowledgments and support](https://asassn-v3.ifa.hawaii.edu/docs/citation.html).
