# Reproduce the Lighthouse comparison

## Offline

From a clean clone with Python 3.12 and the packages below installed, run these commands from the repository root. No archive cache, credentials, CIAO, SAS or internet connection is needed. The scripts also run from their own directory.

```sh
python investigations/lighthouse/verify.py
python investigations/lighthouse/figure.py
```

Test environment uses Python 3.12.14, NumPy 2.5.5, SciPy 1.18.1, Astropy 8.0.3, Matplotlib 3.11.2 and requests 2.34.2. Requests is imported by the acquisition modules. Set OPENBLAS_NUM_THREADS=1, OMP_NUM_THREADS=1 and MPLBACKEND=Agg. The full parameter scan can take several minutes. The verifier checks the archive digest, recomputes both reference fits, derives the displacements, compares [motion.csv](motion.csv) within 0.01″, reruns positive and null controls, challenges the geometry and checks the XMM comparison. The figure script refits the early profiles before redrawing [ridge.png](ridge.png). The file is written beside the script. Font rasterization may differ across systems.

### What is in the evidence

[profiles.npz](profiles.npz) is a losslessly compressed set of derived arrays. The verifier checks its SHA-256 before loading. Inspect the complete source manifest with this command from the study directory.

```sh
python -c "import numpy as np; a=np.load('profiles.npz',allow_pickle=False); print(*zip(a['source'],a['sha256']),sep=chr(10))"
```

* The 40 entries are 29 target and 3 benchmark Chandra Level 2 event lists plus 4 MOS event lists and their 4 exposure maps. Two 2002 coverage-only pointings outside the footprint have a separate check below.
* Chandra n+ObsID holds counts along × across × band (330 × 180 × 2), edges 0–330″ and −90 to +90″ at 1″, 1–3 and 3–7 keV. e+ObsID is the dimensionless on-chip fraction. meta+ObsID contains ObsID, approximate mid-MJD from the Chandra mission time reference, exposure in seconds, roll in degrees, east and north anchor relative to the tangent point (arcsec), core count and two statistical centroid errors. Time precision is needed only for decade-scale differences. Benchmark keys are ObsIDs containing registered east/north positions in arcseconds within 20″ of MAXI.
* fieldA/B, anglesA/B and rotcountsA/B store field reference positions and photon counts on the rotation grid. The counts and positions allow the alignment test to replay. Selecting these peaks afresh requires the full event lists. mos and alltimes prefixes store screened and unscreened strip counts (c), relative exposure weighted by elapsed seconds (t) and metadata (h, approximate MJD, core offset, accepted field counts and seconds). The order is 2013 MOS1, MOS2, then 2014 MOS1, MOS2.
* In [motion.csv](motion.csv), count_se is Poisson-only and working_se is the square root of the covariance diagonal including the 1″ shared term. The verifier uses the full covariance. Forecast columns run in nested order (60 yr/38°, 66 yr/50°), (direct, light time), (7, 6.3 kpc), (−1, +1 rotation sense). All shifts and errors are in arcseconds. Run `python verify.py --write` only to regenerate this CSV.

## Optional public-archive rebuild

This path uses the network. Work in a fresh checkout from the study directory so previously reduced files cannot mask a new download. The scripts use the ignored repository data/cache/lighthouse directory. Only the optional `archive.py --write` replaces the bundled evidence. Leave it out for a comparison with the reference.

```sh
cd investigations/lighthouse
python obtain.py control old discovery reserve edge
python field.py
python control.py
python reduce.py old discovery reserve
python mos.py
python archive.py
```

[obtain.py](obtain.py) enumerates the ObsIDs. Sources are the [Chandra Data Archive](https://cxc.cfa.harvard.edu/cda/) and [HEASARC](https://heasarc.gsfc.nasa.gov/FTP/chandra/data/byobsid/) primary ACIS Level 2 products, plus the [XMM archive](https://heasarc.gsfc.nasa.gov/FTP/xmm/data/rev0/) PPS MIEVLI0000 and EXPMAP4000 files in [mos.py](mos.py). The coverage audit used [HEASARC TAP](https://heasarc.gsfc.nasa.gov/xamin/vo/tap) with the following footprint. Later releases can change the roster. Reprocessing can change event positions and file hashes. The comparison checks source filenames, byte digests and regenerated arrays, so investigate any difference before replacing a reference.

```sql
SELECT obsid, name, ra, dec, time, detector, exposure, pi, proposal, public_date, status
FROM chanmaster
WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',165.4375,-61.0277,0.25))
ORDER BY time
```

The evidence starts after sky projection, pointing correction and spatial binning. The online rebuild recomputes those steps. Verify independent calibration with CIAO/SAS before using these products for a flux measurement. Data credit to NASA/CXC, the Chandra observing teams, ESA XMM-Newton and the HEASARC archive. See the [journal](JOURNAL.md) for eligibility, caveats and links to the observational literature.
