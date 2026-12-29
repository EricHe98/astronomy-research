# Replaying the HH 211 comparison

## Offline from a clean checkout

Use Python 3.12. The tested environment uses NumPy 2.5.5, SciPy 1.18.1, Astropy 8.0.3 and Matplotlib 3.11.2. Install those dependencies before going offline. From the repository root on Linux run

```sh
cd investigations/hh211-shocks
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python3 verify.py
python3 verify.py --audit
python3 figure.py
```

The ordinary run refits all 30 two-epoch comparisons, checks the signed table and flags, repeats the detector checks including the all-flags veto and the changing-brightness rival, and tests the short F444W prediction. The audit also runs 192 synthetic pairs and 36 detector-mask trials. Use `python3 verify.py --write` only to intentionally replace [motions.csv](motions.csv). The verifier normally compares values to 0.000003 absolute tolerance, without writing a new reference. Rendered fonts may vary across systems. The [figure](shocks.png) uses the science cutouts, without a separate plotting dataset.

[stamps.npz](stamps.npz) is a compressed derived product. Its SHA-256 is `25fb0548d3e0eb5eeaad1b71614fd631c849aa535bb92b169ca5fd8bbf4514df`. Read with `numpy.load` without pickle.

| Array | Meaning |
|---|---|
| `images212`, `images470` | Table 1 site × epoch × north × east, centered tangent cutouts in MJy/sr at 0.032″ and 0.062″. Epoch 2 centers include the field translation. |
| `ties*` | Rows of paired east, north (arcsec from 55.990°, +32.012°), local positive flux sum and two second-moment eigenvalues in pixel², repeated for epoch 2. |
| `mjd*`, `hashes*` | Mosaic MJD-AVG and SHA-256 of the uncompressed big-endian SCI data bytes for each narrow-band epoch. |
| `coverage*_0`, `coverage*_1` | Fraction of each bow’s context stamp covered per input bit in each epoch. |
| `early*`, `late*` | Individual calibrated detector exposure × bow (BS4, BS3) × north × east, resampled once using the detector WCS. Missing pixels are NaN. |
| `clean*_0`, `clean*_1` | Same detector order, bilinear SCI interpolation using only finite pixels with DQ = 0. |
| `neighbor212`, `neighbor470`, `neighbor_dates*` | F210M and F466N, respectively, on the matching short and long grids. Bow × epoch × north × east and start/end times in MJD. |
| `intermediate`, `intermediate_dates`, `local_dates` | F162M bow cutouts at 0.032″, mosaic start/mean/end MJD and local 4866 detector exposure start/end MJD. |
| `field`, `broad`, `broad_dates` | Rotated 2022 F470N overview, 2024–25 F444W cutouts and full start/end MJD brackets. |

In the table, filter numbers denote F212N, F470N, F444W, F210M, F466N and F162M. Coordinates are J2000 degrees. All offsets are arcseconds. East and north are in the registered frame for F212N and F470N and in the archive frame for the other four filters. The outward projection is reversed for 2R and 1R. Cross is the perpendicular axis obtained by rotating the outward vector counterclockwise on an east-right, north-up grid. The final ten columns are outward shifts under the six radius/filter and four half-aperture checks. The peak gap is the integer-grid correlation advantage over the best shift farther than 0.14″. A pass denotes a usable match under the screen, without certifying the absolute reference system. F444W uses the same two sites but a shorter interval.

## Optional archive rebuild

Add Requests 2.34.2 and run `python3 bundle.py` in the same directory. It reads public [MAST](https://mast.stsci.edu/) JWST products by HTTP byte range and compares the reconstructed arrays with the checked-in bundle. It needs roughly 1 GB of cache plus working memory for the largest mosaic. The offline replay does not rerun source detection, the original WCS transformation or the archive pipeline. To repeat from the network use a fresh clone. The rebuild reuses requested ranges of the correct length in `../../data/cache/hh211/`. Only `--create` makes a new bundle and it refuses to overwrite an existing one.

| Program and observation | Epoch | Mosaic filters and role |
|---|---|---|
| `jw01257-o003_t005` | 2022-08-28 | F212N and F470N, first epoch, plus F210M, F466N and F162M |
| `jw04531-o001_t001` | 2025-01-24 | F212N and F470N, second epoch, plus F444W, F210M and F466N |
| `jw04866-o001_t001` | 2024-08-30 to 09-16 | F444W and F162M, only the rows covering the two bows |

[obtain.py](obtain.py) and [broad.py](broad.py) specify full product names. [bundle.py](bundle.py) checks context bit order against calibrated filenames in the recorded associations. [native.py](native.py) lists detector products and reads the needed SCI and DQ rows. [register.py](register.py) detects and matches compact field peaks, checking the local linearization against the mosaic WCS at stamp corners. [motion.py](motion.py) fits the shifts and the gradient rival. [calibrate.py](calibrate.py) contains the controls and injection seed. [verify.py](verify.py) combines the measurements and checks thresholds.

For the local dates query ESA JWST ObsCore at both Table 1 centers, filter to 4866 calibrated F150W2/F162M frames, and check the two overlapping frames in broad.py. The mosaic mean includes other IC 348 fields. The narrow-band reductions used CAL_VER 3.0.0 and CRDS jwst_1584.pmap. Archive reprocessing may change filenames, byte lengths, context planes and astrometry. An association, hash or array mismatch calls for comparison with the archived cutouts before updating any reference. The compressed file digest itself can change with the encoder. The rebuild compares numerical arrays and the four narrow-band SCI hashes.

Data from the NASA/ESA/CSA James Webb Space Telescope, programs 1257 and 4531 (Thomas P. Ray) and 4866 (Kevin Luhman), retrieved from the Mikulski Archive for Space Telescopes at STScI. The figure is a new rendering of those data. [Analysis chronology and prior work](JOURNAL.md).
