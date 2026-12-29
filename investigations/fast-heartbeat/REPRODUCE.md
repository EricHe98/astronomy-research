# Reproducing the two wave tests

## Offline

In a fresh clone start at the repository root. Use Python 3.12 with NumPy, SciPy, Astropy, pandas, requests and Matplotlib. The last package is needed only for the figure. The tested environment used Python 3.12.14, NumPy 2.5.5, SciPy 1.18.1, Astropy 8.0.3, pandas 3.1.2, requests 2.34.2 and Matplotlib 3.11.2. Use single-threaded BLAS for the many small fits.

```sh
cd investigations/fast-heartbeat
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python verify.py
python figure.py
python verify.py --field-ledger > /tmp/heartbeat-gaia.csv
```

The first two commands also run from the repository root with the directory prefixed to each script. The optional third command writes 2,919 Gaia dispositions to stdout. On Windows choose a local output path and set the two thread counts as environment variables. No credentials, archive cache, PyArrow or network are required. A figure redraw replaces `waves.png`. Font and rendering versions may change PNG bytes.

The verifier refits the four seasonal light curves, sector and orbital-block uncertainty tests, close tones, comparison stars, ground aliases, sampling and injection tests. It searches all eligible Gaia sources, re-finds the slow TESS controls in the stored detector maps and checks the fast-wave ranks and recovery counts. The control-frequency image searches and insertion into raw pixel streams are reduced evidence on the offline path. Recomputing them requires the archive path below.

## Evidence and conventions

- `light.npz` stores all 43 sector identifiers, detector centres, raw counts and science hashes. The 40 partially or fully illuminated cutouts have per-sector sky coordinates in 21″ pixels, good-pixel masks, duration weights, cadence in days and signal maps. The first axis within each map indexes 7.00612, 14.01223, the two eclipse fundamentals, their doubles, 0.762049, 1.24940, the heartbeat trough and 0.73104 cycles/day, in that order. The trough uses the last qualifying event per sector for localization. The depth table uses all qualifying events. `maxima` and `individual` put the actual search first, then 140 comparisons in `spatial.NEAR` order. `trial_*` retains the two original sets of sector fits, including the spatial weight and 1.2-, 2- and 3-pixel apertures.
- `hours` columns are BTJD (BJD TDB − 2,457,000), matched count rate, two-pixel-aperture rate, sector, represented days and relative median field brightness. TESS times are read from TIME. The reference minimum is BJD 2458340.66829 with a fixed 32.83016-day period. Fast fits average a sinusoid over TIMEDEL with a sinc factor. At 31.49 hours a full hour of averaging attenuates amplitude by under 0.2%. The slow fits use the mean timestamp and leave this small attenuation in the measurement.
- The ground arrays `g0` through `g6` store BJD TDB − 2,457,000, mJy and integer camera index into the corresponding `c*` array. The first five follow `ground.IDS`, then target difference g and target V. Each row is a camera-day mean with equal exposure weights. We keep quality-zero measurements before 2,461,364, a common boundary beyond all four intervals. OGLE arrays store the reported HJD, magnitude and uncertainty. Heartbeat times have the archive offset 2,450,000 removed. We use HJD as supplied for frequency checks and never transfer absolute OGLE phase to TESS.
- `field.npz` includes Gaia source IDs as signed 64-bit integers, east/north offsets in arcseconds, mean G magnitude and counts indexing concatenated time, flux and strict-quality arrays. Times start as G observation days from JD 2,455,197.5 TCB. Astropy converts to TDB before subtraction of 2,457,000. We keep the native float32 flux. The half, nominal and double scores in the ledger have the normalization described in the [journal](JOURNAL.md).

## Archive rebuild

Also install PyArrow (tested with 26.0.1). Allow several GB of free space. From the investigation directory, run `python assemble.py`. This obtains missing raw inputs, invalidates derived caches, rebuilds both products and compares the arrays. It does not replace either reference file. Only use `python assemble.py --write` to deliberately make new references in a separate working copy. All cache paths are under the clone’s ignored `data/cache/fast/`.

1. `obtain.py` requests 17 × 17 NASA [TESSCut](https://mast.stsci.edu/tesscut/) cutouts at the recorded coordinates. The 43 FITS total about 1.72 GB. Each SHA-256 covers TIME, QUALITY and FLUX in row order as little-endian float64, int32 and float32, with NaNs normalized. We separately check sector, time standard, footprint and derived results. `spatial.py`, `locate.py`, `calibrate.py` and `transfer.py` rebuild maps, searches and synthetic tests. The location method follows the principle of [Higgins & Bell](https://arxiv.org/abs/2204.06020) with a simple spatial template instead of the calibrated instrument response.
2. `ground.py` downloads [OGLE](https://www.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/) eclipsing and heartbeat series and [ASAS-SN Sky Patrol V3](https://asassn-v3.ifa.hawaii.edu/docs/citation.html) products. We record original response hashes. The server can append a live tail or change its banner. Raw hash differences are reported, and all retained rows must still agree. The compact evidence fixes this analysis to the retrieved release.
3. `gaia.py` includes the complete Gaia DR4 ADQL. It intersects a 0.052° cone with the search square. For [epoch photometry](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry.html), all source IDs fall strictly within the second row group of [one ESA partition](https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/data/region=801103/sector_001/EpochPhotometry_801103_001_004.parquet). Three byte ranges retrieve the footer, identifiers, counters, G times and fluxes, and the transit warning flags. The script checks each range and hash and requires exactly one row per source and transit. This replaces the much slower source-by-source route. For the first 512 IDs, 26,903 transit keys matched the Gaia DataLink VALID_DATA=true export with identical reported times and float32 G fluxes.

## Credits

NASA’s TESS mission is funded by the Science Mission Directorate. Data came from MAST at STScI. This work uses data from the [ESA Gaia mission](https://www.cosmos.esa.int/web/gaia), processed by DPAC with support from national institutions and the Gaia Multilateral Agreement. Credit the OGLE team, [Wrona et al. 2022](https://doi.org/10.3847/1538-4365/ac4018) and [Pawlak et al. 2016](https://arxiv.org/abs/1612.06394).

Credit Sky Patrol V3 (Shappee et al., in preparation), [Kochanek et al. 2017](https://doi.org/10.1088/1538-3873/aa80d9) and [Shappee et al. 2014](https://doi.org/10.1088/0004-637X/788/1/48). Default release `85548276addd484b`, serve ID `59a069d24cd114b7`. Subtracted release `545c5a6c6a4598b7`, serve ID `323dcb2d955c0a18`. ASAS-SN receives support from the Gordon and Betty Moore Foundation (GBMF5490, GBMF10501), Alfred P. Sloan Foundation (G-2021-14192, G-2026-79678) and US NSF (AST-2407205).
