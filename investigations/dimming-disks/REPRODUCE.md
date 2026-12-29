# Reproduce the two disk measurements

## Offline

From the root of a clean checkout, with Python 3.12, NumPy, SciPy, pandas, requests and Matplotlib installed, run

```sh
cd investigations/dimming-disks
python verify.py
python figure.py
```

Both scripts also accept their full paths from outside the directory. No downloads, local archive or credentials are needed. The analysis environment used NumPy 2.5.5, pandas 3.1.2, SciPy 1.18.1, Matplotlib 3.11.2 and requests 2.34.2. Set `OPENBLAS_NUM_THREADS=1` and `OMP_NUM_THREADS=1` before starting for the numerous small fits. Figure fonts and compression can vary by platform.

[verify.py](verify.py) checks the file digest and identities, reconstructs the leave-star-out response from 35,055 normalized strips, runs the benchmark directions, 1,180 injection cases, 873 field-switch tests, both time splits, grouped errors, competing laws and matched controls. It also reprojects the VLT images and fits Sky Mapper from separate strips. Expect **two failed planned screens** and directions near 118° and 104°. [figure.py](figure.py) reads the measurements directly. No fitted curves, table scores or coordinate labels need to be copied from a terminal.

### What is in [scans.npz](scans.npz)?

Load with `numpy.load(..., allow_pickle=False)`. All identifiers are strings. Read the three main tables with `s, p, a = stage.load(stage.ROOT / "scans.npz")`.

| Keys | Contents and units |
|---|---|
| `a_*`, `field0/1`, `selection` | Per-source astrometric, photometry and image counts, ordered control IDs by field, and every target transit with its inclusion decision. Reference astrometry is intentionally absent. Suffix 0 denotes T Cha, 1 denotes RY Lup. |
| `s_*` | One row per passage after preliminary cuts. `tid` joins to strips, `sid` identifies the star. `mjd` is barycentric G time in days (TCB, archive value + 55197), `pa` the median scan angle in degrees east of north. `mag`, `color` are G and BP−RP, `sn` the G signal-to-noise, `n` the CCD count. `cls`, `row`, `fov` give the observing mode. |
| `s_al`, `s_err`, `s_cf`, `s_nu`, `s_plx` | Median along-scan position and internal error in mas, color factor, astrometric effective wavenumber and along-scan parallax factor. `multi` and `blend` are archive flags. |
| `p_*`, `af_flags` | Per-CCD strip number, gate, sample width in mas and `p0…p17` normalized samples after outer-background removal. Two image processing words per strip, stored as signed 16-bit integers. |
| `sm_id`, `sm_pix`, `mapper_flags` | Corresponding 18-sample Sky Mapper profiles and flags for eligible passages. |
| `obs{j}_*`, `blocks{j}` | ESO file IDs, MJD-OBS (UTC), modulator state and position angle. Complex tangential-frame Q+iU per derotator block, 129 × 129 at 12.25 mas/pixel, north up with array origin lower left. Before fitting the constant phase. |
| `neighbors{j}`, `sky{j}` | DR4 IDs, RA and Dec (degrees), G, BP−RP, parallax (mas), RUWE within 18″. |
| `match{j}`, `band{j}`, `asas{j}` | Matched Gaia ID of the passage, ground band, median BJD minus 2400000.5, flux (mJy) and number of exposures. |

### Compact replay versus archive rebuild

The offline boundary is the background-corrected Gaia strip and the sky-aligned VLT polarization block. To test the extraction itself, use the same directory, enable public archive access, install Astropy (8.0.3 here) and provide GNU gzip with Unix compress support. On Windows the ESO reader uses WSL Ubuntu-20.04 for `.Z` decompression. The ESO download is large. Raw inputs and caches stay under the repository's ignored `data/cache/dimming-disks/`.

```sh
python stage.py calibrate
python stage.py train
python polar.py
python stage.py export
```

The first command can be run before requesting any target data. It rebuilds the comparison-only ledger and injection table. The second builds the combined ledger and prints the training subset. The third fetches 159 ESO files and forms the Stokes maps. The last command joins the flags, projections, ground ties and nearby-source lists. It writes a separate cached archive and compares it with the committed arrays (identifiers exact, numeric tolerance 10⁻⁵ relative plus 10⁻¹⁰ absolute). Never replace the reference to make a discrepancy disappear. The comparison can flag archive updates, including changes to ASAS-SN photometry or the order of equal-distance control candidates.

* [obtain.py](obtain.py) gives the exact Gaia ADQL and DataLink parameters. DR4 `EPOCH_IMAGE`, `EPOCH_PHOTOMETRY` and `EPOCH_ASTROMETRY` use `VALID_DATA=false` followed by explicit cuts in [reduce.py](reduce.py). The [image data model](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_image.html) defines readout order and flag words. Require acquisition code 64, exactly 18 AF samples, valid central peak and a positive background-subtracted sum. Shape fits do not require Gaia's point-source fit to succeed. A separate first-word-zero sensitivity rebuilds the calibration.
* [shape.py](shape.py) contains the field calibration. [tests.py](tests.py) defines the primary statistic and split, [forecast.py](forecast.py) the two training predictions, [checks.py](checks.py) the motion and design checks. [inject.py](inject.py), [switches.py](switches.py) and [scaling.py](scaling.py) contain the controls and physical alternatives. [mapper.py](mapper.py) isolates the second detector.
* [polar.py](polar.py) selects ESO raw SPHERE observations by block 200376213 and 200383696, with no extra selection among OBJECT and OBJECT,CENTER products. [external.py](external.py) queries ASAS-SN Sky Patrol V3. The [journal](JOURNAL.md) records the literature, time ordering, data losses and limits.

Data credit goes to [ESA Gaia](https://www.cosmos.esa.int/web/gaia) and the [Gaia Data Processing and Analysis Consortium](https://www.cosmos.esa.int/web/gaia/dpac/consortium), ESO Paranal programmes 096.C-0248(C) and 097.C-0523(A), and [ASAS-SN](https://asassn.osu.edu/). SIMBAD, VizieR and the AAVSO International Variable Star Index supplied cross-identifications.
