# Reproduce the Pinwheel analysis

## Without archive access

Use a fresh clone on this branch. The verified environment was Python 3.12.14 with NumPy 2.5.5, pandas 3.1.2, SciPy 1.18.1, Matplotlib 3.11.2, Astropy 8.0.3 and requests 2.34.2. Install packages before the offline run. No astronomy cache, credentials or network are needed for either command.

```sh
cd investigations/pinwheel
python3 verify.py
python3 verify.py --details --table /tmp/ledger.csv --figure /tmp/pinwheel.png
cmp ledger.csv /tmp/ledger.csv
```

Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS and MKL_NUM_THREADS to 1 to avoid thread overhead. The quick path checks period recovery, negative and positive controls, the earlier-to-later forecast, orbital sensitivity, matched scans, exposure and night counts, exact historical rank tests and slit displacement. Details add the full star and night tables, deliberately adverse simulations, changing apertures, time windows and quality flags. Figure comparison should use decoded pixels. PNG containers, fonts and antialiasing can vary.

## Rebuild from public observations

```sh
python3 obtain.py --check
```

This separate online path downloads to the ignored repository-level data/cache/pinwheel directory, fits traces, extracts the spectra, builds the time matches and checks all 19 arrays against the reference. Numeric arrays allow floating-point roundoff. Keys and shapes must match. Only `--write` replaces observations.npz. Run in an empty cache to test fresh archive delivery. The original archive check used the downloaded cache. Changes to archive products or availability can affect the rebuild.

- [Gaia DataLink](https://gea.esac.esa.int/archive/) with Gaia DR4, CSV, DATAMODEL_GAIA and VALID_DATA=false. Keep the full transit list so rejected samples can be counted. The IDs and field G values are explicit in [obtain.py](obtain.py). Use EPOCH_PHOTOMETRY and EPOCH_SPECTRUM_XP for the named stars, XP for the eight field references and EPOCH_ASTROMETRY for the target scan angles. Join on source and transit, preserving integer IDs. See the selection and public dispersion calibration in [the journal](JOURNAL.md).
- [Keck archive](https://koa.ipac.caltech.edu/UserGuide/PyKOA/TAPClients.html) via TAP and the public file handles. [keck.py](keck.py) queries within 0.016° of (270.51718°, −23.62838°), then selects the specified instruments, nights, setups and exposure times. Telescope pointings can be offset from the slit position. The archive's object and engineering text can disagree. Keep both WR 104 object and target matches on NIRSPEC. Use Astropy for heliocentric times at Maunakea without online Earth-orientation updates.
- [ASAS-3](https://www.astrouw.edu.pl/cgi-asas/asas_cgi_get_data?180204-2337.7,asas3) target 180204−2337.7. Keep the camera records distinct during identification. Use the median grade-A magnitude in each time window. Missing magnitudes and non-detections are not upper limits.

## Evidence dictionary

Invert the [GaiaXPy DR4 dispersion table](https://github.com/gaia-dpci/GaiaXPy/blob/f3c5b83f2aa3712fe464ad0f471534f816a52623/src/gaiaxpy/config/dispersion/TabulatedDispersionFunction-DR4-v461zv198u.csv) by linear interpolation of wl_nm versus rp_pwl at 45.36 + GRID. Both screen tests use the resulting 17 wavelengths in `compare.WL`, centered on 971.106 nm. Repeat at 32, 33, 34 and 35 for `compare.BLUE`. The extra colour uses `primary_rp` in the identical matched transits. `--details` prints each temperature, emissivity exponent, predicted transmission, required fraction of stellar luminosity and ratio to Lau’s warm component. The last three columns are dimensionless.

Archive bytes stay outside Git. The committed **observations.npz** is a compact reduction. SHA-256 of this copy is `6032b92087409ab81b9dbb9aab1a3487c5573cd282951375eb003ec03bbdc1fc`. The offline path starts after detector masks, extraction and resampling. It does not refit two-dimensional traces from raw images.

| Arrays | What can be replayed |
|---|---|
| visits, transit | 1,415 rows with WR number (−104 denotes the outer star), BJD(TCB)−2455197.5 d, raw G mag, G sample count and signal/noise, scan angle in degrees, XP window class and RP then BP gate/processing flags. Separate int64 transit IDs. |
| bp, rp, bp_field, rp_field, field | Local dispersed count rates, e⁻/s, 17 samples at offsets −4 to +4 in 0.5 pseudo-wavelength units. A rejected strip is NaN. The field index identifies the reference star for each of 516 crossings. |
| crowding | DR4 EPOCH_SPECTRUM_XP_CROWDING, untreated RP blend and contaminant IDs joined by transit ID to the 58 target rows. |
| templates, field_g, primary_rp | Field medians on a 0–60 grid at 0.25 pseudo-wavelength spacing and their catalogue G values. The 58 primary RP profiles on the same grid allow inspection of displaced light. Primary indices use the local strips directly. |
| lris, nirspec and corresponding _key and _frame arrays | Local sky-subtracted counts at nominal, narrower and wider extraction widths. KOA IDs and rows with HJD(UTC)−2450000, trace centre x/y, 99.5th percentile detector count per coadd, median extracted counts, trace residual, rotator setting, pointing RA/Dec in degrees and clipped-pixel count in the LRIS line aperture. |
| spatial, asas | LRIS spatial profiles along the slit, 65 pixels, six spectral strips per exposure as defined by spatial(). ASAS columns give HJD−2450000, MAG_0, MAG_1, corresponding frame errors and exact-designation indicator. |

[ledger.csv](ledger.csv) contains each Keck night. LR and NS identify LRIS and NIRSPEC. Equivalent widths in Å are positive for emission. Low and high are the individual-exposure extrema. Narrow, wide and alt vary the aperture or spectral windows. Clean removes LRIS saturation and weak traces. The dx columns are continuum minus line centroids in detector pixels for three extraction radii. V, number and lag give the matched ±3 d median, number of records and nearest signed ASAS minus Keck lag in days, even when no match qualifies. Day and week use ±1 and ±7 d. Large switches aperture. All617 includes seven alternative camera designations. Empty cells are unavailable.
