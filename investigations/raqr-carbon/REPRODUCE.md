# Reproduce the R Aquarii measurements

From the repository root, use Python 3.12 with NumPy 2.5.5, SciPy 1.18.1 and Matplotlib 3.11.2. The offline commands require neither an archive account nor an existing cache.

```sh
cd investigations/raqr-carbon
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python3 verify.py
python3 verify.py --audit
python3 figure.py
git diff --check
```

The default replay rebuilds the ledger in memory and checks it against disk, runs the COS recoveries and checks the forecast failures, imaging, spatial predictions, calibration stars and spectral alternatives. The extra-light table gives the strip width, focal position, maximum point-standard fraction and minimum required added-light fraction at the measured and upper-envelope flux ratios. The audit also runs the historical IUE injections, GHRS comparison and WFC3 strip tests. The figure reads only the reduced arrays. Compare decoded pixels across renderers. Use `python3 verify.py --write --audit` only to intentionally replace the table.

## From public products

Add Astropy 8.0.3 and Requests 2.34.2. In the same directory run `python3 obtain.py`. It caches identified FITS files in the ignored repository `data/cache/` directory, reconstructs the arrays and compares them to the committed evidence. Allow several GB free for a fresh download. The original build used Python 3.12.14 and these package versions. Future archive reprocessing can change an array or header. Investigate differences before explicitly replacing the snapshot with `python3 obtain.py --write`.

* [MAST](https://mast.stsci.edu/) cones and selection are recorded in the [journal](JOURNAL.md). [targets.csv](targets.csv) freezes the 36 original metadata records, including six excluded non-public settings. The extra public 2026 G160M entry is the last member of the zero-exposure association. The later-added camera and monitor IDs are in `obtain.py`.
* The seven NEWSIPS MXHI products use order 89 and adjacent orders 78–100 for the two calibration spectra. Use the one-based STARTPIX convention in [the NEWSIPS guide](https://archive.stsci.edu/iue/manual/newsips/node155.html). The main historical integrals include flagged line samples explicitly, with omission and interpolation as challenges. GHRS GO 4162 (A. Michalitsianos) uses c0f/c1f and, where the lines fall on the detector, c2f/cqf.
* COS GO 17451 (R. Sankrit) uses the association x1dsum products. G160M/1611 uses positions 1–4. G130M/1291 is auxiliary. G185M/1913 and G225M/2325 use stripe B, the sums and the two x1d members identified in the jitter files. The only G230L data with exposure are from 2024 and cannot supply a repeated measurement. One 2024 setting was interrupted. Six of the 18 public COS settings have usable spectra in 2024, two in 2025 and two in July 2026. Exposure comes from the calibrated rows and headers, not scheduled archive time.
* The eight NUV time-tag cuts retain 0.05 Å bins × single detector rows, for events inside the good-time interval with no serious flags (mask 152). Subtract the trace at XFULL using SP_LOC_B and SP_SLP_B. The 57-row extraction and wider 91-row check use the same photons. The eight far-UV detector maps are raw clean-event diagnostics with DQ = 0. Their grid-wire sensitivity disqualifies them as calibrated flux estimates. Primary FUV spectra use SDQFLAGS 8346 and positive weight. A common straight continuum on 1542–1557 Å excludes the two velocity windows. The same linear operator propagates formal errors, including continuum covariance. The off-line controls use ten disjoint 15 Å intervals, each with 32 mock profiles from the smoothed longer-wavelength line, stretched by 0.8–1.12, shifted by ±25 km/s and given signal-dependent noise. These trials test extraction against real backgrounds.
* Imaging uses the two 52 s frames in each successful BOA/MIRRORA rawacq file. The rates subtract mean counts in a 75–100 pixel annulus, repeated with 60–75 and 85–100 pixels. We record the failed 2025 acquisition. For M. Karovska’s GO 16055, 16312 and 17222 use WFC3 FQ232N drizzled science and weight cutouts. Project along the COS orientation using the local CD matrix, 5 × 5 subpixels, a 2–3″ sky annulus and a 0.10″ FWHM smoothing kernel for peak identification.
* The G191-B2B control uses all six public COS sensitivity-monitor sequences returned in MJD 60100–61320 for G185M and G225M (16937, W. Fischer, and 17319, 17618, 17936, J. Hernandez). Select the recurring 1921 and 2410 settings with 10 Å centered on the nominal setting. Test the calibrated mean and the fraction in the brightest 17 of 57 rows using the first named time-tag member. The latter uses continuum photons.

## Reading the evidence

[ledger.csv](ledger.csv) fluxes are in **10⁻¹⁴** erg cm⁻² s⁻¹, a factor of 100 smaller per unit than the report table. Positions are focal-plane settings. A sum includes those same exposures. C, O, N and Si denote C IV, O III], N V and Si IV. Wing means −210 to −60 km/s, middle −60 to +30 km/s, relative to each vacuum wavelength. Times are archive UTC, wavelengths from calibrated products. Only apparent spectral shifts are used.

`spectra.npz` SHA-256 `6726d1aba245e3148389d02673ae1d86221f631a93d5b84d81181886cde14988`. Use `numpy.load` without pickle. The JSON string `headers` holds the exposure dispositions, quality, pointing and camera information. Keys beginning 24, 25 and 26 encode years. FUV spectral arrays hold wavelength, flux density, error, quality, weight. Keys with `n1` and `n2` are the 1909 and 2326 cuts and include gross rate as the sixth row. Suffixes identify positions. `sky` adds the spatial dimension, `acq` the image crops, `map` the far-UV diagnostic and `bg` the translated backgrounds. `monitor` rows are MJD, setting, mean flux density in 10⁻¹² cgs per Å, total and 57 count bins. Historical rows and WFC3 arrays are decoded in `verify.py`. Credit NASA, ESA, STScI/MAST, the IUE partners and the observing teams.
