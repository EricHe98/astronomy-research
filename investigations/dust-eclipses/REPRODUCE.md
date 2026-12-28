# Reproduce the R CrB measurement

### Offline, from a clean clone of this branch

Use Python 3.12.14. The Windows reference run used NumPy 2.5.5, pandas 3.1.2 and SciPy 1.18.1. Matplotlib 3.11.2 is needed only for the figure. No archive files, environment tokens or other studies are required. Keep Python assertions enabled.

```sh
cd investigations/dust-eclipses
python3 verify.py
python3 verify.py --details --table /tmp/dust-ledger.csv --figure /tmp/dust.png
```

The first command refits the archive summaries, runs the benchmark, grouped flips, injections, model and withheld checks, reproduces the Hubble comparison, and checks the committed ledger numerically. The second prints sensitivity results and rebuilds the table and figure at new paths. The PNG container can vary between platforms. Compare rendered pixels with the same plotting libraries and fonts. Do not compare raw FITS or zip metadata across archive reruns.

### Re-extract from public data

Add requests 2.34.2 and Astropy 8.0.3. Use `python3 verify.py --archive-check` in the same folder. This re-extracts into a temporary file, verifies all arrays against the committed values, then runs the offline tests. It never rewrites the reference data. Requests reuse the ignored repository-level `data/cache/dust` and `data/cache/sizing46` directories. Start in a clean clone for fresh downloads. Timeouts, changes in catalogue membership and archive reprocessing may affect fresh retrieval. The reference extraction used products downloaded on 27 December 2026. The full local reconstruction used that cache.

- [GCVS 5.1](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=B/gcvs/gcvs_cat), RCB prefix, nearest Gaia position within 2.52″. The exact VizieR and [Gaia](https://gea.esac.esa.int/archive/) queries and source lists are in `obtain.py`, `profiles.py` and the ledger. DR4 epoch astrometry, photometry and images use DataLink CSV, VALID_DATA=false. This retains suspect readings for explicit filtering. Times are barycentric TCB JD − 2,400,000, **not MJD**. Sum the Gaia observation and barycentric correction in ns, divide by 86,400 × 10⁹ and add 55,197.5. For image controls only, use transit-ID spacecraft time to match within a day.
- [Epoch astrometry definitions](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html). Use the median of ≥3 finite AF measurements. Its scale is 1.2533 times the larger of median CCD error and 1.4826 × MAD, divided by √N. Use the largest such error for records grouped within a minute, adding 0.50 mas in quadrature for the survey and 0.15 for the original binary calibration. The nominal adjustment adds the along-scan colour factor times the effective-wavenumber difference estimated from smoothed BP−RP. East and north project as sine and cosine of the scan angle. Visit groups join successive crossings spaced ≤1 day. The semester jackknife uses 182.625-day blocks. Flips reverse whole groups of null residuals and use the nuisance-projected signal columns. The synthetic checks measure the gain and direction screen only.
- [Gaia image definitions](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_image.html). Use ungated, untruncated 18-sample AF2–9 strips, acquisition flag 64 and ≥3 retained strips per crossing. Sum over the across-scan direction, subtract the median of the four outer samples, then divide complex Fourier coefficients 2, 3, 4 by the zero-frequency coefficient and corresponding template ratios. Use Marquart’s [faint empirical library](https://doi.org/10.5281/zenodo.25374000), bytes 1,533,434,880–1,536,163,839 inclusive, verified by SHA-256. Apply detector, epoch, gate and clipped colour terms. The 16 control stars contribute 1,960 profiles. Subtract control phase or divide by median control amplitude on matched dates. Closure phase is arg(F₂² × conjugate(F₄)). For relative contrast V at period L, the Gaussian-equivalent width is 2.35482 L √(−2 ln V)/(2π).
- [MAST HST](https://mast.stsci.edu/portal/Mashup/Clients/Mast/Portal.html) programme 12000, WFPC2 PC1, 27 April 2009. Products ubc80101m through ubc80109m, calibrated C0M counts and C1M quality flags. The 7 s and 16 s exposures give unsaturated R CrB in F555W and F814W. The four 120 s and three 160 s frames give the faint reference west of R CrB. Exclude saturated target cores. Repeat with and without interpolating flagged pixels and apertures of 5, 7 and 10 pixels. Use a Gaussian-weighted centre, local background and mean Fourier amplitude over 32 angles at 45.55 mas/pixel. The stellar-light check folds 2,500–30,000 K Planck spectra through the [SVO Filter Profile Service](https://svo2.cab.inta-csic.es/theory/fps/) photon responses, scaling each to the more restrictive of the two PHOTFLAM measurements. Use the DR3 G response as an approximate broad optical band. The stress test allows 0.5 mag extra light.
- To check the prior pair fit independently, the same Zenodo tar holds `catalogue/gaia_pairs.fits` at byte 121,189,888 (323,432,640 bytes). Select source_id 1224565824009709312 from extension 1. The prior DR4 catalogue queries select that source from `gaiadr4.nss_vim_fl`, `nss_two_body_orbit` and `nss_acceleration_astro`.

### What is stored

`observations.npz` (SHA-256 `4a797a9c872a86f566814315eec8b533e920c4d81495e0fea6988d364624de1b`) contains derived summaries only. Load with `numpy.load`, without pickles. The `source` array stores R CrB’s DR4 parallax and error in mas, then RUWE. The JSON `index` preserves string identifiers, roster and raw counts. The original spacecraft windows and telescope images are excluded.

| Key | Columns in order |
|---|---|
| Each source ID, plus `sm` for Sky Mapper | Time, scan angle, parallax factor, then centroid (mas), internal error, colour factor and CCD count for all and for AGIS-accepted data, G, BP−RP, RP, G signal/noise, assumed wavenumber, gate, field (0/1), blend and multiple-peak flags. SM replaces the first block and gate. |
| `images` | Index into combined R CrB crossings, window class, CCD row, number of strips, sample size in mas, phase, three relative amplitudes |
| `ref`, `ref_ids` | Index into control IDs, approximate date, class, field, row, G, BP−RP, number of strips, sample size, phase, three amplitudes |
| `hst` | Exposure number, target indicator, aperture radius, mask treatment, seconds, PHOTFLAM, centroid x and y relative to cutout centre, summed counts, three mean amplitudes, min and max at the middle frequency |
| `band` | Temperature and ratios of G flux in Vega units to F555W and F814W flux densities |

In `ledger.csv`, unprefixed tests are the step, `blend_` is the inverse-flux rival, and `inv_` is the separate continuous calibration. Position angles run east from north. Empty entries mean unavailable or not fit. The `eligible` column concerns full-sample geometry only. An infinite condition number denotes a lost axis (singular value ratio ≤10⁻¹²). A rejected lead may have a large gain. Use the disposition and withheld scores together.

This work uses European Space Agency Gaia data processed by DPAC and NASA/ESA Hubble observations retrieved from MAST. See the [Gaia acknowledgements](https://www.cosmos.esa.int/web/gaia-users/credits), [CDS VizieR](https://vizier.cds.unistra.fr/), AAVSO VSX, SVO and the studies linked in the report.
