# Replay the AE Aquarii pulse measurement

## Offline, from a clean clone

Use Python 3.12.14 with NumPy 2.5.5, SciPy 1.18.1, Astropy 8.0.3 and Matplotlib 3.11.2. The public retrieval path also uses Requests 2.34.2. Once the packages are installed the following commands require neither network nor archive cache. From the repository root on Linux:

```sh
cd investigations/ae-aqr-pulses
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python3 verify.py
python3 figure.py
```

The scripts also accept invocation by path from the root. Leave assertions enabled. The verifier checks the decompressed science arrays, redoes both searches, the chronological split, both UV channel fits, all sequence flips, a transfer between years, orbital timing and the failed tests. It also runs 768 full synthetic refits. A passing run ends with `PASS: paired color, annual transfer, timing, controls and failed external tests`. The figure draws from the same individual samples. Different plotting stacks can change font rasterization.

## From public products

```sh
# Same directory. Requires internet and Requests.
python3 package.py
python3 verify.py --compare ../../data/cache/ae/series.npz
```

This writes to the ignored cache, never over the reference file. Start with an empty cache for an independent download. A changed archive product or astrometry library can cause a comparison failure. Check the coordinates, timestamps, flags and individual rates before replacing evidence. `package.digest` hashes the sorted keys, array dtypes, shapes and uncompressed bytes. FITS header order, file dates and ZIP metadata are deliberately irrelevant.

| Input and selection | Arrays in series.npz |
|---|---|
| [MAST HST/FOS](https://doi.org/10.17909/ma0a-qb57), blue G160L pointings y1800103t through y180010at and y1m40103t through y1m4010bt in archive order (hex suffix). Both PRISM sequences excluded from the paired grating comparison. | `hst` columns = barycentric MJD TDB, sequence 0–16, selected continuum, whole good UV range, line windows, continuum below and above 1600 Å. Fluxes in 10⁻¹⁴ erg cm⁻² s⁻¹ Å⁻¹. `broad` on the same rows = zero-order net counts/s for half-widths 24, 10, 34, and 24 with dead-time stress. |
| [SPOC](https://archive.stsci.edu/missions-and-data/tess) 20 s SAP, DQ Her 332624864 S74, AR Sco 50098516 S91 and AE Aqr 248138854 S81. Exact identifiers in `obtain.py`. Require zero quality mask, finite time, flux and positive finite error. | `dq`, `ar`, `train`, `test` with suffixes `_t` (BJD TDB − 2400000.5), `_y` (SAP e⁻/s). AE also has `_b` (background) and `_n` (cadence number). |
| [Swift UVOT](https://heasarc.gsfc.nasa.gov/FTP/swift/data/obs/) UVW1 event files for 00030295001, 00030295005, 00030295006, 00030295009. Good events in ten ≥200 s windows. | `swift` = barycentric MJD TDB, segment index, nine annular rates bounded at 0,10,20,30,40,50,60,90,130,160 half-arcsecond pixels, and core x,y offsets in pixels. |
| [XMM OM](https://heasarc.gsfc.nasa.gov/FTP/xmm/data/rev0/0111180201/) fast event lists and corresponding SWSRLI and SFSRLI pipeline catalogues. | `om` = segment, total events, image RA/Dec (degrees) and rate, fast RA/Dec and rate, with zero triplet for an empty fast catalogue. |

## Extraction and timing

`uv.py` checks FOS target, instrument, live time, read spacing and packet completeness. The calibrated c1f spectra use c0f wavelengths and cqf quality zero throughout each sequence. Between 1250 and 2300 Å we exclude 1370–1420, 1520–1570, 1620–1670 and 1870–1930 Å, leaving 198 wavelength samples. We average their flux densities. The 691 Å luminosity conversion uses the sum of wavelength widths. The archive solution is used throughout, without shifting line centers to match another spectrum.

The d0f peak is at zero-based sample 315–317. We subtract the per-sample mean from two 24-sample flanks at offsets −58…−35 and +35…+58. Divide by **total** live time, twice the time per substep, following [Eracleous et al. Appendix](https://articles.adsabs.harvard.edu/pdf/1994ApJ...433..313E). Absolute sensitivity is uncertain by about 50%. For the rate-loss stress use the [FOS handbook, p. 271](https://stecf-poa.stsci.edu/poa/pdf/ch16_ch_17_ch18_PartIV_FOS.pdf#page=63) below 52,000 counts/s per diode. Each main sample with rate y is rescaled by 1/(1 − 9.62×10⁻⁶ y), using half the live time to estimate y. The maximum is below 8,300/s. This is a sensitivity calculation on raw samples. Pipeline first-order data already have the correction.

Each read uses the midpoint from UTC EXPSTART and ten substeps of (LIVETIME + DEADTIME) × 7.8125 µs, about 2.58 s between reads and 2.48 s live. End packets agree to <0.15 s. FOS and Swift times use Astropy's Earth-to-barycenter light time at 310.038166°, −0.870849°, converting UTC and Swift TT respectively to TDB. Neglecting low-Earth spacecraft positions costs ≤0.025 s. Swift bins group 181 frames (~2 s). The main results are recorded semiamplitudes. A 2.48 s box averages the two waves by factors near 0.991 and 0.963. This common approximation does not model any wavelength-dependent substep phase. Fitting separate phase directions checks its importance. TESS uses the published barycentric times and ten 1.98 s integrations with centers 2 s apart.

## Estimators

- `pulse.py` inverts the [Li et al. cubic](https://arxiv.org/abs/1608.06662) in days, after subtracting the binary cosine delay. Fit two sine/cosine pairs, removing each bin's level and trend from templates and measurements identically. The training injections use ten subexposure centers and a linearized clock with a slightly different orbital delay. The near-frequency and reversed-delay fits are diagnostics. For Hubble we also profile the cosine delay from −3 to +4 s, allowing arbitrary constant phases and keeping the frequency and conjunction epoch fixed.
- `response.design` splits each sequence into the nearest integer number of 300 s intervals of nearly equal lengths. For local UV intensity F and broad intensity B, z = F − mean(F), k = cov(F,B)/var(F). Fit each detrended series, UV and broad/k, on X and zX, where X comprises the four detrended spin columns. Within each harmonic project both interaction vectors along the unit UV intercept vector. The two projections are the tabulated slopes. Using B as predictor reverses the regression for the conversion. Each campaign has its own k and direction. The within-pointing variant also fits separate pulse intercepts per sequence.
- Under the fixed-fraction null, constrain the in-phase slope in the difference regression to zero, leaving quadrature and the other harmonic free. Apply all independent ± signs to sequence residual scores mapped through the inverse normal matrix. Average years before counting two-sided exceedances. The annual restriction is equal response in **each** year. The alternative for a fixed pulse spectrum predicts a broad slope equal to UV slope times the ratio of broad/k to UV carrier projections. The grey diagnostic linearizes the constrained fractional derivatives and is exploratory.
- The 256 trials per scenario shift all readings in each orbit by a common random fraction of a spin after subtracting only the stationary wave. Reinsert a mean pulse with 2.00 s delay, 0.01-cycle orbit jitter and a weak third harmonic. Add a brightness response with 0.6 s lag and exposure averaging. Refit all interactions and directions. Passing requires the same positive sign each year and Holm over both harmonics. The faster 8,192 score rotations condition on brightness levels. Neither procedure tests the telescope calibration.
- Panel B uses a common year-level clock and a display phase shift of 0.24 turns. The 14 phase bins add back the fitted trend loss of the periodic terms. Error bars delete sequences contributing to that brightness class. Shading propagates the quiet template's sequence scatter at the displayed brightness ratio, held fixed. The top class has only three contributing sequences. Panels C–D use continuous fits.
