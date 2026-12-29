# Replay HD 158485

## Offline from a clean clone

From the public repository root, use Python 3.12 with NumPy 2.5.5 and SciPy 1.18.1. The figure also uses Matplotlib 3.11.2. These are the versions checked, not minimum versions. No archive, local data cache or pandas import is needed.

```sh
cd investigations/webb-double
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 verify.py
python3 verify.py --details --table /tmp/controls.csv --figure /tmp/binary.png
cmp controls.csv /tmp/controls.csv
```

The default verifier also checks [calibration.npz](calibration.npz). It stores the same 25 source IDs and their DR3 positions, east and north proper motions and G, plus 30 STIS/model flux ratios and 40 BOSZ rows. The rows give metallicity, log g, temperature, integrated G photon weight, 30 band integrals from 0.25 to 1 μm in 0.025 μm steps, then integrals over 1–5 and 5–28 μm. Use `python3 obtain.py --calibration` with the archive dependencies below to rebuild only these checks. This compares against the packet without refitting TESS. [CALSPEC](https://ssb.stsci.edu/trds/calspec/) inputs are `hd158485_stis_007.fits` and `hd158485_mod_005.fits`. The optical test uses only good samples with positive exposure time. CALSPEC's infrared model extension is never counted as observational evidence.

The last controls column reports the second clock’s explained fraction, used to set its own injection threshold. Panel C subtracts the same single-star plate from data and prediction and tests the residual norm against the profiled χ². The default path checks the packet digest and every row of the comparison table, solves the two timing models and their block deletions, fits the benchmark and target orbits, checks the controls, velocity, stellar models and injection grids, and raises on regression failures. Detailed mode adds the mode omissions, scan alternatives, proper-motion window and block results. The output options write separate products. Expect slight last-digit differences in continuous fits and possible renderer differences across platforms.

## Packet

`observations.npz` contains derived measurements and sufficient statistics. Load via `d, meta = verify.load()`. Source IDs remain strings. `meta` stores the archive identifiers, exact product names, counts, TESS science digests, catalogue subset and original container digests for provenance.

| Key | Columns, zero-based |
|---|---|
| HD, B1, B2, C0…C23 | Target, HD 9939, HD 195987, then [comparison stars](controls.csv). 0 barycentric TCB JD−2400000, 1 scan angle east of north in degrees, 2 along-scan parallax factor, 3–5 median coordinate and internal error (mas) and number of accepted CCDs, 6–8 all usable equivalents, 9 blend or multiple-peak indicator, 10–11 G flux and BP−RP, 12 gate, 13 field bit, 14 colour factor, 15 RP flux. Missing photometry is zero. Rows with <3 accepted CCDs have fallback coordinates used only in the all-CCD check |
| clock, sap | Sector, mean TDB BJD−2457000, count, then six each of phase (rad), amplitude (ppm) and white-noise delay error (s) in timing.FREQ order |
| blocks | Sector, mean time, count, 78 upper-triangle products of the 12 sine/cosine columns, 12 products against flux and flux sum of squares. 529 blocks preserve the joint six-mode flux fit with one delay per block |
| rv | Time (barycentric JD−2400000), Gaia velocity, error, barycentric correction, broadening and error, then relative band, 850.12, 854.45, 860.05 and 866.50 nm shifts. Velocity units km/s |
| band | Temperature (K), log g, photon integrals per bolometric luminosity for Gaia G, G weighted by 600 nm/λ and λ/600 nm, and a blackbody through G. Only same-column ratios enter |

### How the numbers are generated

- **Timing.** Use all quality-zero points with finite corrected flux, time and positive finite error. Divide by the sector median. Fit the six published frequencies in two equal time spans per sector with a local line. Convert phase to seconds and solve opposite Kepler delays with per-mode intercepts and slopes. Search 200–650 d, eccentricity 0–0.7, refining five separated starts and multiple initial angles. Use empirical mode scatter from training for weights. The final coherent fit is local to that solution (±15 d), minimizes unweighted flux residuals with analytic amplitude elimination and permits a separate linear phase drift per frequency. Reset two-day blocks at sector boundaries and gaps above 0.4 d. For the sensitivity fit add a shared quadratic at TDB BJD 2459700. Delay signs and frozen elements are in [the journal](JOURNAL.md).
- **Scan geometry.** Archive TCB nanoseconds and barycentric corrections use JD 2455197.5 as origin. Gaia orbital periastra are relative to J2017.5. The TCB/TDB difference is negligible at the precision of these orbital forecasts. Reject Sky Mapper, require ≥3 valid astrometric field CCDs used by AGIS and take the median per record. Internal error is 1.2533 times the greater of median CCD error and scaled MAD divided by √N. Add 0.15 mas in quadrature. Combine crossings within one minute using the mean coordinate and largest error. Fit tangent-plane north and east offsets and slopes plus parallax using the supplied along-scan factor. Semester blocks are 182.625 days from J2017.5.
- **Upper limit.** Project out the whitened five-column plate, leaving a four-column orbital design W and least-squares coefficients reshaped as a 2×2 matrix K. Its largest singular value is the fitted angular semimajor axis. A simultaneous Gaussian 95% ellipsoid on the four coefficients and parallax gives an upper bound ‖K‖₂ + √χ²(5,0.95)/s_min(W), by the triangle inequality and the Frobenius bound. Use the corresponding lower parallax for the fraction limit. Divide by the relative angular axis, using the projected light-time sum for a tilt-free minimum or Kepler’s law at four solar masses. Take the outer envelope across the two full fits and 22 deletions. The 95% calculation is conditional on each tested clock and the error model. The envelope is a sensitivity test, not a confidence set for all possible timing systematics.
- **Stellar model.** Adopt the published example’s rounded luminosity ratio, projected light-time sum, temperatures and mass ratio. Integrate λ × response × flux density per wavelength over the DR4 G passband, divide by T⁴ and interpolate in temperature. Reference log g is 4.0. Check 4.0 and 4.5 independently, broad response tilts and Planck spectra. BOSZ 2024 solar composition at R=500 uses ATLAS9 except MARCS at 7250 K. For the illustrative q sequence only, scale bolometric ratio as q^4.329 and temperature ratio as q raised to ln(7690/9010)/ln(0.818). These are model sensitivities. They do not fit extinction, rotation, evolution or the ultraviolet spectrum. Fit the example’s parallax jointly with position and motion at each orientation, searching the node every 2° then refining, and try both poles.
- **Spectroscopy.** Match transit IDs and times. On the 846–870 nm grid use a 1.5-sample Gaussian-smoothed median spectrum and regress each difference on its negative logarithmic-wavelength derivative divided by light speed, a constant, slope and line-depth term. Use 846.4–869.6 nm and four ±1.68 nm windows separately. The velocity and broadening fits use equal transit weights with residual and half-year errors.

## Optional archive rebuild

Add requests 2.34.2, pandas 3.1.2 and Astropy 8.0.3 and run `python3 obtain.py` from this directory. It writes ignored files under the repository’s data/cache/webb and data/cache/sizing45. Use a clean clone for a new download. The regenerated packet goes to the cache. The code checks scientific arrays and TESS science hashes against the tracked packet before reporting changes to container hashes.

Sources are the [ESA Gaia archive](https://gea.esac.esa.int/archive/) TAP and DataLink services, [MAST](https://mast.stsci.edu/) SPOC products on the STScI public S3 mirror, [Gaia passbands](https://www.cosmos.esa.int/web/gaia/dr4-passbands) v3.5 and [MAST BOSZ](https://archive.stsci.edu/hlsp/bosz). The field query selects G=5.9–7.3 within 11° and ranks by squared differences in G/0.28 and BP−RP/0.24, requiring epoch astrometry. The 24 closest use source ID to break ties. Archive rows include failed measurements before local cuts. TESS hashes cover the accepted little-endian float64 time, corrected flux, uncertainty and aperture flux in cadence order before normalization. Credit the Gaia and TESS missions, DPAC, SPOC, MAST and the BOSZ team. No raw archive files are tracked.
