# Reproduce the Gaia16aye position test

## Offline

From a clean checkout, use Python 3.12 with NumPy, SciPy, PyERFA and Matplotlib. The verification path reads only the committed tables. The archive client and finite-disc library are optional.

```sh
cd investigations/gaia16aye
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python3 verify.py
python3 figure.py
git diff --check
```

The Linux reference environment uses NumPy 2.5.5, SciPy 1.18.1, PyERFA 2.0.1.5 and Matplotlib 3.11.2. Expect 112 visits, 48 comparison stars and 3.158 mas. The verifier solves the light-curve update again, checks the frozen scan geometry, repeats the benchmark, controls, injections, correlated-error checks and physical forecast, and refines the best archived single-lens starting point. Use `python3 verify.py --search` to repeat the three exploratory global runs. Different optimizers can land in different local minima. The code always includes the prior best starting point. `python3 verify.py --finite` adds the optional independent contour check with VBMicrolensing 5.7, linear limb coefficient 0.5. The figure uses the primary solution, not the optional contour fits.

## Inputs and units

* [visits.csv](visits.csv) has one row per useful ESA transit. Preserve the identifier as text. The two times are barycentric and spacecraft TCB Julian dates minus 2,450,000. The archive gives spacecraft nanoseconds from JD 2455197.5 and a separate light-time correction. The median AF scan direction is (cos position angle, sin position angle) north, east. The projected barycentric observer coordinates in au come from both parallax factors. The table includes the along-scan parallax factor, median centroid and internal error in mas, AF and AGIS counts, AGIS-only estimates, blend/multi-peak flag, median gate and color factor, and window class. No positions from the sky mapper. Require at least three finite AF readings with positive errors and geometry. Internal visit error is 1.2533 times the larger of median detector error and 1.4826 MAD divided by √N.
* [field.npz](field.npz) contains the position-blind target geometry (first seven numerical columns), predicted and missing transit IDs, and matched Gaia G flux and error in electrons/s, BP and RP magnitudes and barycentric G time in days from JD 2455197.5. All G matches are within 1.83 s. The optional colors contain missing values. The four catalog entries are the one-lens radius, formal error and photometric and astrometric reduced χ². The benchmark and field0–field47 have the first nine numerical visit columns with separate exclusion counts. The roster is in selection order, with G and BP−RP. There are 5,269 retained and 368 excluded comparison visits and 70/72 retained for HD 9939.

* [light.npz](light.npz) holds retrospective diagnostics only. The rows match the transit IDs in `field.npz`. State records BP gate, RP gate and window class. Crowd marks any entry in the epoch XP crowding table. BP and RP each store two internal prism sample averages on a 0.5 pseudo-wavelength grid, BP [16,22), [22,28) and RP [16,28), [28,40). For each arm allocate the calibrated integrated band flux to the two intervals in proportion to those averages. Use only relative shapes. The RV entries hold the 42 transit IDs, contamination mask and summed formal inverse variance per wavelength over the other 40 spectra. Rebuild separately with `python3 -c "import obtain; obtain.light_check()"` after installing the archive dependencies.


## Calculation

1. [lens.py](lens.py) converts the published state vector and relative velocities to an osculating two-body orbit using a 15 kpc source and 9.2 microarcsecond source radius. Its first length unit is the Einstein radius at the lens. Solve the complex fifth-degree polynomial, reject roots failing the lens equation, refine physical roots and weight by absolute inverse Jacobians. Test near-coincident masses against the analytic single lens. Use ERFA Earth ephemerides, a geocentric tangent at HJD 2457675 and Gaia's own observer vector. BJD TCB is used numerically on the published HJD time axis, with ±0.002 day sensitivity for time-standard and origin differences.
2. [calibration.py](calibration.py) solves for two flux terms per site, adds 0.01 mag in quadrature and penalizes squared departures in units of the 13 published errors. This is a local rounding correction. It does not recover the original covariance. Remove rows within two days of 7602, 7614, 7649 or 7714 for SMOOTH. Use the frozen coefficients after checking the fit. The all-ground sensitivity ALL was obtained with a uniform finite source, initializing `train(d["ground"], full=True, x0=sol.x)` from the smooth training result. Its optimizer is sensitive to caustic sampling. The offline run tests its saved trajectory without retraining that sensitivity.
3. [motion.py](motion.py) combines the deflection, changing blend and luminous orbit. For baseline foreground fraction b and magnification A, the instantaneous foreground share is f = b / (b + (1−b)A). Weight the image shift by 1−f, the unlensed source-minus-barycenter vector by b−f, and the binary separation vector by f times the secondary light fraction minus its mass fraction (difference inside the product). HD 9939 uses [Boden et al.](https://arxiv.org/abs/astro-ph/0601515) and a 0.15 mas floor. Its period and orientation are supplied for a sign and amplitude check. This is not a blind period search.
4. [study.py](study.py) projects out weighted nuisance columns on both axes. In Panel B the measured ordinate is `primary["r"]`, the abscissa `3.04*primary["z"]`, and the working errors `primary["e"]`. For all control and injection scores call `study.calibrate(d)` on `d = numpy.load("field.npz")`. The axes are roster, 0/1.52/3.04/4.56 mas injected, then fitted angle and signed gain. [physics.py](physics.py) gives the alternate angular tracks, mass and forecast. The angle is free in the scan fit. It does not feed back into the orbit.

## Archive rebuild

Run `python3 obtain.py` in a disposable checkout with pandas and requests installed, then repeat the offline checks. This rewrites the three derived tables. The code caches only under ignored `../../data/cache/`. Compare arrays and transit keys rather than ZIP metadata. The script contains the ADQL and exact endpoint parameters. Query the epoch data with VALID_DATA=false to see rejected rows. The local control query for G 14.4–16.4 within 0.18° returned 1,632 stars. Select 48 with epoch astrometry by squared distance in G/0.35 and BP−RP/0.25 relative to the target, breaking ties by source ID. No goodness-of-fit filter.

Data credits go to the [ESA Gaia mission](https://www.esa.int/Science_Exploration/Space_Science/Gaia) and [Gaia DPAC](https://www.cosmos.esa.int/web/gaia/dpac/consortium), Gaia Science Alerts, the ground follow-up observers, CDS VizieR and the original authors. [Gaia Archive](https://gea.esac.esa.int/archive/) release DR4, event 0060, source 2032454944878107008. Public inputs checked 28 December 2026. No external service is needed for verification.
