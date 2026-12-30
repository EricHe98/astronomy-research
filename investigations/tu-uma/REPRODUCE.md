# Replay the TU Ursae Majoris mass test

## Offline from a clean clone

Use Python 3.12 with NumPy 2.5.5, SciPy 1.18.1, pandas 3.1.2 and Matplotlib 3.11.2. Install packages before disconnecting. From the repository root run

```sh
cd investigations/tu-uma
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python3 verify.py
python3 figure.py
```

On Windows use the corresponding environment variables and Python launcher. The first command recomputes and checks the controls, frozen forecasts, mass comparisons, historical timings and TESS discrepancy. Expect the **failed Gaia screen**, an 85.30 joint improvement, an extra 124.81 at 1.98 Suns, and a final PASS for faithful replay. The second command regenerates [orbit.png](orbit.png). It refits the curves, including the free-angle rival. Rendering can vary with fonts. Neither script needs the network, an archive cache or the working directory to be the study directory. Assertions must be enabled.

### What is in the repository

- [Gaia target](target.csv.gz), [standards](standards.csv.gz) and [controls](controls.csv.gz) hold one derived row per crossing, including rejected counts. Angles are degrees east of north. Along-scan coordinate and uncertainty are mas. The common reference direction is ra0, dec0 in degrees. Time is barycentric MJD converted from TCB to TDB. The repeated `g` is catalogue metadata. Variable flux comes from [variability.csv](variability.csv), matched on transit ID. Its time and rv_time are BJD(TCB) − 2400000.5. RV is km/s.
- [Hipparcos target](hip.csv), [reference](standard-hip.csv) and [matched controls](matched-hip.csv.gz) are reconstructed tangent-plane scan coordinates in mas with Julian-year epochs mapped to MJD. The Hipparcos frame reference is 1991.25. Cross-mission phase work is insensitive to the sub-minute differences between these time conventions. The target and HD 4747 use HIP 56088 and 3850.
- [prediction.csv](prediction.csv) is the recorded Gaia-only result. `hemi=1` means inclination ≤90°. The two columns of jackknife scales refer to absolute 1991 positions. The verifier recomputes predictions without overwriting this file. The scan-weighted projection in panel B differs slightly from the instantaneous reference point.
- [maxima.csv](maxima.csv) gives integer cycles, seconds relative to Liška model 2's secular ephemeris and measurement class. [pulses.csv.gz](pulses.csv.gz) holds the converted HJD(UTC) − 2400000.5, pulsation cycle and median-normalized SAP and PDCSAP residuals from two 120 s TESS light curves. Both flux choices use the same quality-zero cadences. The normalized pulse shape matters, so these are kept at cadence resolution. Barnes Table 5 velocities and 2019 Table 3 vectors are isolated in [rivals.py](rivals.py).

### Methods map

[sky.py](sky.py) searches calibration periods, [motion.py](motion.py) projects the eccentric orbit and eliminates linear nuisance parameters. The target fit searches a 1° inclination by 3° node grid and refines both senses separately. The verification repeats with a denser grid. [calibrate.py](calibrate.py) keeps each comparison field intact during injections. [forecast.py](forecast.py) estimates block errors and projects the historical forecasts. [rivals.py](rivals.py) implements the test that frees two timing constraints, variable dilution, alternative data cuts, the timing grid, velocity and catalogue checks. [pulse.py](pulse.py) fits the 12-harmonic waveforms on the original sampling. [history.py](history.py) refits the historical delays with stable cycle numbers and the quadratic or cubic secular model.

## Optional archive rebuild

Run in a disposable clone. This step writes the derived tables and requires internet access, Requests 2.34.2, Astropy 8.0.3 and roughly 0.4 GB for public inputs under the ignored `data/cache/tu-uma`. It does not rewrite the frozen forecast.

```sh
python3 obtain.py standards controls target additional
python3 hip.py
python3 history.py
python3 -c "import pulse; pulse.load()"
python3 verify.py
python3 figure.py
```

[obtain.py](obtain.py) includes the ADQL, DR4 DataLink IDs, coverage checks and all AF processing masks. `VALID_DATA=false` requests the full records for explicit filtering. All 34 RVS rows are valid. The ancillary query also checks the main, supplementary, multiple and non-linear orbit tables. [hip.py](hip.py) checks the SHA-256 of ESA's Java-tool residual release, reconstructs both tangent coordinates, and validates the published normal equations. A malformed record or missing match fails the replay checks. [history.py](history.py) reads the VizieR mirror of J/A+A/589/A94, table 3. [pulse.py](pulse.py) uses the public MAST SPOC products for TIC 144376546 (sectors 22 and 49) on AWS. The timestamp conversion applies UTC−TDB plus heliocentric minus barycentric correction using the built-in solar-system ephemeris. Its seconds-scale uncertainty is small against the discrepancy.

Credit to ESA Hipparcos and Gaia DPAC, NASA TESS and the SPOC/MAST teams, the observers compiled by Liška et al., GEOS, CDS VizieR and SIMBAD, AAVSO VSX, and the stellar spectroscopy teams. Archive retrieval verifies provenance separately from offline numerical replay.
