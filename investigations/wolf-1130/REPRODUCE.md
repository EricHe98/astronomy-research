# Replaying the four nearby orbits

## Offline from a clean checkout

Use Python 3.12. The tested versions are NumPy 2.5.5, SciPy 1.18.1, pandas 3.1.2 and Matplotlib 3.11.2. These are the only direct dependencies for offline verification and plotting. Install them once from wheels or use the [repository environment](../../requirements.lock). From the repository root run

```sh
python3 investigations/wolf-1130/verify.py
python3 investigations/wolf-1130/figure.py
```

No science cache, credentials, internet or third-party orbit package is needed. The second command redraws [orbit.png](orbit.png). A successful check ends in `PASS`. The script rejects disabled assertions. To repeat the network guard from the root of a fresh clone with no archive cache, use

```sh
OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg python3 - <<'PY'
import runpy, sys
from pathlib import Path
assert not Path("data/cache").exists()
def block(event, args):
    if event.startswith("socket.") and event != "socket.gethostname":
        raise RuntimeError(event)
sys.addaudithook(block)
base = Path("investigations/wolf-1130").resolve()
sys.path.insert(0, str(base))
for name in ("verify.py", "figure.py"):
    runpy.run_path(str(base/name), run_name="__main__")
assert not Path("data/cache").exists()
PY
```

## Evidence boundary

- [scans.csv.gz](scans.csv.gz) contains 2,501 one-dimensional transit summaries. Keep source and transit IDs as **strings**. The three position medians in mas use low-four-bit-clean AF, all finite AF, or AGIS-accepted AF. Enforce at least three matching CCDs even when a fallback median exists. Time is barycentric MJD TDB. Angle in degrees is north through east. The correction is the interpolated field template, fit with a free coefficient. Recompute the blind periodogram, field implants and all the orbits from these rows. [prediction.json](prediction.json) is the unchanged uncorrected Wolf record.
- [velocities.csv](velocities.csv) gives instrument-mean-subtracted km/s, published errors, integer day, cycle and fractional phase. BMJD = 57754 + (cycle + phase) × period in days. Fit a new intercept per series. Primary fits weight each published measurement equally. The separate LHS period sensitivity uses the formal velocity errors. [constraints.json](constraints.json) contains selected catalogue parameters, neighboring-field and epoch summaries and derived rows of log g, mass, temperature, G light fraction, 7,000 K fraction and cooling age in Gyr. Light fractions use the total system flux. No observed HST flux is encoded.
- [harmonics.csv](harmonics.csv) gives two-day TESS fits in ppt, including raw-aperture cosine divided by CROWDSAP and one science digest per sector. [differences.csv.gz](differences.csv.gz) gives pixel-level fitted coefficients in electrons/s, dates and predicted positions in zero-based cutout coordinates. [sector73.json](sector73.json) contains the reserved block fits, predicted positions and mean harmonic map. SHA-256 covers ordered little-endian float64 arrays with normalized NaNs, not FITS headers. The arrays are TIME, PDCSAP_FLUX, SAP_FLUX, QUALITY for SPOC light curves and TIME, QUALITY, FLUX for TESSCut.
- [nightly.csv.gz](nightly.csv.gz) gives telescope, season index, night, count and the upper triangle in NumPy order of the 10-column cross-product matrix in [ground.py](ground.py). This suffices to refit the two MEarth models by deleting whole nights. It cannot recover a different period or clipping mask.

[verify.py](verify.py) checks the frozen numerical prediction, replays the nulls, velocity comparisons, phase shifts, forecasts and mass profiles, and independently optimizes the node in the original scan space at two masses per system. It prints all controls, split and nuisance results. These tests start **after** transit aggregation and light-curve extraction. Regenerating those steps or assessing different pixels, masks or atmosphere grids requires the archives.

## Optional archive rebuild in a separate checkout

Also install requests 2.34.2, Astropy 8.0.3 and pypdf 7.4.2. Allow network access. From this directory run in order

```sh
python3 obtain.py standard field wolf roster
python3 ancillary.py
python3 light.py
python3 ground.py
python3 verify.py
python3 figure.py
```

The rebuild writes to ignored `data/cache/wolf-1130/` at repository root and replaces the derived inputs here. It leaves the forecast alone. Run in a separate checkout to compare against the committed products. Compare parsed numbers and science digests across platforms. Recompression, PDF extraction, observatory timing data and archive reprocessing can change file bytes. Preserve the original products when investigating a mismatch.

1. [obtain.py](obtain.py) specifies ESA DR4 DataLink requests and the field ADQL. Omit Sky Mapper. Use finite AF positions and positive formal errors. Convert median TCB timestamps with the supplied barycentric time correction and linear TCB–TDB transformation. The AF counts need not equal the catalogue solution counts. The gain denominator uses the larger of the adopted floor and fitted residual scatter.
2. [ancillary.py](ancillary.py) includes all TAP tables. Only the numerical calibration table is read from the checksum-pinned gaiamock wheel. Interpolate the [Montréal DA models](https://www.astro.umontreal.ca/~bergeron/CoolingModels/) in log g and temperature. Use [Mace Table 2](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/ApJ/854/145), [Winters Table 3](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/AJ/159/290) and [Baroch Table A.1](https://arxiv.org/abs/2105.14770). Mace footnote 5 gives uncorrected dates. Treat MJD as UTC at McDonald and convert to BJD TDB. Use the published barycentric dates for TRES and CARMENES. Subtract 2400000.5 for MJD. Gaia RVS is already barycentric TCB. Check the timing against the same transit’s AF readings (48–65 s later in RVS).
3. [light.py](light.py) lists the MAST SPOC products for TIC 233342788 and 71038757 and the 13 × 13 Sector 73 TESSCut. Use quality zero and finite values, at least 750 two-minute or 450 200-second samples and a 1.15-day span per two-day block. Short-cadence pixel fits include the spacecraft position corrections. The FFI check uses the fixed local background and aperture in the [research record](JOURNAL.md). [ground.py](ground.py) retrieves MEarth North DR11 telescopes 02 and 06 for LSPM J0605+6049. MEarth dates are mid-exposure BJD TDB.
4. [sky.py](sky.py), [forecast.py](forecast.py), [joint.py](joint.py) and [checks.py](checks.py) implement calibration, the frozen forecast, the constrained fit and its sensitivities. The mass search is 0.30–1.55 M☉ in 0.001 steps. Unphysical projected speeds are rejected. Each trial fits both orientation signs, a coarse node scan and Newton refinement. The separate node check uses nonlinear least squares from three starts.

## Data credit

These measurements rely on ESA Gaia and DPAC, NASA TESS and MAST, CDS VizieR, the named spectroscopy teams, the Montréal white dwarf group and the OpenOrbit calibration authors. See [repository credits](../../CREDITS.md). The ultraviolet identifications and adopted atmosphere parameters are O’Brien et al.’s.

We use [MEarth DR11](https://lweb.cfa.harvard.edu/MEarth/DataDR11.html), described by Berta et al. (2012). The Harvard University and Smithsonian Astrophysical Observatory collaboration credits the David and Lucile Packard Fellowship for Science and Engineering, NSF AST-0807690, AST-1109468, AST-1616624 and AST-1004488 (Alan T. Waterman Award), NASA XRP grant 80NSSC18K0476 and the John Templeton Foundation.
