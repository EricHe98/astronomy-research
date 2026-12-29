# Replay Uranus XXVIII

## Offline from a clean checkout

Use Python 3.12 with NumPy, SciPy, Astropy, Requests and Matplotlib already installed. The pinned environment below is for setup on a connected machine. No data downloads or local archive directories are needed for the next two commands, which work from the repository root.

```sh
python3 investigations/uranus-xxviii/verify.py
python3 investigations/uranus-xxviii/figure.py
```

The first command must end with “Verified the 614-turn prediction, both module recoveries, alternatives and auxiliary visits.” The second rewrites [orbit.png](orbit.png) beside the script. Use normal Python with assertions enabled, a noninteractive Matplotlib backend and one BLAS thread. Tested versions:

```sh
python3 -m pip install numpy==2.5.5 scipy==1.18.1 astropy==8.0.3 requests==2.34.2 matplotlib==3.11.2
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
```

For a network tripwire, run the following **instead** of the two commands in a clean checkout. This checks Python socket calls. It does not require system firewall changes.

```sh
python3 - <<'PY'
import runpy, sys
from pathlib import Path
def guard(event, args):
    if event.startswith("socket.") and event != "socket.gethostname":
        raise RuntimeError(event)
sys.addaudithook(guard)
root = Path("investigations/uranus-xxviii").resolve()
sys.path.insert(0, str(root))
for name in ("verify.py", "figure.py"):
    runpy.run_path(str(root / name), run_name="__main__")
PY
```

## What gets recomputed

- [observations.npz](observations.npz) contains derived light profiles and cutouts. No archive images, pickled objects or fitted orbit parameters are required. The 2025 `grid0/1` and `ctrl0/1` are two half-stacks for all longitudes, radii and rates (float16). `inject0/1` contain the four levels. The two reductions of each of 16 exposures are in `stacks`. The campaign labels 0, 1 and 2 mean February 2025, October 2025 and October 2026.
- `ring` is a 10 × 10 × 8 × 1,800 array of residual light at 0.2° spacing. The first axis follows the ten reserve rows of [products.csv](products.csv). The next axes are disjoint read blocks, radii in `rr` and azimuth. Masked samples are NaN. `crops` are the ten moving images. `std` and `native` are full-exposure and alternative aperture profiles. `slopes`, `ext*` and `aux3..9` retain sums and coverage for every common rotation for rate trials, supplementary counts and auxiliary epochs respectively. `wide` restores poor ring fits. Epochs follow [forecast.py](forecast.py).
- `t` is reception and `a` emission MJD TDB, `b` is range (km) and `S` projects equatorial vectors onto local east/north axes. The 2025 counterparts are `t25`, `a25`, `range0/1` and `S0/1`. `p25/26` project out-of-plane displacement back into the equatorial coordinate system. `jpl0/1` are the Horizons comparison vectors projected into that plane in km. `jpl2` is an east/north offset in arcseconds at the diagram instant.
- [verify.py](verify.py) repeats the control and injection counts, training scan, centroid fits, seven fixed forecasts and alternatives, family ranks, auxiliary outcomes, timing and center stress tests, ephemeris and 14 turn fits. It regenerates [astrometry.csv](astrometry.csv) in memory and compares it to the published file. East and north are small-angle offsets relative to the ring center, already on the sky. Do not apply a second cos δ. The covariance uses one shared term per date. The plotted residuals use the circular fit.

## Rebuild from public products

The following optional path needs network access, several GB of free space and the same Python environment. Run from a **fresh** checkout to avoid reuse of intermediate products. The reference data stay untouched unless `evidence.py --write` is specified. If changing the extraction, start with an empty derived directory under `data/cache/ura/`. The offline path above starts after detector reduction and cannot independently check the masks, registration, archive completeness or raw ramp timing.

```sh
cd investigations/uranus-xxviii
python3 obtain.py
python3 geometry.py
python3 forecast.py
python3 imaging.py
python3 evidence.py
```

1. [obtain.py](obtain.py) requests FITS byte ranges from [MAST](https://mast.stsci.edu/). The manifest fixes the detector roots, with `_cal.fits` for pointing and distortion, `_rateints.fits` for calibrated slopes and `_uncal.fits` for 2026 raw reads. Outside fields get headers only. Programs [6379](https://www.stsci.edu/jwst-program-info/download/jwst/pdf/6379/), [9482](https://www.stsci.edu/jwst-program-info/download/jwst/pdf/9482/), [8975](https://www.stsci.edu/jwst-program-info/download/jwst/pdf/8975/), [2739](https://www.stsci.edu/jwst-program-info/download/jwst/pdf/2739/) and [2768](https://www.stsci.edu/jwst-program-info/download/jwst/pdf/2768/) supply the NIRCam data. We credit NASA, ESA, CSA, STScI and the observing teams.
2. [geometry.py](geometry.py) and [forecast.py](forecast.py) use [JPL Horizons](https://ssd-api.jpl.nasa.gov/doc/horizons.html) LT-corrected ICRF vectors from Webb (−170) every two minutes with cubic interpolation. Uranus is 799. Bodies 706–715 and 75052 are comparisons, never centering constraints. The release used here is URA184 merged, queried 29 Dec 2026. An updated service can legitimately change the comparisons.
3. [imaging.py](imaging.py) computes ring centers, blind control peaks, injections and 2025 cutouts. Use the integration midpoint UTC from INT_TIMES, converted to TDB. DQ rejects all flagged pixels except bit value 4 (jump corrected in the fitted product). The 2026 analysis instead masks raw samples by count and jump cuts. [validation.py](validation.py) fits an ordinary least-squares slope to each disjoint block of 90 or 9 RAPID reads. Midpoints divide EFFINTTM uniformly from EXPSTART. Detector-level corrections such as full reference-pixel, nonlinearity and persistence correction are absent from this custom reduction.
4. [evidence.py](evidence.py) generates the inventory and compressed arrays in the ignored rebuild directory. It checks the inventory exactly, including SHA-256 of consecutive C-order science, quality and timing cutouts (reserve rows hash the ten uint16 read blocks). These hashes do not include headers or the secondary whole-ramp test. Derived arrays must agree to 2 × 10⁻⁵ absolute and relative tolerance. This checks the archived reduction, not invariance to recalibration. A MAST pipeline release or a new Horizons kernel merits comparison before refreshing the reference.

**Scoring detail.** Normalize the filtered signal at each radius using the median and 1.4826 times median absolute deviation, clip at five scales and interpolate only within the strip. For each longitude shift sum the valid values, divide by the square root of coverage and exclude shifts below 33% of the maximum coverage for that track. Recenter and scale across those rotations. For a family rank, take the best of the seven tracks at each rotation, retaining the actual sky in the controls. Neither the motion filter nor the noise estimator makes nearby grid points independent. See [JOURNAL.md](JOURNAL.md) for the full decision record.
