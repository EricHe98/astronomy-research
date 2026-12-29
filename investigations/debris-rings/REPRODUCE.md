# Reproduce the 11.37-hour comparison

## Offline from a clean checkout

From the public repository root, use Python 3.12 with NumPy, SciPy and Matplotlib. Reference build versions were 2.5.5, 1.18.1 and 3.11.2. The numerical check itself does not import Matplotlib. No archive client, credentials, cache or network needed. Use the interpreter without optimization so assertions are enabled.

```sh
cd investigations/debris-rings
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python3 verify.py
python3 figure.py
```

The scripts also work by path from the root. The verifier checks a digest of all named arrays, then reruns the benchmark search, field controls, injections, block tests, predicted signs and rival periods, aperture and location fits, per-night tests, sampling counterexample and failed extension. It prints the full tables. The figure replaces `debris.png` in this directory. Rasterization may vary with fonts and library builds.

## What the compact measurements contain

Read [observations.npz](observations.npz) with `numpy.load(..., allow_pickle=False)`. No serialized Python objects. All time columns for fitting are BJD TDB − 2457000 in days. Ground conversions use Palomar at −116.8598°, +33.3573°, 1,706 m, and the propagated 2026 position 52.14049°, −12.32935°. Add half the exposure to UTC start before applying light travel time. Use the spacecraft time directly for TESS.

| Keys | Fields in order |
|---|---|
| `lc4` | 2018 TESSCut center-pixel signal after subtracting the field median and ten outer-field principal components. Time, residual electrons/s, count. Native 30 min. |
| `lcS`, `sapS`, `fastS`, `relaxedS` | S = 31, 108 or 109. Corrected, ordinary aperture and, in 2026, fast corrected flux. The relaxed series restores flag 4096 alone to ordinary aperture photometry in 2026. Time, percent relative to product median, number in each ten-minute average. `statsS` contains initial and valid counts, corrected and aperture medians, CROWDSAP and FLFRCSAP. |
| `idsS`, `cS_j` | Same-camera and same-CCD control TIC identifiers and corresponding corrected series in that order, j = 0…19. No control rejected on recovery. |
| `timeS`, `stampS`, `xyS`, `maskS` | Time, count and two pointing corrections. Aligned 121-element row-major means in electrons/s. Predicted zero-based detector column and row for each of the four Gaia sources in [pixels.py](pixels.py). Boolean SPOC aperture. |
| `products`, `science_sha` | Cache file names and SHA-256 of used source arrays per TESS product. Hashes exclude regenerated FITS wrappers. [archive.py](archive.py) canonicalizes byte order, NaNs, keys, types and shapes. |
| `fields` | ZTF time, night ID, filter (1/2/3 = g/r/i), image flags, seeing in arcsec, filefracday identifier, exposure seconds, color coefficient, start JD UTC, limiting magnitude. |
| `phot`, `offset` | For each frame and source, zero-pointed PSF magnitude, error, flags, nearest-source separation in arcsec. Check separation **before** using a match. Tangent-plane offsets east and north in arcsec, target first. |
| `forced` | Time, UTC night MJD, filter, second-history flag, seeing, exposure PID, MJD UTC, difference magnitude and error, sign, reference magnitude, corrected magnitude, dubious flag, limiting magnitude, reference distance, RA, Dec, corrected error and color term. Each history is evaluated separately. |

For example, to reproduce the two in-season forced projections directly from this directory, use the following code.

```python
import numpy as np
from archive import FILE
from forced import measurement
from ground import template, test
with np.load(FILE) as d:
    a = d["forced"]
    for sector in (108, 109):
        print(test(a, measurement(a), template(d[f"lc{sector}"]), sector))
```

The output order is count, nights, scale, night error, residual sum saved, minimum and maximum deletion scales, then the number of positive phase-shift trials at least as strong. The last column is a count out of 8,192. See [JOURNAL.md](JOURNAL.md) for the design and trials. The drawing uses the same functions. The points in A are [mapcurve](profiles.py) and the images are [spatial](pixels.py). [simultaneous.py](simultaneous.py) implements the paired-time check. C and D use the matched PSF measurements. E uses the forced series including its own October comparison. C–E subtract fitted band baselines from individual observations. F uses the two months of PSF measurements in [alias](ground.py). G uses [coverage25](profiles.py), Table A1 start times and run lengths, and Fig. B.2 of [Guidry et al.](https://arxiv.org/abs/2611.13136). The integer time corrections in G include UTC to TDB and Earth-center light time. The observatory-to-geocenter term is below 0.022 s.

## Online rebuild from the public archives

Only needed to repeat the archive extraction. Add Astropy and requests (reference versions 8.0.3 and 2.34.2). From this directory run

```sh
python3 archive.py --download
```

The inputs go to the ignored `data/cache/debris-rings/` under the repository root. Some IRSA tables took over two minutes each and the service occasionally returned 503. Allow time for backoff. Rerun after transient failures. Cached products are reused. With a populated cache, `python3 archive.py` repeats the reduction and compares it with the shipped evidence. Neither command replaces the evidence. For deliberate version comparisons use `--output new-file.npz` with a new path outside the tracked directory. A changed archive, processing version, roster or survey history can cause a comparison failure. Investigate the differing product or array before accepting a change.

1. [obtain.py](obtain.py) constructs the [MAST TESS](https://archive.stsci.edu/missions/tess/) SPOC paths, asks [TESSCut](https://mast.stsci.edu/tesscut/) for the 21×21 sector 4 stamp and uses the [MIT two-minute lists](https://tess.mit.edu/public/target_lists/2m/) for the controls. The program checks TIC, sector and cadence. [curve.py](curve.py) retains quality zero, cuts beyond seven median absolute deviations scaled to a Gaussian, and requires at least three readings per ten minutes except in sector 4. Model the means at their mean times. A ten-minute exposure attenuates an 11.37-hour fundamental by less than 0.04% and its sixth harmonic by about 1.3%. No deconvolution.
2. [palomar.py](palomar.py) gives the exact [IRSA IBE](https://irsa.ipac.caltech.edu/docs/program_interface/ztf_api.html) query and image-table paths. Match to the propagated position and compare with 15.5–17.5 mag stars in the best unflagged r image, 25–900 arcsec away. Rank by separation and take the first 30 usable in >90% of frames. Correct each field using the median of the other comparison stars, excluding the target. Apply a common median reference per filter, then allow each monthly filter its own fitted constant. We retain the color coefficient but do not assume a debris color for each exposure.
3. [forced.py](forced.py) gives the [ALeRCE TAP](https://tap.alerce.online/tap) query. Signed flux relative to the reference is `1 + sign * 10**(-0.4*(mag - magnr))`. Never average two reductions of one exposure. All rows used have program ID 1 and processing status zero.
4. The four Gaia positions and proper motions are from the [Heidelberg Gaia DR3 service](https://gaia.ari.uni-heidelberg.de/tap.html), source IDs 5161807767825277184, 5161807767824622976, 5161807802185015296 and 5161807321148679808. These inputs and the published stellar parameters are transcribed constants. No raw 2025 ground light curves or Webb data are implied by this replay.

## Data credit

TESS observations from NASA, MIT, the SPOC team and MAST at STScI. ZTF observations from Palomar Observatory, Caltech Optical Observatories and the ZTF collaboration through NASA/IPAC IRSA and the ALeRCE broker. Positions from ESA Gaia and DPAC. The archive providers and cited observers retain credit for the source data.
