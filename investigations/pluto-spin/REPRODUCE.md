# Reproduce the Pluto moon forecasts

## Offline replay

Use Python 3.12.14 from a clean checkout. Once the dependencies below are installed the verification and figure scripts require neither network nor archive cache.

```sh
cd investigations/pluto-spin
python3 -m pip install numpy==2.5.5 scipy==1.18.1 astropy==8.0.3 requests==2.34.2 matplotlib==3.11.2 Pillow==13.0.0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python3 verify.py
python3 figure.py
python3 verify.py --refit
```

The first command after the environment setup checks the evidence and forecasts, rebuilds [the visit ledger](visits.csv), calibrates the period scan, verifies every locked model’s training cost and held prediction, reruns the broad and targeted brightness searches and tests all three independent epochs. The figure redraw writes [clocks.png](clocks.png). The last command also re-searches both pole models at both cutoffs and tests the other Hydra pole sense. Allow several GB for the dense frequency grid. Fitting and figure rendering can vary slightly across linear algebra libraries and fonts. A successful run ends with `PASS` and the failed precession decision.

## What is measured

- [frames.csv](frames.csv) lists every selected public WFC3 F350LP exposure, 2010–25. The ≥100 s restriction excludes short pointing and unsaturated-primary frames and avoids mixing filters. [independent.csv](independent.csv) adds the 2007 WFPC2 100 s F555W exposures and the twelve 2022 NIRCam short-wavelength mosaics. MAST root names identify the products. A Webb mosaic counts once even if assembled from multiple exposures.
- [visits.csv](visits.csv) contains both moons in all 139 WFC3 pointing groups. Of these, 106/122 groups and 668/720 accepted exposures enter for Nix/Hydra. Rejections are 13/7 with too few usable frames and 20/10 with aperture disagreement. The `accepted` count precedes this final check. Forecast columns are evaluated at the retained times. The trained wave, fixed pole and wobble are compared with data from the **same rows**. 2018–19 use [forecast1.csv](forecast1.csv), 2025 uses [forecast2.csv](forecast2.csv). [extra.csv](extra.csv) holds WFPC2 and Webb backcasts and forecasts.
- Times in the rosters are reception UTC MJD. Scores use emission MJD TDB after subtracting Pluto light time from the midpoint. [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/) vectors for 999, 901, 902, 903 and 10, LT correction, ICRF, Earth center for Hubble and −170 for Webb. Retrieval used PLU060 merged satellite and DE441 planetary solutions. Exposures separated by more than 0.024 d start a new group. Propagate group-mean positions with velocities to each frame, then use the distorted detector WCS to apply sky offsets from Pluto. Use individual Webb mosaic spans. Hubble's displacement from Earth's center affects light time by at most ~0.024 s. Differential satellite light times are subsecond. Even a 400 s rectangle attenuates a 5.15 h sinusoid by under 0.1%. No instantaneous snapshot claim for a whole visit.
- Anchor on the symmetry of Pluto’s wings, excluding the bleeding core. Fit the moon center within a local sky plane, then a 2015 radial profile with a quadratic background and iterated outlier rejection. Accept offsets <0.85 pixel, core DQ zero or bit 16 alone, no clipped inner profile pixels, residual scatter <2.25 times the background noise scale, and Charon distance >16 pixels. Require ≥2 accepted frames, at least four implant angles with ≥2 samples, and the 0.14 mag concentration check. The small-aperture sensitivity uses a 1.9-pixel radius. The wide sensitivity in the main comparison uses median ratios. The direct check recomputes a median of 2.6-pixel fluxes.
- The arbitrary reduced magnitude is −2.5 log₁₀ of median (fitted counts × PHOTFLAM × 10²⁰ / seconds × (observer AU × solar AU / 1000)²). Smaller means brighter. Per-visit errors take the larger of 0.03 mag, propagated robust median error and half the central 68% range of fractional implant recoveries converted to magnitude. Additional fit and forecast floors are in [JOURNAL.md](JOURNAL.md). No absolute albedo inferred.
- WFPC2 and Webb use local quadratic sky and a 1.9-pixel aperture, including fractional edge weights. WFPC2 uses one common (+0.30,+0.35) pixel shift estimated from early images. Also test zero and Charon shifts. Require three acceptable exposures, center error <1.8 pixels about that offset and Charon within 1.5 pixels. Webb uses individual centroids within 1.25 pixels and tests 1.35 and 2.6 pixels too. The last Nix visit has uncovered outer pixels. The core is covered. Both secondary reductions use the science images and empirical blank-aperture scatter, without per-pixel DQ filtering. Neither supplies an independent high-significance confirmation.

## Reading the arrays and models

[measurements.npz](measurements.npz) uses little-endian numeric arrays and fixed-length strings, no pickles. Keys with a program suffix follow roster order within that program. Column numbers start at zero.

| Key | Columns or axes |
|---|---|
| `stats` | 0 time, 1–3 observer and Sun distances and α, 4–9 unit directions to observer and Sun, 10–15 Charon/Nix/Hydra east and north in arcsec, 16 group, 17 seconds, 18 scaled PHOTFLAM, 19–24 Pluto xy, header shift and Charon residual in pixels |
| same, starting at 25 and 37 | Nix and Hydra blocks of 12. Center residual xy, outer scatter, core flags, profile and small aperture counts, scatter, rejected core count, noise scale, fixed-offset profile, distances to Pluto and Charon |
| `ap` | Frame × moon × four aperture sums at 1.5/2.6/3.6/4.4 pixels and sky scatter |
| `recover` | Frame, moon, azimuth, profile and aperture recovery fractions, noise ratio, clipped core count, blank response. 41,916 trials in total. |
| `other` | Geometry 0–16, moon, Charon and moon xy residuals, three blocks of four (three aperture sums + scatter for default, unshifted, Charon-centered), 23 blank apertures. NaN marks unavailable or overlapping sky. |
| `field`, `zoom`, `labels` | Two example 2018 stacks with projected offsets. Panel A uses group 2, north up, east left, 0.04″ per pixel. |
| `source_sha256` | Raw product versions in WFC3 roster order followed by independent roster order. |

For each forecast row the stored period is in days per two maxima. Time origin is emission MJD 57217. The wave coefficients are constant, log term, linear term, then cosine and sine at twice the reciprocal period. The ellipsoid coefficients are initial orientation in half-turns, tilt and azimuth in radians, pole cycles per year, long/intermediate and short/intermediate axes, then the same three sunlight terms. The rotating body uses orthographic projected area viewed along the Sun/observer bisector. This approximation omits detailed scattering and irregular topography. The period of this model is defined in a frame that follows the pole.

## Rebuilding from the archives

With network access and space for about 7 GB of images, run `python3 independent.py` in the same directory. This reduces the WFC3 FLC, WFPC2 C0M and Webb I2D files from [MAST](https://mast.stsci.edu/) and places a comparison bundle at `data/cache/pluto/rebuilt.npz` under the repository root. It checks the rows against the committed measurements without replacing them. It reports changes to raw file identities separately. If the archive updates a calibration or ephemeris, investigate discrepancies before using the new reduction. `python3 forecast.py` regenerates candidate tables in the cache, leaving all committed forecasts unchanged. Use the verifier for a fully offline refit. The cached extra-table calculation intentionally consumes the locked second forecast.

Credit goes to the HST and JWST observing teams behind the programs in the rosters, NASA, ESA, CSA, STScI/MAST, JPL Horizons and the New Horizons team. This is an independent remeasurement of public data.
