# Reproduce the SN 2014J light echo test

Run from `investigations/sn2014j-echo/` with Python 3.12. The offline path needs NumPy 2.5.5 and SciPy 1.18.1, plus Matplotlib 3.11.2 and its bundled DejaVu Sans for the plot. It reads only files here. On a clean Linux checkout with those dependencies installed:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python3 verify.py
python3 figure.py
git diff --check
```

The verifier reconstructs the center, early maxima, tilted predictions, sector and exposure splits, field comparisons, artificial arcs, October failures, color tests and physical scales. It also scans the March window on every earlier optical date and repeats the late detection using radial flanks in place of the opposite fan. It asserts the main numbers and ends with `PASS`. The plot command regenerates [echo.png](echo.png). Compare decoded PNG pixels if libraries change the metadata.

## Inputs and decision history

[fields.npz](fields.npz) supplies the registered stacks and the two optical exposure splits. Retrospective keys oct80 and before80 preserve the revised good-bit mask, march3 drops the fourth March exposure. The raw package step repeats both 80 and 336 warps at the original registration and checks agreement within 10.8″. It preserves 360 control positions per search, which require nearly the full 24″ field. Each 601 × 601 array has 0.04″ sampling, north toward increasing row and east toward increasing column. Figure A reverses the column direction. Decode signed integers as 100 sinh(value/4000) in 10⁻¹⁸ erg s⁻¹ cm⁻² Å⁻¹ arcsec⁻², with −32768 reserved for masks. Optical keys are approximate days after maximum, `before` is 2006, and suffixes a/b give the first and last pairs. `red` and `uv` use their own `pre` fields.

[exposures.json](exposures.json) records all 89 MAST root names, exposure starts (MJD UTC), durations in seconds, SHA-256 digests of the calibrated files, chip positions, guide corrections, orientation, calibration and affine terms. Average the exposure midpoints within each group and subtract 56690.0. The earlier 2006 and 2013 groups are references only.

| Program | Camera, band and purpose | Frames |
|---|---|---:|
| 10776, Mountain | ACS/WFC, F555W and F814W backgrounds | 4 + 4 |
| 13626, Lawrence | WFC3/UVIS F555W benchmarks | 24 |
| 14146, Lawrence | WFC3/UVIS F555W, three dates | 28 |
| 14700, Sugerman | WFC3/UVIS F555W, three dates | 12 |
| 15166, Filippenko | WFC3/UVIS F555W, final training date | 2 |
| 17744, Lawrence | ACS/WFC F555W, March and October 2025 | 4 + 1 |
| 13300, Rubin and 17535, Veilleux | WFC3/UVIS F336W, 2013 and 2024 | 3 + 3 |
| 15645, Sand | ACS/WFC F814W, 2019 | 4 |

The [ESA Hubble archive](https://hst.esac.esa.int/) ObsCore footprint search used `1=CONTAINS(POINT('ICRS',148.9255,69.6739),s_region)`. Expand product associations into unique exposures, including the short individual root identifiers in the Hubble Legacy Archive filenames. The precise list is in [obtain.py](obtain.py). Exclude the 12 × 4 s brackets in the first benchmark and the zero-duration archive entry jfeo02auq. No duplicate drizzled products. The color checks are targeted visits, not a census of all Hubble filters.

The [log](JOURNAL.md) grew in stages. Inspect commits `cd3d04b` (design), `6f617a0` (training and 2025 test), `33fc77c` (March result and October prediction), `3f37a47` (October failure and UV prediction) and `feb22dd` (UV result and red prediction). The color tests are conditional follow-ups. The 60% October diagnostic, disjoint half-stack comparisons, sector extent and enlarged error are retrospective.

## Optional rebuild from public calibrated exposures

Start with a fresh checkout and empty repository-level `data/cache/`. Add Astropy 8.0.3 and Requests 2.34.2. Downloads total 4.40 GB, with additional space for intermediates. The [MAST](https://archive.stsci.edu/) inputs are pipeline-calibrated, charge-transfer-corrected FLC files. NASA/ESA Hubble data are credited to the programs above and STScI.

```sh
python3 obtain.py training
python3 register.py training
python3 obtain.py 4073 4275 uvpre uv redpre red
python3 register.py 4073 4275 uvpre uv redpre red
python3 register.py --check
python3 register.py --strict
```

The check command compares the original file digests, registration parameters and every packed image pixel without overwriting the evidence. The strict command reuses the eight registered-grid inputs from March and 2006, replaces the spline with an all-valid bilinear stencil and tests a planted arc through stacking and subtraction. It does not rewrite the reference. If MAST recalibrates a file or numerical libraries change interpolation, inspect the disagreement. Use `register.py --bundle` only to intentionally replace the two replay inputs in a separate checkout. Rebuild from empty cache after any extraction change.

[extract.py](extract.py) evaluates distorted WCS coordinates and samples only where all contributing bilinear corners have zero DQ. It uses SCI PHOTFLAM and the nominal native pixel area. [register.py](register.py) fills holes locally for spline translation, rejects weak footprint support and combines exposures with a five-scale outlier cut. The single October exposure lacks multi-frame rejection. [echo.py](echo.py) smooths with a 1.25-pixel Gaussian, matches the reference over 3.55″–8.9″ and samples opposite rays. Neither this relative calibration nor the asinh compression is designed for precision absolute colors. Control stripes enter after subtraction. Their recovery measures field-rank sensitivity only.
