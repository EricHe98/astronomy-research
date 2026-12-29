# Reproduce J2307−0002

Run from this directory. The scripts locate the repository automatically. Use Python 3.12 and a fresh virtual environment. The reference run used Windows, Python 3.12.14, NumPy 2.5.5, SciPy 1.18.1, pandas 3.1.2, Astropy 8.0.3, Matplotlib 3.11.2, requests 2.34.2 and PyArrow 26.0.1. Keep assertions enabled. For deterministic reductions set OPENBLAS_NUM_THREADS and OMP_NUM_THREADS to 1 before starting Python.

```sh
python -m pip install numpy==2.5.5 scipy==1.18.1 pandas==3.1.2 astropy==8.0.3 matplotlib==3.11.2 requests==2.34.2 pyarrow==26.0.1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python verify.py
python verify.py --profiles
python figure.py
```

The first verifier checks the digest of [six native-pixel extracts](windows.npz), repeats continuum fitting, fixed scores, equivalent widths, the common-coverage hydrogen test, the observed figure bins and the arithmetic of the archived model comparisons. The slower `--profiles` option reruns the main six-family fits at their recorded final Sobol depths and checks all four plotted model curves in every bin. Neither needs a network or a prior cache. Both redraw the figure. The sample search, control fibres, wavelength alignment and additional model grids still require the archive workflow below.

Each NPZ member is named for its visit in JSON. Rows are vacuum wavelength (Å), archive flux, inverse variance and integer mask stored losslessly in float64. Columns keep the native sampling in 7650–9500 Å and within 55 Å of Ca K, helium 5877 and Hα. Do not interpolate across the omitted wavelength spans. After fetching the originals with `gas_source.py`, use `python verify.py --archive` to check the six source FITS digests and regenerate the arrays in memory. The exact slicing is in `verify.cutouts`.

Running `figure.py` alone redraws [the figure](calcium.png) from [evidence.json](evidence.json) without network access. Bin values are fractional excesses. Add one to obtain relative flux. Order, units, model names and quantiles are in the file. Times are observing MJDs from the releases, with DESI 59481.276 rounded down. Compare epochs only. There is no phase connection.

## Replay just this star

Allow about 1 GB. Set `J2307_CACHE` to an absolute scratch directory or accept the ignored repository `data/cache` directory. Files are in its `wd-debris/gas` subdirectory. Use a fresh cache to force new downloads. Public survey servers can throttle transfers. A partial download or failed assertion is a gap, never a nondetection.

```sh
python gas_source.py
python gas_models.py ensemble
python evidence.py
```

This writes `j2307/target.json` in the gas cache. It should reproduce the committed record apart from the `survey` key, floating-point rounding and possible updates to live catalogues. Compare the input digests first. The 13 same-field Sloan controls download on demand. The full survey below checks the list. The expensive command is the ensemble. The no-argument model command is a smoke test only.

| Observation | Public retrieval key |
|---|---|
| [Sloan DR17](https://www.sdss4.org/dr17/spectro/spectro_access/) | SpecObjAll in a ±0.002° box. Plate–MJD–fibre 0381-51811-0425 and 4209-55478-0518, including the non-primary spectrum. Also plate 4209, spectrograph 2. |
| [LAMOST DR11](https://www.lamost.org/dr11/v2.0/doc/lr-data-production-description) | VizieR V/162 within 6″. Observation 367608207, MJD 57303. Release versions of the same exposure count once. |
| [DESI DR1](https://data.desi.lbl.gov/doc/organization/) | Iron main/bright HEALPix 18838. Match mean fibre coordinates in a ±0.004° box in Data Lab desi_dr1.zpix. Target 39627790546378313, tile 22108, night 20210923, exposure 101427, fibre 1398, camera z2. Single-exposure coadd and calibrated frame share photons. |
| [SDSS-V DR20](https://www.sdss.org/dr20/) | Astra 0.8.1 mwmStar and mwmVisit 70865248, BOSS/APO field 104616, MJDs 59847 and 60612. Use BOSS v6_2_1 daily lite spectra with catalogue IDs 27021597929651403 and 63050395069345947. Four integrations on the first night, one on the second. Use Astra visits only to audit the wavelength frame. |
| Context | [DESI WD catalogue v1](https://zenodo.org/records/23453342), [Gaia](https://gea.esac.esa.int/archive/) DR4, [CatWISE 2020](https://irsa.ipac.caltech.edu/data/WISE/CatWISE/), [Legacy Surveys DR10](https://www.legacysurvey.org/dr10/) and UKIDSS LAS through [Data Lab](https://datalab.noirlab.edu/). Queries are in gas_source.py. The anonymous Data Lab token is public. |

Spectra use archive vacuum wavelength grids and native inverse variances. We use the release corrections as delivered. A Doppler coordinate is c(λ/λ₀ − 1) relative to the atomic line, without subtracting a fitted stellar velocity. Do not interpret small centroid differences as radial-velocity changes. Broadening within a long exposure is possible. Basic masking requires finite flux and positive weight. DESI additionally requires a clean pixel mask. The union-mask stress test rejects every flagged pixel and can leave too few samples. BOSS plate controls use the all-exposures mask.

## Replay selection and calibration

Allow at least 8 GB free and time for 16,754 individual survey files. Two workers share the public mirrors. Re-run a stopped download to resume it. The optional local Montreal White Dwarf Database snapshot only augments printed names. SIMBAD cross-references are live and can change.

```sh
python gas_sample.py
python gas_archive.py legacy
python gas_archive.py pilot
python gas_blind.py pilot
python gas_results.py pilot
python gas_archive.py survey
python gas_blind.py survey
python gas_results.py survey
python gas_prior.py
```

Then run the three target commands above if needed, followed by

```sh
python evidence.py --full
python figure.py
```

The full command regenerates evidence.json. The fit checksums cover the spectral inputs and the model, source, measurement and line-scoring code. The alignment record compares each Astra visit with its BOSS daily spectrum by minimizing the median absolute flux difference weighted by inverse noise over −850 to +850 km/s in 1 km/s steps. The keys 4000, 6400 and 8450 refer to windows ending at 5500, 6720 and 8740 Å. Each entry gives the best shift, minimum discrepancy and zero-shift discrepancy. A common displacement of noise and lines is evidence about the reduction. Compare the six manifest and score SHA-256 values under `survey.sha256`. Input ordering is deterministic. The calibration gate is enforced before the survey. The survey script selects one highest-S/N coadd per star. The parent cut uses catalogue S/N and the spectral cut uses median red S/N. A score row is stored for every trial, including missing coverage. Survey equivalent widths use the Sloan log grid only. Post-selection measurements recompute pixel widths on each native grid.

## How to challenge the fit

- **Noise.** Fit sidebands first, rejecting only extreme residuals there. Cap inverse variances at the sideband 90th percentile. Propagate the polynomial fit as a dense covariance and a separate 2% uncertainty per line. Increase pixel errors by the largest robust scatter or block-sum scatter at 6, 12 and 20 Å. Test a line, quadratic or cubic baseline and exclusions of 23–26 Å. The fixed score uses nonnegative template weights divided by the covariance diagonal and the full covariance in the denominator. Its displaced controls use 25 Å steps within ±600 Å, requiring at least 43 Å from every real line. Use their sample standard deviation if larger than one. They overlap and are not independent draws. The reported direct-width errors include this floor and the largest continuum shift. The shape fits use the native covariance and vary the continuum and noise separately.
- **Six families.** Use the same pixels and covariance within each comparison. A circular annulus with surface emissivity proportional to radius⁻³ has uniform area density in projected velocity space. Integrate across it, permit a linear brightness gradient between −0.8 and +0.8 and convolve with a Gaussian. Uniform projected outer speeds span 130–540 km/s, inner speeds span the outer speed to 850 km/s, and offsets span ±120 km/s. Intrinsic blurs are 15, 40, 65 or 90 km/s. The hydrogen annulus shifts to Paschen 16, 15 and 13 and predicts Pa14. At Pa14 all models allow a zero-mean nuisance line of width 230 km/s and 2 Å standard deviation in equivalent width, marginalized in the covariance.
- **Rivals.** One Gaussian has centroid ±600 and width 10–500 km/s. Two narrow lines have independent centroids ±700, widths 5–90 and arbitrary relative strength. A central line and symmetric satellites share width 10–155, centre ±120, separation 100–620 km/s from centre, central fraction 0.15–0.75. The sixth family is the continuum alone. Each emission model shares kinematics across lines. Outer line strengths relative to the middle span 0.5–2 log-uniformly. Integrate the mean strength analytically under a half-normal prior of scale 12 Å. Instrumental Gaussian widths are approximate, 32 km/s for DESI, 60 for BOSS and SDSS-V, 72 for older Sloan and LAMOST. Add pixel width divided by √12 in quadrature. The wide sensitivity test increases instrumental widths by 35%.
- **Numerics.** For each shape p and inverse covariance W the unpenalized χ² gain is max(0, pᵀWy)²/(pᵀWp). Retain the largest gain in each family and sum across the specified nights. The integrated fits supply conditional parameter ranges and plotted means, with a half-normal 12 Å scale for the amplitude. Start at 65,536 scrambled Sobol samples, doubling to at most 1,048,576 for low effective counts. A second scramble checks the finite search. Secondary runs use 32,768 samples and are directional tests only. The figure averages 2,048 stratified draws. The reported comparisons use no model probabilities.
- **Continuum response.** For measured widths and every shape use a common inverse-variance smoothed F/C within each feature (100 km/s Gaussian) on both axes of the continuum covariance, including its 2% floor. This propagates −F/C². Scores against zero retain F=C. Sky residuals are additive.
- **Ca K.** Integrate positive absorption over ±4 Å at 3934.777 Å with fractional edge pixels. Fit a line on offsets −27 to −14 and +10 to +23 Å. Add the largest shift for outer bounds (−24,+19) or (−31,+26) and 2% normalization in quadrature with residual-inflated pixel and continuum errors. Report max(0, EW) + 3σ as a sensitivity bound. This measures net absorption without separating interstellar and photospheric components.

Please retain the survey acknowledgments and check the original data-use terms for reuse. The MIT license covers repository software. The surveys retain their own data terms.
