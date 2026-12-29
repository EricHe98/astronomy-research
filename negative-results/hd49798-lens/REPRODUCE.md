# Replay HD 49798

Run from a clean clone. The offline path uses Python 3.12, NumPy, SciPy and Matplotlib. Use one BLAS thread for small matrices. No archive credentials, downloads or cache are required.

```sh
cd negative-results/hd49798-lens
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
python3 verify.py
python3 verify.py --audit
python3 figure.py
git diff --check
```

The numerical checks and figure use Python 3.12.14, NumPy 2.5.5, SciPy 1.18.1 and Matplotlib 3.11.2. Rendering can depend on the font and library versions.

The short check propagates both X-ray limb interpretations, repeats the fitted contact jumps and tests smooth tidal leakage. It hashes [photometry.npz](photometry.npz), enumerates every center and its counts, refits sectors, blocks and the diagnostic grid, checks both failed thresholds and repeats the physical and localization calculations. It also rebuilds both same-rotation comparisons and their half-sector, sector and season deletions directly from the original times and fluxes. The audit adds the full blind phase searches, 256 paired simulations, 150 real-background injections, orbital alternatives and contact controls. The figure recomputes the amplitudes and the two stacks. Inspect the before, inside and after counts in lines beginning with `crossing`.

## What the extract contains

- `planet`, `lens`, `early`, `reserve`, `fast` key prefixes followed by sector and field. `t` is integer hundredths of a second since BTJD 1000, with BTJD = BJD TDB − 2457000. `pdc` and `sap` are ppm relative to that sector’s retained median. `meta` gives TIC, sector, input count, nominal cadence in days, CROWDSAP and FLFRCSAP. Use the delivered barycentric times. Approximate the integration by the nominal cadence, including readout gaps. No additional dilution correction to PDCSAP.
- `file_` keys record filenames and SHA-256 for 21 SPOC light curves and four target pixel files. Product metadata may change. The replay checks numerical arrays separately.
- `pix` keys contain the mean field (temporal median), aperture, source coordinates in cutout pixels, the negative cosine at twice the orbital frequency, the 151 fitted maps (trial zero, then the control grid) and raw aperture estimates. The alternative positions in [frames.py](frames.py) are selected Gaia DR3 sources from a [VizieR I/355/gaiadr3](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=I/355/gaiadr3) field around 102.01955°, −44.31620°. The subpixel registration is approximate.
- `ffi` keys give the quality-zero median fields, target x and y, detector row, input count and SHA-256 of the concatenated TIME, TIMECORR, FLUX and QUALITY arrays converted to big-endian float64. Where available, they include the three aperture scores and the 3.2-pixel time series (BTJD, ppm). Subtract TIMECORR and add an interpolated Earth-to-barycenter delay at the target. The geocentric approximation omits a spacecraft displacement of order a second. These series do not enter the primary test.

## Optional archive replay

With network access and Astropy and Requests installed, run `python3 obtain.py` from this directory. This looks up TIC 170203297, 382044802 and 333657795 at [MAST](https://archive.stsci.edu/missions-and-data/tess), downloads the named SPOC sectors and four 15 × 15 [TESSCut](https://mast.stsci.edu/tesscut/) fields (33, 34, 61, 87), and recomputes the extract in memory. The raw cache is under `../../data/cache/` and stays out of Git. `--write` is for creating an absent extract in a scratch copy only. It refuses to overwrite the reference. Numerical content and cutout digests take precedence over repackaging changes. The offline check cannot repeat the raw pointing regression, verify the archive's absolute timing or re-query the literature.

## Provenance

The initial [physical forecast](https://github.com/EricHe98/astronomy-research/commit/ede3439), [calibration](https://github.com/EricHe98/astronomy-research/commit/a542262), [first pair and diagnostic freeze](https://github.com/EricHe98/astronomy-research/commit/6f29c5a) and [reserved result and full-frame plan](https://github.com/EricHe98/astronomy-research/commit/c59a7f4) predate the move into leads. Git records the decision sequence, without attesting independently to archive access times.

NASA’s TESS mission provides the observations, processed by the Science Processing Operations Center and distributed by STScI through MAST. Field identifications and parallax use [ESA Gaia](https://www.cosmos.esa.int/web/gaia) and DPAC data, with CDS VizieR and AAVSO VSX. The physical priors are published measurements linked in [the report](README.md).
