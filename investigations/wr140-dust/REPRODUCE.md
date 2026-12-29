# Replaying the WR 140 shell comparison

## Clean offline clone

From the public repository root at this revision, use Python 3.12 with NumPy 2.5.5, SciPy 1.18.1 and Matplotlib 3.11.2. No network, source mosaics, catalogue files or cache are required for these steps. Use normal Python with assertions enabled.

```sh
git diff --check origin/main...HEAD
cd investigations/wr140-dust
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
python3 verify.py
python3 verify.py --audit
python3 figure.py
```

The short check hashes the four inputs, regenerates the saved 2022 prediction, checks registration and coverage, recomputes the three correlation matrices and motion profiles, enumerates label assignments, and runs the mask, rotation and opposing-sector checks. The retrospective stress tests also split the arc by angle, measure mask-edge residuals and remove radial means from the motion score. The second command also rebuilds the simulations (seed 531, 128 full seven-shell realizations per scenario). The third redraws [the figure](shells.png). Different font libraries can change text pixels. `python3 assess.py` prints the full matrices, rejected-shell diagnostics and sensitivity summaries. The early `--freeze` mode deliberately refuses to overwrite an existing prediction.

## Data behind the figure

[2022](2022.npz) and [2023](2023.npz) are small derived cutouts, sufficient to change the analysis without re-fetching mosaics. The keys begin with `f770w_`, `f1500w_` or `f2100w_`.

- `map` is an integer array indexed by sector (C1, opposite), radius (4.5–45.5″ at 0.05″) and position angle (200–240° or 20–60° at 0.2°). Decode with `patterns.data`. −32768 is missing, otherwise intensity in MJy/sr is 0.05 × sinh(value/2000). The grid samples a resampled mosaic. Its cells are not independent.
- `meta` stores header MJD-AVG, PA_V3 and measured spike angle modulo 60° in degrees, center corrections in east/north arcseconds, tie count, two coordinate scatters in arcseconds and zero-based center pixels. `field` gives Gaia positions in east/north arcseconds relative to WR 140. `ties` gives the zero-based catalogue row, predicted x and y, fitted offsets in pixels, peak-to-residual ratio and inclusion flag. `sha` is the SHA-256 of the original SCI array in C order as big-endian float32.
- [Forecast](forecast.npz) holds `trace` (2022 radius in arcseconds for each of shells 3–16 and each angle) and `peak`, `valid`, `prediction` (flank-subtracted intensity, valid mask, dimensionless residual) with an additional leading filter axis in the order above. Panel A uses the sky maps with a radial Gaussian background (σ = 0.60″) subtracted and asinh stretch with gain 2 × (radius/20″)³. Panels B–D use `assess.trial` keys `table`, `left/right` and `grid/corr/move`. The plotted percentages refer to residuals relative to local brightness with the floor specified in the [journal](JOURNAL.md).

[detector.npz](detector.npz) contains the retrospective F770W detector test. The first axes of `sums` and `support` are visit, exposure, radial beam (center, inner, outer), shell and angle. Divide the sums across selected exposures by the corresponding integrated mask weights before subtracting the two flanks. `trace` and `valid` are the separately fitted radii and geometric masks. `planted` stores synthetic sums across all exposures, with a shared or shell-specific pattern in place of the exposure axis. `names` and `sha` identify each calibrated CRF file and SHA-256 of its first 4,450 FITS blocks. The ordinary verifier checks the direct matches, split exposures, quality thresholds and both simulated skies. No detector credentials or cache are needed.

## Re-extracting from public archives

For the optional source audit install Astropy 8.0.3, pandas 3.1.2 and requests 2.34.2 in addition. From the same study directory run

```sh
python3 obtain.py 0
python3 obtain.py 1
python3 detectors.py
```

These commands write downloads only to the repository's ignored `data/cache/` directory, rerun the field registration and compare the arrays to the saved versions. They are intentionally separate from the offline check. The first generation used `--write` in a directory without a saved cutout. The names of derived files and their hashes are pinned in [verify.py](verify.py). Archive pipeline replacements can change the SCI hash, and a reordered Gaia query can change tie indices. Investigate mismatches before adopting a revised extraction.

The inputs are the six public [MAST JWST products](https://doi.org/10.17909/z8rb-ns85) from programs 1349 and 3823, with filenames `jw01349-o058_t001_miri_{filter}_i2d.fits` and `jw03823-o004_t009_miri_{filter}_i2d.fits`. We used their calibrated SCI mosaics, not PSF-subtracted literature images. MAST is operated by STScI for NASA. Gaia DR3 (ESA and DPAC) field positions and proper motions come via CDS [VizieR I/355](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=I/355/gaiadr3), 95″ around 305.11657°, +43.85452°. Propagate to each band's MJD, using zero where proper motion is missing. Fit a Gaussian plus local plane on field peaks outside the central 125 pixels and take a median translation after rejecting offsets more than 0.75 pixel from the median. This does not correct local distortion or time-dependent PSF structure.


[detectors.py](detectors.py) reads the 24 exposure names from the two F770W mosaic HDRTAB extensions. It requests 12,816,000 bytes per exposure from MAST (about 308 MB altogether), covering SCI, ERR and DQ. Run it after both mosaic commands. It checks the detector file prefixes and recomputes both real and injected profiles, including the exact overlap of the bilinear stencil with the quality masks. The optional `--create` refuses to overwrite the checked-in detector product.
