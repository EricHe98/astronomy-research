# Replay EC 82

From the repository root, with Python 3.12, NumPy, SciPy and Matplotlib installed, run the following in a clean checkout. No astronomy packages, archive cache or network are needed for these commands.

```sh
cd negative-results/serpens-shadow
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python3 verify.py
python3 verify.py --audit
python3 figure.py
git diff --check
```

The first run checks the four data hashes, both wing fits and their variants, all 12 pair scores and ranks, the aperture and detector checks, rotation alternatives and optical amplitudes and phases. It prints the radial results including rejected measurements (NaN). The audit also repeats the original 24 injection experiments with seed 18572 and tests opposite swings of 2° or 4° per wing in both directions and on two color backgrounds. It takes longer. Figure generation writes [shadow.png](shadow.png) from the stamps. Font and image-library versions can affect pixels.

## Compact data

* [images.csv](images.csv) gives the MAST product, observation envelope in UTC MJD, scale and SHA-256 for each input. The first 12 arrays of [shadow.npz](shadow.npz) are 361 × 361 samples, north up and east left with zero-based pixel (180,180) at ICRS (277.487°, +1.2462°). One pixel is 0.12″. Recover intensity with `scale * sinh(value / 1800)`, masking −32768. Input units are count rate per pixel for Hubble and MJy/sr for Webb. Scale is the median absolute intensity over valid pixels. Hubble comparisons use only relative spatial changes.
* Keys starting with `tile` instead contain three × twelve **unpacked** F210M sector medians in MJy/sr. Rows follow 190°, 202°, 214°, columns cover 6–18″. Missing means insufficient coverage. The native frame names record visit, exposure and detector. These six crops audit the dates of the 2023 comparison. They overlap the main mosaic.
* [frames.npz](frames.npz) stores F210M detector names, MJD start times, SHA-256 of concatenated big-endian SCI then DQ row strips, and the sampled MJy/sr array. Axes are detector image, position angle (180°, 190°, 202°, 214°), radial bin from 12–18″, ten radial samples and 25 angle samples from −3° to +3°. Native coordinates use each mosaic’s measured light center rounded to 0.001″. Require all positive-weight bilinear input pixels finite with DQ = 0. Median combine frames at each location, then require ≥5 radial samples per ray and ≥13 rays per sector. Compare the log ratios of sector medians, retaining at least four outer bins. Coverage failures remain NaN.
* [optical.csv](optical.csv) gives source, band, day-bin median time and median magnitude. Gaia DR4 G uses barycentric TCB days relative to JD 2455197.5, shifted by 55197 for the MJD origin. ZTF DR24 uses archive heliocentric MJD. No common time correction was applied for this hundreds-of-days test. Do not use these bins for precision timing.

## Extraction and checks

[measure.py](measure.py) caps bright cores for centering, smooths on the common grid (σ = 1 pixel), masks compact sources including EC 86 and takes radial medians every 0.5° within 1″ slices. A sector requires at least half its rays, a radial value at least five of ten samples. The central-star position is fit separately in each image. The angular fit uses a straight continuum, a fractional Gaussian and soft-L1 residuals. [checks.py](checks.py) compares those measurements and performs the stress tests.

For the edge test widen or narrow the half-sector to 4° or 2°, change flank spacing to 10° or 14°, register with three field stars and replace the 190° flank by 180° with linear interpolation to 214°. The final test fits gain plus a tilted sky to the remaining annulus excluding ±23° about the signal, then compares the residual log ratios using the alternate flank. The angular dispersion uses the 68th percentile of absolute deviations from the median across 360 directions. The three-block jackknife deletes adjacent pairs of radial slices. The largest of these scales and absolute variant shifts sets each bar. The width and sky variants are sensitivity tests, not additional observations.

## From the archives

The following optional checks also need Astropy 8.0.3, requests 2.34.2, pandas 3.1.2 and PyArrow 26.0.1 (versions used locally). Run them in the same directory. They cache public data under the repository's ignored `data/cache/`. Avoid sharing a cache with unrelated projects.

```sh
python3 obtain.py --check
python3 obtain.py --detectors --check
python3 optical.py
```

[obtain.py](obtain.py) reads FITS ranges via MAST and validates their lengths and offsets, checks SCI headers, uses each mosaic's WCS linearized at EC 82 and smooths at σ = 0.07″ before bilinear interpolation. Coverage must exceed 97%. Hashes cover the original rectangular SCI crops in big-endian float32, or the original row strips for individual tiles. The tile positions use the full 2023 F210M mosaic centroid. The check compares every packed value and each native digest. Recalibrated products can legitimately differ. Inspect changes before replacing evidence. Running without `--check` rewrites the two original image products. The separate `--detectors` mode reads the two mosaic HDRTAB lists, checks the footprints of all calibrated CRF images centered within 70″ (chip half-diagonal about 46″ plus the 18″ test radius and margin), then replays [frames.npz](frames.npz). Without `--check` it refuses to overwrite that file.

[optical.py](optical.py) requests valid epoch data via ESA DataLink and reads row group 2 in IRSA's public ZTF DR24 HATS partition 30366 by byte range. It checks four objects within 2″ and compares the selected daily medians. Only `--write` replaces the optical table. Neither retrieval script reproduces the literature search or repeats the original selection of the 202° direction.
