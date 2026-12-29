# Reproduce the TW Hya optical and infrared comparison

## No network or archive cache

From a clean clone, with Python 3.12, NumPy 2.5.5, SciPy 1.18.1 and Matplotlib 3.11.2 installed, run

```sh
cd investigations/twhya-shadows
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
python3 verify.py
python3 figure.py
git diff --check
```

The first command after setup checks the science arrays, recomputes star positions, reference fits, calibration, individual roll and mask results, sector scores, reference splits, shift comparisons, harmonic fits and Webb matches. It also refits both target-only roll differences and reference-star injections. The transport check recomputes 1,440 fixed-scattering alternatives. Panel E shows the nominal 5.8° / 241° model (g = 0.6, height/radius 0.15) with a band over eight complete 2021 reductions and three rotation rates, smoothed by the same 12° kernel for display. It prints both radii, including failed tests. The second regenerates [disk.png](disk.png). Font and renderer versions can affect pixels. In the figure only, bilinear sky projection requires ≥70% valid weight, each image is scaled by its own 88 au median, and the display is clipped at 0.25 and 1.8. Science measurements use the original detector pixels.

[visits.json](visits.json) gives the STIS association roots, target, start MJD, exposure, orientation, crop center in zero-based pixels, stop and SHA-256 of each MAST product. [stamps.npz](stamps.npz) contains 171 × 171 calibrated float32 cutouts and twelve 100 × 151 BAR10 strips in counts/s, keyed by those roots. Missing or flagged pixels are NaN. [webb.npz](webb.npz) contains the 86 × 86 central F356W two-plane cutout for center tests and the polar angle and brightness samples in each annulus plus the input FITS hashes and angular scale. Offline verification hashes sorted array keys and their C-order bytes. Nine metadata-only exclusions in visits.json lack cutouts. The failed June wedge has a retained but unused cutout. The raw archives stay outside Git.

## Optional reconstruction from public products

Also install Requests and Astropy. Run in the same directory. These commands populate `../../data/cache/` and compare every rebuilt source hash, metadata row and cutout to the compact evidence without rewriting it. Use `obtain.py --bundle` or `webb.py` without the check switch only to replace those files after investigating any changes.

```sh
python3 obtain.py jun dec barjun bardec mar23 barmar23 mar24 barmar24 may15 barmay15 mar16 barmar16 corners
python3 obtain.py --check
python3 webb.py --check
python3 verify.py
git diff --stat
```

* Hubble STIS 50CORON data from [MAST](https://mast.stsci.edu/) via `mast:HST/product/{root}_crj.fits` (about 192 MB). GO 13753, 16228, 16785 and 16991, PI John Debes. The roster follows the [journal](JOURNAL.md). Use SCI counts divided by EXPTIME, DQ exactly zero, CRPIX or the documented BAR5 offset, and ORIENTAT in degrees east of north. The 2015 and 2016 PSF-TW-HYA pointings are at the reference star, not the target.
* [Webb GO 1179](https://doi.org/10.17909/dymv-st72), PI Jarron Leisenring. Credit Yu-Chia Lin et al. for the [analysis](https://arxiv.org/abs/2607.23992), HPFRDI maps and Figure 9 method in their [v0.3.0 release](https://doi.org/10.5281/zenodo.21522601). We extracted the three source FITS members by HTTP byte range with ZIP CRC checking. The script can instead retrieve the complete 241 MB release with Zenodo checksum verification. It accepts the same extracted `F200W.fits`, `F356W.fits` and `F444W.fits` in the cache. Use the second plane of the last dimension before deconvolution, center (324.5, 324.5), radii 88 and 141 au at 60.14 pc, ±1.5 native pixels, and a circular moving mean over 45 angle-sorted pixels. These are measurements of the authors' reductions. We do not independently reconstruct the NIRCam reference-star library.
* In our recorded commit sequence the question and sample were recorded in `044673b`. The optical rules after calibration are in `f08d8c1`. The March readout and the plan for the historical and infrared comparison are in `78884f0`. Later checks are retrospective. The BAR10 and F356W checks in verify.py use no additional dependencies.

Based on observations made with the NASA/ESA Hubble Space Telescope and the NASA/ESA/CSA James Webb Space Telescope. MAST at the Space Telescope Science Institute is operated by AURA for NASA. Credit the original program teams and Lin et al. when reusing the measurements.
