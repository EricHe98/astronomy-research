# Reproduce the AU Mic arch measurements

From the repository root, use Python 3.12 with NumPy, SciPy, Astropy and Matplotlib. The offline path needs neither network access nor a data cache. We tested Linux with Python 3.12.14, NumPy 2.5.5, SciPy 1.18.1, Astropy 8.0.3 and Matplotlib 3.11.2.

```sh
cd investigations/au-mic-arches
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python3 verify.py
python3 verify.py --audit
python3 figure.py
```

The first command verifies the stored input hashes, extracts peaks again, compares the complete [peak list](peaks.csv), reruns 240 planted warps, checks the calibration misses and tests the forecasts, absolute and local-bend speeds, circular alternatives, travel-time inequality and Kₛ stopping rule. It also loops over 90 warped counterimages with the 2022 footprint, and compares translating and stationary shapes across three radial ranges. The audit prints the component measurements, controls and sensitivities. The last command redraws [arches.png](arches.png). Do not use Python’s `-O` option, which disables assertions. The optional `verify.py --write` replaces only the derived peak list.

## What is stored

* [archive.csv](archive.csv) contains the exact public product IDs, programs, UTC dates, durations, integration counts and hashes. STIS seconds are total times per combined image. IRDIS seconds are per integration. The original missing cube has no prefix checksum or inferred count in this frozen list. The full-night manifest below now includes it.
* `strips.npz` contains floating-point detector reductions, with NaN for masked regions. Images are 49 by 321 samples, transverse −0.60 to +0.60″ and along-disk −4 to +4″ in 0.025″ steps. Positive axes point along PA 38° and 128° respectively. The values are in relative detector units, unsuitable for absolute photometry.
* `wedge` holds the six Hubble arrays in the order in `reduce.WEDGE`. `checks` holds one-dimensional ridge traces for A1.0, A0.6, the stellar reference and the three omitted-roll cases per epoch. `barYYYY` and `rollYYYY` contain BAR5 images and visit traces. `vltYYYY` and `KYYYYMMDD` contain H and Kₛ stacks. H2021 means September 11, H20210903 means September 3. `split` traces are the two channels followed by chronological thirds. `core` stores the alternate H centering. `sparse` and the September 11 injections use every sixth cube, 19 total. `compact` and `diffuse` contain injected stacks.
* `clean` contains the all-zero-DQ traces from four WEDGE seasons in 2017–21, then the three BAR5 seasons. `bar_visits` and `bar_support` are the four nominal 2022 images and corresponding strict binary coverage maps. Multiply by this mask by setting unsupported samples to NaN, never to zero. The calibration step in `reduce.py` regenerates these from the detector products.
* In the peak list W, B, H and K identify these setups. FullH marks a separate retrospective reduction. Each has SE and mirrored NW measurements. For a crest, height is relative to the adopted plane and prominence is relative to the surrounding troughs. For a bend, height is relative to the chord. An empty separation means no qualifying maximum. The catalog contains every sampled epoch, including controls and failures.

## Optional detector replay

Install `requests` and GNU gzip on Linux, allow several GB of cache space and run from the same study directory. The downloads go to the ignored repository `data/cache/` directory. Hubble data come from [MAST](https://mast.stsci.edu/portal/Mashup/Clients/Mast/Portal.html) and VLT data from the [ESO Science Archive](https://archive.eso.org/). No account or private calibration library is needed.

```sh
python3 obtain.py
python3 reduce.py
```

The first command retrieves the listed STIS CRJ files and IRDIS prefixes. The second verifies the SHA-256 digests, repeats the strict-mask check, reduces the detector data anew and compares every stored array numerically (absolute tolerance 10⁻⁵, relative 10⁻⁴, identical missingness). It never rewrites the reference. A future pipeline recalibration can legitimately change a digest. Inspect the difference before using `reduce.py --write` in a separate copy and revising the stored hashes. The STIS digest covers big-endian science and data-quality arrays plus orientation and exposure time. The ESO digest covers the first 9,400,000 bytes of the Unix-compressed FITS file. This prefix contains the entire first image. A truncated compressed stream can end with a gzip warning. Header, dimensions, length and finite pixel checks must still pass.

### All 704 late H-band integrations

The offline verifier also checks `late.npz` against its hash and the product list, re-extracts the two full-night profiles and their planted variants, and checks the channel, time and readout splits. This archive contains 64 time-ordered `cube_ids` plus complete compressed-file `full_sha256` digests. For each year `deep` contains 49 × 321 images in the order observed, compact addition, diffuse addition. `rest` omits the original integration index. `dit` contains eleven ridge traces, each from one integration index across the night. `thirds` holds the two channel traces then the three chronological thirds. Offline replay starts after detector processing. To repeat the additions and reductions from the actual cubes on Linux, run separately

```sh
python3 obtain.py --late
python3 reduce.py --late
```

Allow 4.99 GB for the compressed cubes and about 1.65 GB in the temporary directory for one night's memory maps. The downloader can resume by byte range and preserves any original prefixes. Full-file hashes, dimensions, integration times, finite pixels and orientation mode must match. The reduction interpolates the wrapped angle to each integration midpoint, uses core-only centering, makes one angular subtraction per integration index across 32 cubes and takes the median of the eleven aligned images. It compares the result to the tracked archive without updating it. Only `reduce.py --late --write` replaces that archive.

## How the sample and images were made

1. Query the [MAST HST search](https://archive.stsci.edu/hst/search.php) around 311.28970°, −31.34089° within 1.3 arcmin, then inspect the program visits and PSF references. HST programs 12228, 15219, 15907, 16205 and 16780 supply 36 target WEDGE products, 78 target BAR5 and 33 references (937 underlying integrations). Require three deep WEDGE rolls over 1,000 s each, excluding the single deep 2018 pointing. Use the corresponding narrower wedge images for the inner disk. The BAR5 check uses different visits. The manifest captures the exact dither selection.
2. For VLT query [ESO TAP](https://archive.eso.org/tap_obs/sync) with `SELECT dp_id,object,date_obs,dp_type,dp_cat,filter_path,prog_id,exposure FROM dbo.raw WHERE instrument='SPHERE' AND ra BETWEEN 311.25 AND 311.33 AND dec BETWEEN -31.38 AND -31.30 AND dp_cat='SCIENCE'`. Select IRDIS OBJECT cubes in the dated B_H and B_Ks sequences in the [journal](JOURNAL.md). These are targeted tests. The short H visits on 2017 October 2 and 2018 June 12 and a separate 92-cube night on 2018 July 11 are outside the reserve. The latter could improve same-season replication. The mixed 2018 Kₛ exposure sequence and the gated 2023–24 Kₛ data are excluded. In the original retrieval ESO returned HTTP 500 for SPHER.2023-08-06T04:00:51.131. We retain 309/310 H cubes and 48/48 Kₛ cubes, using 4,688/31,248 s and 1,536/16,896 s of their integrations respectively.
3. STIS uses 50.77 mas/pixel and ORIENTAT. Locate the two diffraction spikes by median transverse cuts and parabolic interpolation. Replace bit-16 pixels by a 3×3 median. Mask the occulting element and spikes. WEDGE also excludes other flags, nonpositive and high counts. Normalize off the disk and subtract the median early roll library (2010, 2011, 2017) with ±7 detector pixels around the disk excluded. The reference-star check replaces this library with visits to HD 191849 and HD 198939. BAR5 uses a median of separate reference-star dithers normalized outside the disk, with 2018 references for 2018 and 2022 references for 2020 and 2022. Combine dithers within visit before visits. The bilinear mask stress test adds explicit data-quality and count checks for BAR5.
4. IRDIS uses a nightly dither-corrected median center per channel from pixels above 16,000 counts. The Kₛ and alternate H reductions restrict this estimate to the stellar region. Smooth with a 3×3 median and a one-pixel Gaussian. Remove a 16-pixel smooth halo and subtract median references more than 17° away in field rotation modulo 180°. Adopt 12.25 mas/pixel, y stretch 1.0062 and the [SPHERE orientation convention](https://spherical-hci.readthedocs.io/en/latest/reference/conventions.html). Interpolate the parallactic angle to the first integration midpoint and add 135.99° − 1.75°. Average channels and median-combine cubes. No detector flat, thermal sky model or absolute throughput correction enters this position-only check.
5. Smooth along the disk by 0.0375″. Fit across ±0.39″ with a constant background, a bounded profile width and robust residual weighting. Interpolate gaps for smoothing, require valid centers for absolute peaks, smooth the ridge by 0.05″ and refine crest coordinates by three-point parabolas. The chord statistic uses a ±0.25″ baseline and reports positive maxima over 1.20–2.65″. It can bridge small gaps. Use approximate fractional years per observing season, one equal-weight datum per year for the motion fits. An angular slope in arcseconds/yr times distance in pc times 4.74047 gives km/s.
6. The Hubble injections warp real reflected disk images after subtraction with unequal half-widths (0.26–0.48″) and a cosine-squared shape. A no-warp control uses the same random locations. IRDIS injections perturb the smoothed detector images **before** angular subtraction, moving a model ridge of 0.095″ vertical width on both sides. Compact and diffuse trials have respective heights 70 and 50 mas, radial scales 0.14 and 0.23″, and relative strengths 1 and 0.65. These tests check recoverability under the stated morphologies. Neither simulates an independent sky.
