# Replay the paired eclipses

In this directory, using Python 3.12, NumPy 2.5.5, SciPy 1.18.1, pandas 3.1.2 and Matplotlib 3.11.2, run the following without an archive cache. The verifier does not use network access, Astropy or requests. Do not disable assertions.

```sh
python3 verify.py
python3 figure.py
python3 verify.py --ledger > /tmp/eruption-ledger.csv
```

The last command writes a CSV to stdout. Choose a different destination on Windows. The first command checks input digests, recovers the four blind orbital frequencies, reselects the sample, refits the models, checks alternate photometry, digitized ground measurements, 384 EX Dra injections and 960 Z Cha simulations. The second redraws [eclipses.png](eclipses.png) directly from the measurements.

**Read the ledger.** There are 65 rows for 61 footprints. Multiple peaks share a sector. Read one `n_orbit` and `cadences` count per sector. Blank statistics are unavailable. Times are BTJD, `days` is first-to-last observed time over 35%, `gap` is the largest step in that interval including one observation on each side. `base`, `excursion` and `q20` use electrons/s. `complete` is the stricter trough and gap sensitivity. `levels` counts shared crossings. H and h35…h75, wing, shoulder-asymmetry and other contrasts are fractions of the excursion. `near/far/narrow` change shoulders or core. `wave` is the fitted log semi-amplitude and `tilt` the contrast after removing that modulation. `local` uses nearby flux fits. `off` is the median at shifted phases, `net` subtracts it. `pdc/fast/pixel/small/wide` are alternate reductions. `width_s` and `centroid_s` are median differences between branches. `area_s` and `scaled_s` are median differences of integrated deficits in seconds of peak rise, measured and predicted by depth scaling. The report's ratio instead divides the two mean profile integrals.

**Evidence.** [cadences.npz](cadences.npz) contains four different kinds of numerical inputs. No FITS files are tracked.

* `tS` and `yS` for sector S store twice-differenced integer microseconds from the TESS origin and selected flux. Two cumulative sums recover times. `tffi93/yffi93` retest the cut tail.
* Alternate series use sector suffixes and three columns, BTJD, shoulder flux and depth. `flagMASK_S` additionally stores both wing deficits and shoulder difference. These reduced rows suffice for the contrast checks. They cannot test a new pixel mask.
* `centroidS` contains x, y and two difference images for each Z Cha localization. Pixel offsets are relative to the nominal position.
* `ground` stores only the numerical phase and mJy pairs read from 780 plotted measurements in [Baptista & Catalán Fig. 1](https://arxiv.org/abs/astro-ph/0012488). The eight Table 1 counts delimit the curves. The square centers, not the model lines, give flux. The horizontal tick fixes phase zero. Plot quantization is about 0.017 mJy per coordinate step.
* [sources.csv](sources.csv) lists 52 standard, 22 fast and five pixel products, 22 cutouts and one original vector plot. Standard SPOC and plot hashes cover file content. TESSCut hashes cover time, quality, flux and projected target coordinates as little-endian doubles, avoiding volatile ZIP/FITS metadata. Counts include alternative extractions. Never sum these into the primary sample.

## Optional archive replay

Also install Astropy 8.0.3 and requests 2.34.2. Run `python3 archive.py` with network access and about 1 GB free in the ignored repository cache. It rebuilds all arrays, target-pixel and full-frame images included, and compares all 224 arrays and 102 provenance rows. `--write` replaces the reference products and is for a deliberate new reduction only. The verifier pins the existing digests. Run on a fresh cache to test archive availability.

[MIT target lists](https://tess.mit.edu/public/target_lists/target_lists.html) supplied the roster. [obtain.py](obtain.py) resolves SPOC filenames in the [STScI public bucket](https://stpubdata.s3.amazonaws.com/) and can retrieve each `control`, `development`, `later` or `fast` group. [pixels.py](pixels.py) uses [MAST TESSCut](https://mast.stsci.edu/tesscut/) for 9 × 9 calibrated stamps centered on SIMBAD positions. A radius of 1.25 or 1.9 pixels with median sky at 3–4.6 pixels supplies photometry. Reject nonzero quality flags and nonfinite samples. Rebuilds also need [the arXiv source](https://arxiv.org/src/astro-ph/0012488). The parser reads vector commands without executing PostScript. This project uses data from the NASA TESS mission at MAST, operated by STScI. Credit the original observers and authors linked in the [report](README.md).

The first archived design is `0ca1c55`. To see the exact original decisions before later measurements in our recorded commit sequence, use `git show b9687fe:investigations/eruption-eclipses/JOURNAL.md` in a full clone.
