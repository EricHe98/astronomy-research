# Replaying the Crab dust measurements

## Without network or archive cache

From the root of a clean clone, in a Python 3.12 environment with NumPy, SciPy, pandas and Matplotlib installed, run the following. The reference Linux environment uses Python 3.12.14, NumPy 2.5.5, SciPy 1.18.1, pandas 3.1.2 and Matplotlib 3.11.2.

```sh
cd investigations/crab-globules
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python3 verify.py
python3 verify.py --audit
python3 figure.py
git diff --check
```

The first command after setup remeasures every shadow, checks each decision and vector, the reference residuals, physical conversions, earlier-image predictions and expansion rates. It reads the saved method and injection terms from [rates.csv](rates.csv). The ‘Vector transfer’ output compares predictions on disjoint image pairs, including a coasting model with a shared drift fitted only to the training pair. Each ‘omitted-test-field’ margin compares a common law with individual motions in mas/yr. Negative favors the common law. The longer audit recomputes both terms from the patch data and reruns the zero-centered and control tests. Neither verification command rewrites the ledger. The figure command redraws [dust.png](dust.png) from those checked data. The default verifier checks the inputs to the figure, not its appearance.

## Data dictionary

* [catalog.csv](catalog.csv) transcribes Grenman et al. Table A.1. `n` is CrN, `field` is their region. RA and Dec are J2000 degrees. East and north offsets `x,y` and radius `r` are arcseconds. Prior `pmx,pmy` are arcsec/yr, `speed` is the reported km/s at 2 kpc and `dust` is in millionths of a solar mass. Components, rather than rounded speeds, enter the comparison.
* [visits.csv](visits.csv) gives Hubble product basenames, Julian year from EXPSTART, inlier counts, per-coordinate leave-one-out RMS in mas, pulsar residuals in arcseconds if measured and SHA-256 of the unscaled big-endian SCI plane bytes. The pulsar is Gaia DR3 3403818172572314624.
* [patches.npz](patches.npz) contains derived registered cutouts, not survey images. First 92 planes in each stack are in catalog order. Remaining planes, where present, are offset controls. Each 97×97 grid has 0.05″ steps increasing north with row index and east with column index. −32768 denotes no data. Add the corresponding `_sky` and divide by 4096 for local intensities up to a multiplicative constant. The quantization step is the larger of median/4096 and peak absolute deviation/32760. Each `_epoch` is a coverage-weighted mean date. `_weight` records usable fractions normalized over the central 33×33 pixels of each contributing visit. `index` holds zero-based visit numbers and 64-bit Gaia IDs, `stars` their predicted positions and two post-fit residuals in arcseconds.
* [motions.csv](motions.csv) has one row per knot per pairing. Use only `status=keep` for science. Failed fits retain finite diagnostics when available. `coverage` is the smaller of the peak overlap fractions attainable in each direction. `corr` is the lower correlation, −2 if unavailable. `reverse` is the forward/backward closure error in arcseconds. `east,north` are **mas/yr**. Recent mg rows include other_green (number of alternative accepted green pairings) and vector_scale_masyr (maximum of 6.1 and the vector differences in mas/yr against those pairings). Exclude red when computing this working scale. [rates.csv](rates.csv) holds the fits and whole-field deletion ranges. A blank budget means the full systematic tests were not run on that diagnostic.
* Pair codes read from earlier to later. **e** is 1994–96 WFPC2 F547M as delivered, **b** the six separately realigned early fields, **w** 1999–2002 WFPC2 F547M, **a** 2003 ACS F550M, **m** 2013–15 ACS F550M, **g** 2024 WFC3 F547M and **r** 2024 WFC3 F763M. Use **mg** for the wide motions and **ag** for the preselected central test.

## From public archives

This optional step also requires Astropy (tested with 8.0.3), requests and pypdf (7.4.2), several GB of free space and access to [MAST](https://mast.stsci.edu/), [VizieR](https://vizier.cfa.harvard.edu/) and [arXiv](https://arxiv.org/abs/1610.08449). Run from the same study directory.

```sh
python3 obtain.py --refresh
```

The script reads the reference catalog and paper, checks the 92-object sequence, requests individual science ranges over HTTP and re-extracts all stamps before comparing to the published bundle. It checks content ranges and lengths. The selected calibrated Hubble Advanced Products are listed individually in the visit table. `--refresh` replaces only the per-visit intermediate cutouts in the ignored repository cache, reusing any downloaded byte ranges. Start with an empty cache for a fresh transfer. A replaced archive reduction, changed Gaia query or different text extraction can require review. Do not regenerate the reference just to silence a mismatch.

Only SCI enters the registered patches. No additional pixel-quality veto was applied to the archive mosaics. Each plate uses a six-parameter affine correction to Gaia DR3 propagated with proper motions. No annual parallaxes are applied. Mask catalog stars to a brightness-dependent radius and use bilinear sampling on a grid that expands by f(t) = (t − 1080)/(2014.75 − 1080). The median stack uses all valid pixels. For displacement **δ** between stacks in arcseconds on this grid, the recovered vector in arcsec/yr is **r**/(2014.75 − 1080) + **δ** f(t₀) f(t₁)/(t₁ − t₀). Thus the stack epoch approximation affects the residual term. The control positions have their own weights. See [JOURNAL.md](JOURNAL.md) for the locked search settings, departures and selection effects.

For an intentional new reduction only, `python3 obtain.py --write` replaces the input bundle and its two tables. Then `python3 verify.py --write` reruns the audit and replaces both derived ledgers after checking the headline results. Review all changes and redraw the figure. No raw downloads belong in Git.

Hubble data are from the NASA/ESA Hubble Space Telescope archive at STScI, programs 5206, 5354, 6129, 8222, 9787, 13510, 13772 and 17500. This work uses [ESA Gaia](https://www.cosmos.esa.int/gaia) data processed by [DPAC](https://www.cosmos.esa.int/web/gaia/dpac/consortium), served through CDS VizieR. Credit for the catalog and molecular identifications is in the [report](README.md).
