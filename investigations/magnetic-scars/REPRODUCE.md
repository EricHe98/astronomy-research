# Reproducing the metal-star comparison

Use Python 3.12 with NumPy, SciPy, pandas, requests, Astropy and Matplotlib. From `investigations/magnetic-scars` on a clean clone run the following without network access.

```sh
python verify.py
python verify.py --figure
python verify.py --all
python verify.py --flips
```

The default checks the three random-period comparisons (200,000 draws each, seed 816), seven nearby comparison stars labelled field in the series, the clock fits, both unrestricted half searches, simulated control counts and TESS projections. The other options redraw the figure and rescan the whole sample or run the slower J0735 group-flip experiment. The last command runs 256 complete searches and can take ten minutes. The group-flip count supplied by reviewers used unspecified settings. The check uses the independently replayable seed-735 count. series.csv.gz contains barycentric MJD TDB, normalized flux and fractional error by source ID and band. signal2.py transcribes the seven field and iron pairs from [Table 1](https://arxiv.org/abs/2402.16526) with minute-resolution observing times, using a single terrestrial location in Chile for the barycentric correction, including the ISIS observation at La Palma. The light-time difference between sites is negligible here.

## Ground transfer and the extra spectra

The default verifier reads `ground.npz` with no network access. `python ground.py` rebuilds that file from Sky Patrol V3 and the reassigned Gaia comparison. The archive can add live observations. Preserve the original file for exact replay. Each named array carries BMJD TDB, flux and error in mJy, camera and image number in the unique field F0819-30_2009. The subtraction array uses a local index. `gaia13` stores the extra Gaia time, fractional flux and error. See `ground.IDS` for exact star identifiers. The default data use release 85548276addd484b, serve ID 59a069d24cd114b7. Subtraction serve ID is 323dcb2d955c0a18.

* Keep g, quality zero and positive error. Within each camera and 365.25-day season from MJD 57560 reject deviations of at least six times the larger of the quoted error and 1.4826 times median absolute deviation. Include nondetections. Project weighted block means out of the data **and** model. Normalize the Gaia two-harmonic template to unit fundamental. Use the larger of formal error and the 30-day grouped score error, including the finite-group correction. For same-image differences subtract before fitting and add flux errors in quadrature.
* For the independent period check fit four free harmonic coefficients on 8.895–8.910 days and jackknife whole seasons. In the plot, subtract the fitted camera-season constants and show 16 weighted means with the larger of formal and grouped errors. Comparisons use unbinned data.
* For CTIO on 23 February 2008 and the VLT on 23 October 2017 sample each UTC date every six minutes, retaining altitude above 20° and Sun below −10°. Use barycentric times and the existing seven-point fit. For the two 2027 example times refit the field at 101 periods spanning ±0.001 day on the light cycle and propagate the fitted covariance, inflated when reduced χ² exceeds one.

Credit [ASAS-SN Sky Patrol V3](https://asassn-v3.ifa.hawaii.edu/docs/citation.html), Shappee et al. (in preparation), [Kochanek et al. 2017](https://doi.org/10.1088/1538-3873/aa80d9) and [Shappee et al. 2014](https://doi.org/10.1088/0004-637X/788/1/48).

## Original Gaia and TESS work

For a network rebuild use `python obtain.py`, then `python verify.py --write --figure`. The latter replaces the derived Gaia evidence. Archive availability can change the coverage. The three Gaia catalogue queries in obtain.py check the DR4 frequency fields, classification and empty rotation table by source ID. Field controls are the eight nearest non-target DR3 sources with G between 14 and 16 to 124.66935°, −31.17680° in a 300″ VizieR I/355 cone. Seven returned DR4 series by the same ID. They do not enter the roster. The published roster and ID choices are fixed in stars.csv. Match on ID as text. The reference used DR4 DataLink valid_data=false, required ≥5 G CCDs per visit, positive flux and error, and rejected excursions exceeding six times the larger of robust scatter and formal error including a 0.002 floor. Convert TCB days after JD 2455197.5 to TDB. Use a seven-sample-per-peak Lomb–Scargle grid, refine locally and estimate amplitude errors using the larger of formal and one-day-gap grouped residual covariance. Group sign flips preserve the relative values of visits separated by less than a day. Later gain uses an early fitted waveform with a free late mean. Except where explicitly trained on the first half, period selection used both halves. For the transfer test, independently scan each half, refine the two-harmonic fit within 0.035 d of its own peak and carry only the first-half model forward.

For the supplemental TESS check use 9 × 9 TESSCut stamps with proper-motion-adjusted positions. Subtract a frame median outside the source, use a Gaussian-weighted core, drop flagged cadences and bin to four hours. sectors.csv.gz retains times, weighted count rates, background and the first three off-target components. Project sector intercepts, slopes and optional components out of both data and trial waves. ZTF queries and Sloan index extractions require network access and are outside the offline check. Sloan index errors propagate both sideband and flux uncertainty. The measurements are broad line indices, not magnetic atmosphere fits.
