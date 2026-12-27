# Reproducing the metal-star comparison

Use Python 3.12 with NumPy, SciPy, pandas, requests, Astropy and Matplotlib. From `investigations/magnetic-scars` on a clean clone run the following without network access.

```sh
python verify.py
python verify.py --figure
python verify.py --all
```

The default checks the clock fits, both unrestricted half searches, simulated control counts and TESS projections. The other options redraw the figure and rescan the whole sample. series.csv.gz contains barycentric MJD TDB, normalized flux and fractional error by source ID and band. signal2.py transcribes the seven field and iron pairs from [Table 1](https://arxiv.org/abs/2402.16526) with minute-resolution observing times, approximating the observatory by a common Chilean location for the barycentric correction. The light-time difference between sites is negligible here.

For a network rebuild use `python obtain.py`, then `python verify.py --write --figure`. The latter replaces the derived Gaia evidence. Archive availability can change the coverage. The published roster and ID choices are fixed in stars.csv. Match on ID as text. The reference used DR4 DataLink valid_data=false, required ≥5 G CCDs per visit, positive flux and error, and rejected excursions exceeding six times the larger of robust scatter and formal error including a 0.002 floor. Convert TCB days after JD 2455197.5 to TDB. Use a seven-sample-per-peak Lomb–Scargle grid, refine locally and estimate amplitude errors using the larger of formal and one-day-gap grouped residual covariance. Group sign flips preserve the relative values of visits separated by less than a day. Later gain uses an early fitted waveform with a free late mean. Except where explicitly trained on the first half, period selection used both halves.

For the supplemental TESS check use 9 × 9 TESSCut stamps with proper-motion-adjusted positions. Subtract a frame median outside the source, use a Gaussian-weighted core, drop flagged cadences and bin to four hours. sectors.csv.gz retains times, weighted count rates, background and the first three off-target components. Project sector intercepts, slopes and optional components out of both data and trial waves. ZTF queries and Sloan index extractions require network access and are outside the offline check. Sloan index errors propagate both sideband and flux uncertainty. The measurements are broad line indices, not magnetic atmosphere fits.
