# Reproduce the eclipse-clock comparison

## Offline, from a clean clone

Use Python 3.12 and NumPy 2.5.5, SciPy 1.18.1, pandas 3.1.2, Astropy 8.0.3 and Matplotlib 3.11.2. These are the analysis environment versions. The commands below require no credentials, network or archive cache. Run them after the packages are installed. Single-threaded linear algebra speeds up the small fits.

```sh
cd investigations/eclipse-drift
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python3 verify.py
python3 figure.py
```

The verifier also runs by absolute path from any directory. Expected final line is `Passed eclipse timing, independent ground checks and astrometric sensitivities.` The two primary period differences are −13.29 and +7.76 ms. The independent clock stress gives 3.69 and 1.36 ms errors. Use the executable assertions for precision rather than rounding the plot. To disable network calls explicitly, replace the two Python commands with the following from the study directory.

```sh
python3 - <<'PY'
import runpy, sys
def offline(event, args):
    if event.startswith("socket.") and event != "socket.gethostname":
        raise RuntimeError(event)
sys.addaudithook(offline)
for file in ("verify.py", "figure.py"):
    runpy.run_path(file, run_name="__main__")
PY
```

## What is actually replayed?

- [products.csv](products.csv) identifies the 19 MAST light curves, original and quality-zero counts, saved columns’ row counts and SHA-256 digests of the six science vectors. The digest is over contiguous little-endian float64 TIME, SAP flux and error, corrected flux and error, and quality in that order before cropping. For QLP the corrected channel is DET and the two errors are reconstructed as described in the journal. FITS serialization does not enter the digest.
- [photometry.npz](photometry.npz) stores full benchmark time series and target windows. For each product the plain key is TIME in BTJD, the `_flux` array holds the other five rows in float32, and `_median` contains the two full-sector normalization factors. The target windows extend ±3,860 s about the trial epoch and ±3,200 s about quarter phase for the primary two-minute injections. We keep quality-zero rows and apply flux/error requirements separately. Event admission, blind period recovery, integration, injections and block deletions rerun from these samples. Full-sector medians, omitted cadences and original hashes require the archives.
- [ground.csv](ground.csv) holds 72 individual published times, with source keys for Han Table 1, Pulley 2022 Table A1, the four RR rows in Pulley 2025 Table A1, Paschke no. 96 and [Şimşir et al. Table 1](https://dergipark.org.tr/en/download/article-file/5946839). The three TUG26 BJD TDB rows are transcribed in `ground.tug` and checked against the reference clock. Heliocentric inputs are preserved for Paschke. [trend.csv](trend.csv) is the separate approximate red-marker extraction from Pulley 2025 Fig. 15. It includes earlier markers, overlap and points already tabulated. Never append those rows as additional timings. The offline replay uses the printed-figure centers without accessing the PDF.
- [DE.csv.gz](DE.csv.gz), [RR.csv.gz](RR.csv.gz) and [benchmark.csv.gz](benchmark.csv.gz) contain timed Gaia DR4 scan summaries, including the alternate centroid masks. They retain unfit visits where fewer than three CCDs survived. The replay starts at visit medians. It repeats HD 33636’s period search, marginalizes the plate and inner orbit by least squares, projects the timing statistic, measures control-star scatter and adds each edge-on signal to the four fitted coefficients. That operation is algebraically identical to adding the design matrix times the signal to the measured scans and solving the same linear problem afresh.
- [timing.py](timing.py) and [forecast.py](forecast.py) implement the registered fits. [contrasts.py](contrasts.py) compares the published equations, propagates the shared season and computes the physical checks. Its `compare104` applies the same three-season contrast to the [earlier DE CVn centers](https://github.com/EricHe98/astronomy-research/blob/2616902460b4ee11d142ea30b1247f877aa27bce/investigations/de-cvn/README.md) at this study’s epochs. This reuses published summary numbers without rerunning that extraction. [astrometry.py](astrometry.py) uses [sky.py](sky.py) for the independent sky test. [figure.py](figure.py) repeats the timing fits and writes [eclipses.png](eclipses.png). The timeline shows the ground rows available as numerical times. The digitized red markers enter only the trend check. Minor font rasterization differences can change file bytes.

## Optional archive rebuild

Use a separate clean checkout with network access, Requests and pypdf 7.4.2. These commands regenerate the local evidence and populate the ignored repository cache. Do not run them for a blind test. The held sectors have already been opened.

```sh
python3 obtain.py
python3 ground.py
python3 gaia.py
python3 verify.py
python3 figure.py
git diff -- products.csv ground.csv trend.csv
```

The Gaia download uses ESA asynchronous TAP and DataLink with VALID_DATA false, then applies explicit masks. Scan IDs remain strings. The three scripts check product identity, table dimensions or source sets. A changed FITS pipeline, revised PDF or moving archive endpoint can change the rebuild. Compare the numerical arrays and record any differences before updating tracked evidence. Use the dated papers in the [journal](JOURNAL.md) and the exact MAST URIs in the ledger. Credit NASA’s TESS mission, the SPOC and MIT QLP teams, [MAST](https://archive.stsci.edu/), and [ESA Gaia and DPAC](https://www.cosmos.esa.int/web/gaia/credits).
