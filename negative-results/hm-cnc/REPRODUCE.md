# Reproduce the HM Cancri pulse timings

## Offline, no archive cache

From the repository root with Python 3.12 and the listed libraries already installed, run

```sh
cd negative-results/hm-cnc
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python3 verify.py
python3 verify.py --audit
python3 figure.py
git diff --check
```

Tested with Linux Python 3.12.14, NumPy 2.5.5, SciPy 1.18.1, pandas 3.1.2 and Matplotlib 3.11.2. The first verifier reconstructs the campaign times, forecast tests and physical alternatives. The default run also checks the shared optical clock covariance, near-contemporaneous lag changes and unbinned X-ray moments in `drift_checks`. The default call also runs `forecast_sensitivity` for the printed-coefficient, clock-covariance, crest-definition and October-background checks. The audit also repeats the blind period search and control experiments. The figure is generated from these measurements. Pixel equality depends on the rendering stack. There is no network or astronomy package dependency on this path.

## What is stored

* [visits.csv](visits.csv) gives one row per pointing. Read `obs` as a string to preserve leading zeros. The last column maps NASA HEASARC cloud keys to SHA-256 hashes of the input files. Catalogue start times are UTC. Analysis times are barycentric MJD on TDB, weighted by live time. Four entries have zero catalogue exposure.
* [folds.npz](folds.npz) contains one 8 × 64 array per positive-exposure observation. Columns cover successive equal bins in [0,1) of Munday's cubic phase. Rows are seconds of coverage, selected counts, comparison counts, two subsets of selected counts, then coverage, selected and comparison counts after the hard-band screen. The last three repeat the originals outside NICER. NICER subsets are PI 25–39 and DET_ID below 34. Chandra uses radius below 1.5″ and the first half in elapsed time. EPIC-pn uses PI below 400 and radius below 12″. The opposite halves follow by subtraction. Counts include the background. One additional key, `nicer_long`, stores 12 rows of first visit BMJD, photon count and the real and imaginary parts of the exposure-weighted first harmonic for the alternate NICER selection. Recover seconds with `arctan2(imag, real) * P / (2*pi)`. The archive replay checks these moments directly against the events.
* [benchmark.csv](benchmark.csv) has no header. Each row contains one block start in barycentric seconds from MJD 55849, ten successive 5 s soft counts and ten corresponding hard counts. This supports a period search independent of the phase binning.
* [optical.csv](optical.csv) reduces Munday et al. Table C1 to inverse-variance weighted nightly times, row counts, delays in seconds relative to their cubic ephemeris and statistical errors before adding flickering. [ztf.csv](ztf.csv) gives the full selected frame list, dispositions, pixel hashes, UTC start JD, mid-exposure BMJD, signed count-to-flux measurements and errors in µJy. Only usable cutouts have pixel hashes. We use UTC start + 15 s for a 30 s exposure and the header seeing as a Gaussian FWHM in pixels (about 1″ per pixel). A digest is over the science array in C order as little-endian float32, excluding volatile header cards.
* To access the numbers behind the plot, import `campaigns`, `predict`, `profile`, `combined`, `detail`, `zsample` and `zfit` from [verify.py](verify.py). For example, `campaigns().tail(4)` returns the four reserved measurements. `campaigns(pn=True)` returns the independent five. Errors in these two outputs are photon-only. Apply `uncertainty(campaigns().iloc[:16])` in quadrature for the primary comparison.

## Re-extract from public archives

Use a separate checkout. Add Astropy 8.0.3, requests 2.34.2 and pypdf 7.4.2. Allow several GB in the ignored repository-level `data/cache`. Run from the same directory as above.

```sh
python3 obtain.py
python3 obtain.py --late
python3 obtain.py --xmm
python3 reduce.py --check
python3 photometry.py
python3 ztf.py
python3 ztf.py --late
python3 ztf.py --check
git diff -- optical.csv
```

[obtain.py](obtain.py) repeats the three 0.12° [HEASARC](https://heasarc.gsfc.nasa.gov/docs/archive/cloud.html) cone queries, resolves mission product names and downloads public processed events and spacecraft ephemerides. [reduce.py](reduce.py) checks input digests, re-extracts all event files, and compares the visit ledger, benchmark and arrays without replacing them. A new pipeline release may change keys or hashes. Investigate any mismatch before generating new products with `python3 reduce.py --late --xmm`. The latter overwrites local outputs.

[photometry.py](photometry.py) rewrites the nightly optical table from [arXiv v1](https://arxiv.org/pdf/2211.09834v1), SHA-256 `f4dae3d7da4ce831d3098709d003f1edb99f3f370079a22992fb8f1a58cc27f9`. Use the stated PDF reader and check the 143-row count. [ztf.py](ztf.py) uses the [IRSA science-image interface](https://irsa.ipac.caltech.edu/docs/program_interface/ztf_api.html). Retry a failed retrieval by rerunning the same command. Existing images are reused. `--check` compares measurements to the tracked ledger and `--export` explicitly replaces it. The timing conventions follow [ZTF's release notes](https://irsa.ipac.caltech.edu/data/ZTF/docs/ztf_extended_cautionary_notes.pdf) and [NICER's TIME definition](https://heasarc.gsfc.nasa.gov/docs/nicer/analysis_threads/time/index.html). Raw-event barycentering, sky masks, aperture changes and other trial ephemerides requiring a new fold cannot be reproduced from 64 bins alone.
