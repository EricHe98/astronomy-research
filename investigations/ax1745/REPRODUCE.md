# Reproduce AX J1745.6−2901

## Offline from the repository root

Use Python 3.12 and the following packages. Installation is the only network step in this path. In a prepared environment start with the second command. Do not run Python with assertions disabled.

```sh
python -m pip install numpy==2.5.5 scipy==1.18.1 pandas==3.1.2 matplotlib==3.11.2
python investigations/ax1745/verify.py
python investigations/ax1745/figure.py
```

The first script checks the compressed evidence hashes, metadata and count identities, repeats calibration, controls, all contact decisions and sensitivity fits, and compares every column with [contacts.csv](contacts.csv). It also tests a gap spanning a simulated bright edge. A pass ends with “Continued orbital decay is unresolved.” The second command redraws [eclipses.png](eclipses.png) with the Agg backend. No FITS files, archive cache, internet or credentials are needed. Only use `verify.py --write` to deliberately replace the timing ledger after reviewing changes.

## From tables to claims

- [roster.csv](roster.csv) contains the 67 modern pointings including observations without events. Preserve leading zeroes in observation identifiers. [intervals.csv](intervals.csv) gives both NuSTAR modules for each potential return with times in seconds. A cycle can appear in a file span but lie in a gap. [historical.csv](historical.csv) transcribes [Ponti et al. Table 1](https://arxiv.org/pdf/1511.02855), including the flags on compromised ingresses. The comparison uses egress.
- [products.json](products.json) records observation IDs, mission products, SHA-256, camera, times and region diagnostics. Its exposure groups are calibration, discovery (2024 pn), later (2025 pn), chandra, mos, nustar, past and pastnu. [counts.npz](counts.npz) keys combine group and file key, e.g. `discovery_f000`. The first bin starts at `left` TDB seconds from BMJD 57114.66871. No source events means no array for that file. Each column is one second. Row 0 is good-time coverage in **milliseconds**. Rows 1–5 count source, hard source, source excluding the inner 12″ (1.5″ for ACIS), outer comparison ring and central half-radius. NuSTAR rows 6–7 count individual modules. The ring includes source wings. This is timing photometry with free levels, without background subtraction, throughput calibration or a time-dependent dead-time correction.
- [clocks.py](clocks.py) defines prediction, extraction windows, Poisson score and calibration. [tests.py](tests.py) profiles finite ramps, measures off-eclipse controls and forms difference maps. [models.py](models.py) compares clocks and computes physical scales. [verify.py](verify.py) prints their numerical checks. For each trial in the ledger require `accepted` before using `egress` (BMJD TDB) and additionally `ing_ok` before using `duration`. Rejected rows keep diagnostic estimates. `lag`, `core`, `annulus` (core excised), `hard`, `a`, `b`, `ramp` and `short` are seconds late against the same ephemeris. `ingress` uses the forecast minus 1,419 s. `bg` flags a passing outer ring. `short` restricts exposure to ±400 s. `width` spans the grid within four units of the maximum signed twice-log-likelihood gain. The diagnostic ramps use 2, 6, 12, 20, 30, 45 and 60 s rises with 12 level updates per trial.
- [images.npz](images.npz) contains one 57 × 57 before/after image pair per NuSTAR module and accepted cycle, keyed by cycle plus A or B. The matching `_time` gives exposure seconds. Images cover 40–260 s before and after egress in 5″ cells. [figure.py](figure.py) smooths the mean difference by a 7″ Gaussian for display. Centroids use unsmoothed images. Panel C shows cycles 9466 and 10870 with count errors √(N + 0.75), divided by exposure and fitted jump.

## Optional public archive replay

Allow ~5.5 GB of downloads and at least 10 GB of free space. These checks require network access to [HEASARC](https://heasarc.gsfc.nasa.gov/). They read and populate the ignored cache under `data/cache/ax1745/` and compare reconstructed products with the tracked references.

```sh
python -m pip install astropy==8.0.3 requests==2.34.2
python investigations/ax1745/obtain.py --roster
python investigations/ax1745/obtain.py --rebuild
```

[obtain.py](obtain.py) queries xmmmaster, chanmaster and numaster within 0.15° of (266.416°, −29.018°), retaining observation starts from MJD 59945 to before 61404 with public dates through 61403. The roster test is separate because archive metadata may change. The rebuild uses the fixed list, three named calibration observations and six targeted earlier pointings in `BRIDGE_PN` and `BRIDGE_NU`. It reads standard public event lists, including NuSTAR mode 01. Both module good-time files are checked before selecting events. The rebuild verifies all file hashes, the interval table, metadata and every count and exposure array. The NuSTAR images use timings from the reference count data, which the same run checks. A changed archive version requires inspection before replacing references.

Event times start in local TT. We interpolate the TDB and projected geocentre delay on a grid no coarser than 240 s. The [NuSTAR technical notes](https://heasarc.gsfc.nasa.gov/docs/nustar/nustar_faq.html) describe its channel scale and timing. Neither the orbit of the spacecraft nor precision clock corrections for pulsar timing are recovered from these summaries. Revisit the event files for subsecond work, alternative sky regions or spectral modeling.

Data credit goes to ESA XMM-Newton, NASA Chandra and NuSTAR, the mission teams and HEASARC. The ASCA and earlier XMM reference times are credited to Ponti et al. The historical calibration observations are a subset of that table and are counted only once.
