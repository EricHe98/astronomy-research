# Reproduce the eclipse and velocity tests

## Offline, from a clean clone

From the repository root, with 64-bit Python 3.12 and the packages below already installed, run

```sh
cd investigations/eclipses-ending
python verify.py
python figure.py
```

No catalogue access, Git LFS, archive cache, API key or notebook required. Run with assertions enabled. The verifier prints all 132 event dispositions and the failed raw Gaia control comparison. The last line starts with `PASS` when the measurements and the failure both reproduce. The figure is written beside the script. Use `python verify.py --blind` for the slower search of all four Kepler light curves. The default verifies the stored peaks, rebuilds the calendar correction from Kepler samples and fits the TESS and spectroscopic data. It does not integrate the orbits again.

Tested with Python 3.12.14 on Windows. For a matching numerical environment, install once while online

```sh
python -m pip install numpy==2.5.5 scipy==1.18.1 astropy==8.0.3 pandas==3.1.2 matplotlib==3.11.2 requests==2.34.2
```

Use one BLAS thread for repeatable speed (`OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`). Fonts, math libraries and rendering versions may affect raster output. On a first run Matplotlib may build its own font cache.

## Inspect the numbers

[The evidence packet](evidence.npz) is a compressed collection of NumPy arrays. It contains derived measurements, selected time windows, masks, orbital predictions, comparison spectra normalized to their continua and metadata. Open with `allow_pickle=False`. For example, from the analysis directory

```python
import numpy as np
from verify import events
from compare import fixed_tests, output
from spectra import pairs, unpack, speedtest

with np.load("evidence.npz", allow_pickle=False) as data:
    records, _ = events(data)
    base, multiplier, fitted = fixed_tests(records)
    output(fitted)
    p = pairs(unpack(data, 5731312))
    q, score, regions, deletions = speedtest(data["star5731312"], data["vis_velocity"], p)
    print(q[score.argmax()], regions)
```

| Key | Contents |
|---|---|
| `mast`, `footprint` | 105 product keys and SHA-256 of canonical little-endian float64 science columns with normalized NaNs, see [obtain.py](obtain.py). KIC, TESS sector, usable cadence count, time bounds and detector position. Zero rows mark lost sectors. |
| `k<KIC>`, `bls<KIC>`, `coef<KIC>` | Kepler time and median-filtered fractional flux. Top five period, epoch, duration, depth and relative power rows. Calendar slope in hours/year and intercept in hours. |
| `orb<KIC>`, `revised` | BJD TDB − 2400000, eclipse type (0 primary), separation / summed radii, uniform-disc depth in ppt and contact duration in hours. For 5731312 also distance, sky speed and cosine of tilt in inner-axis and day units. Revised uses q = 0.758 only. |
| `events`, `e<i>`, `pix<i>` | KIC, sector, type, corrected centre, predicted depth and duration, exposure interval in hours, coverage, impact, target x/y. Zero-based row i points to relative hours and aperture ppt at 1.5, 1, 2 pixels. Background-corrected 11×11 samples only for the 25 target primaries. |
| `blank<S>`, `full<S>` | Real blank-window hours, flux in ppt, window index and cadence in hours for injected tests. 6964043 time and nominal count rate for displaced-phase checks. |
| `a<KIC>`, `benchmark`, `c<GaiaID>` | One row per Gaia transit. TDB date, cosine and sine of scan angle, parallax factor, median along-scan displacement and error in mas. Targets and benchmark also store AGIS median/error, AF counts, blend flag, G and colour factor. `controls` and Gaia table names contain CSV text. |
| `rv<KIC>`, `vel<KIC>`, `xy<KIC>` | Gaia TDB time, velocity and error in km/s, validity, outlier and SB2 status. Predicted primary inner and outer velocities. Relative inner and outer sky vectors at the position epochs. |
| `ground` | ZTF object ID, BJD TDB − 2400000, mag, mag error, MJD UTC. All IDs below 2⁵³. |
| `star5731312`, `visit_id`, `vis_velocity` | APOGEE visit TDB date, barycentric VHelio and e_RV, constant inclusion flag, SFlag, FlRV, number of components, original JD, VREL and barycentric correction. Visit identifiers and predicted velocities separately. Other `star` keys hold benchmark JD−2400000, barycentric RV and correction. |
| `flux<KIC>_<j>`, `mask<KIC>_<j>`, `arms<KIC>`, `hash<KIC>` | Continuum-normalized, clipped line depressions and validity masks per retained spectral region, number of regions and SDSS file hash. `ccf` gives pipeline correlations interpolated to the relative grid. `relaxed` gives the alternative mask pair profiles. |

## Optional rebuild from source products

Use a writable clone with network access. From the same directory run

```sh
python obtain.py early
python obtain.py middle
python obtain.py last
python bundle.py
```

The first three steps request 72 [Kepler](https://archive.stsci.edu/missions-and-data/kepler) long-cadence files (five expected absences) and 38 [TESSCut](https://mast.stsci.edu/tesscut/) cutouts. [bundle.py](bundle.py) then requests the DR4 Gaia archive, ZTF DR24, [VizieR DR17 visits](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=III/286/allvis) and [SDSS DR17](https://www.sdss4.org/dr17/irspec/spectra/) products as needed. Raw products stay under the ignored repository directory `data/cache/quartet`. No uploads or paid services. Fresh Gaia requests in particular can be slow. This is a replay of the completed analysis. Running all steps opens every time window.

The rebuild includes all four period searches, integration with DOP853, comparison-star queries, sky and velocity projections, pixel extraction, all three spectral reductions and comparison with the committed arrays. It stops on missing sources, altered archive digests or numeric mismatches. `python bundle.py --write` is only for deliberately regenerating the packet after reviewing an archive change. Compare before replacing anything.

**Conventions.** Kepler and TESS use the FITS TDB times and BJD reference. Use the inter-cadence interval as the effective top-hat, ignoring subread dead time. We retain the supplied TESSCut time correction and allow a fitted centre. This is a width test, not second-level timing. Gaia AF time includes the supplied barycentric correction before TCB to TDB conversion. Gaia RVS epochs use the catalogue TCB day origin. APOGEE visit JD is treated as UTC at Apache Point and converted with Astropy's built-in solar-system ephemeris. The VizieR date is rounded to 0.001 day. Use VHelio directly for velocities. The correlation grid spacing is c ln(10) × 6 × 10⁻⁶ per pixel for the apStar spectra. The 5 km/s velocity allowance dominates the effect of the rounded date. For technical details see [the analysis record](JOURNAL.md).
