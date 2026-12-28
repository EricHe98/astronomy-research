# Reproduce the two nova measurements

From the repository root in a clean clone, use Linux Python 3.12 with NumPy 2.5.5, SciPy 1.18.1 and Matplotlib 3.11.2. The offline commands need no archive client, network, pandas, raw FITS or project cache.

```sh
git diff --check ddc79f0...HEAD
cd investigations/nova-shells
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
python3 verify.py
python3 verify.py --audit
python3 figure.py
git diff --check
```

The first command inside Python reruns the two forecasts, group and season checks, the two independent instrument tests and a byte comparison to the regenerated [crossing ledger](sizes.csv) after newline normalization. The audit adds the slow field-star trials, variable halos, two stationary layers, individual Hubble response stars and kernel changes. The figure reads the ledger and reduced arrays. Reproduction checks the measurements, not the historical order of inspection. See [the journal](JOURNAL.md) for that order.

## Evidence and conventions

- `packet.npz` contains no pickled objects. Prefixes `sgr` and `del` identify fields. Each `ids` array starts with the nova then the 32 comparison IDs as strings. The 32 rows of `stars` are RA, Dec, G, BP−RP, RUWE and separation in degrees. The comparison row index modulo eight selects training rows 0, 3, 4 and 7. Source samples come from the nearest 100 in each magnitude stratum ordered by color, or all if fewer.
- `nova` and `ref` rows correspond to their string `novatid` and `reftid` identifiers. Columns are defined in `scans.COL`, then the real and imaginary halves of the five complex Fourier coefficients. The nova has index −1. The approximate TCB MJD comes from the transit ID spacecraft clock, only for multi-day age tests. Hubble and ALMA observation dates are UTC. Epoch zero is MJD 57096 and 56518. Reference images use 57940.25 and 57679.40. The timing convention is negligible relative to a ~1 day eruption ambiguity.
- Ledger rejection codes are 0 usable, 1 invalid class or angle, 2 inconsistent packet, 3 partial shape, 4 fewer than three eligible strips, 5 CCD disagreement. Strip eligibility uses acquisition flag 64, gate 0, complete sample counts and the two rejection masks in `scans.transit`. Two-dimensional samples are summed across scan. `ring_mas` is the unconstrained best ring even for stellar scans and is meaningless there. `scale502` and `scale657` are independently fitted dilation factors. Low and high span both images and signed ±20 mas response changes. The fraction column describes the extended component in a shape model.
- The phase of each along-scan sample uses its calibrated position in mas. Constant background cancels. Take the median of unit profiles across strips and renormalize. Fit a point plus an extended profile by nonnegative least squares on real and imaginary components at each of 256 common shifts. The unit residual defines the mismatch. For the three-component rival enumerate every boundary face. The five harmonics and scale grid points are correlated. They are never independent observations.
- Keys `502` and `657` per field contain 41 × 41 WFC3 stamps of the target and eight comparison stars in the order given by `502xy` and `657xy` (zero-based x,y). WFC3 north is up, east left with lower origin. The projection uses 39.62 mas per pixel. For each scan the spatial frequency grid is divided by the projected response of field stars before dilating the template. The fixed sky models share the same fitted per-crossing light and position freedoms.
- `wave`, `strip`, `dq` are the 4700–5200 Å STIS spectral regions, flux and integer flags at 50.804 mas/pixel, in `spectra.IDS` order. Combine [O III] 4933–4981 and 4981–5033 Å after subtracting a continuum interpolated between 4740–4810 and 5080–5180 Å. Hβ uses 4835–4887 Å. Use standard-star light without continuum subtraction. Compare Fourier moduli at 1–3 cycles/arcsec in steps of 0.5 within ±600 mas. Transfer each standard separately. Inspect [STIS flags](https://hst-docs.stsci.edu/stisdhb/chapter-2-stis-data-structure/2-5-error-and-data-quality-array) by wavelength interpolation within a spatial row. No velocity conversion.
- `alma` is a signed 281 × 281 continuum cutout in Jy/beam, 5.6 mas/pixel. `beam` is FWHM major, minor in mas and position angle in degrees. Subtract the median at 420–730 mas, project at 1 mas spacing, divide by the elliptical restoring beam and propagate through the Gaia response. The ARI-L map differs from the imaging weights in Díaz et al.

## Optional public extraction

Install Astropy 8.0.3, pandas 3.1.2 and requests 2.34.2. From the same directory run `python3 archive.py`. This downloads public MAST, ESA and ALMA products into the ignored root `data/cache/` if absent and compares all reduced arrays with the packet. The raw re-extraction includes sample selection, strip cuts, WCS lookup and stellar reference selection. It depends on remote services and canonical archive versions. Only use `python3 archive.py --write` and `python3 verify.py --audit --write` to intentionally rebuild the packet and ledger.

- [ESA Gaia Archive](https://gea.esac.esa.int/archive/) DR4, ESA and DPAC. The exact ADQL, two sky positions and DR4 identifiers are in `archive.py`. DataLink requests EPOCH_IMAGE with VALID_DATA=false so all exclusions are explicit. The cache groups at most four IDs per query. String IDs and reduced arrays bind the results to the recorded crossings.
- [MAST](https://mast.stsci.edu/) HST GO 14787 WFC3/UVIS F502N and F657N visit mosaics 01 and 02, STIS G430L visit 03. Calibration program 14861 provides GD71 and GD153 at the E1 and central detector positions. Products use `mast:HST/product/` followed by the exact names in `archive.wfc3` and `spectra.IDS` with the STIS suffix `_sx2.fits`. Credit NASA/ESA Hubble Space Telescope, STScI and the observing teams.
- This study uses ALMA data ADS/JAO.ALMA#2016.1.00682.S. [ARI-L, Massardi et al. 2021](https://almascience.eso.org/alma-data/aril), Band 6 at 223798 MHz, four spectral windows combined. The member identifier and [DataLink](https://almascience.eso.org/datalink/sync?ID=uid://A001/X87a/X53c) locate the primary-beam-corrected continuum product specified in `radio.py`. Retain the [ALMA partnership acknowledgement](https://almascience.eso.org/alma-data/publication-acknowledgement) in any publication.
