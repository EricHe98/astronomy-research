# Reproduce the two eclipse-clock tests

Run from `investigations/eclipse-tertiaries/`. Only the optional archive step writes a cache. The offline path reads [scans.json.gz](scans.json.gz), performs the fits and checks the reported values. It never imports the download module.

```sh
# In a prepared Python 3.12 environment
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 verify.py
python3 verify.py --figure /tmp/eclipses.png
```

Tested with NumPy 2.5.5 and SciPy 1.18.1. Plotting adds Matplotlib 3.11.2. The final command passed in a clean Linux clone without either cache. The Windows and Linux renders differed by at most one 8-bit level in four of 4.4 million pixels in the initial comparison. Verify the numerical results rather than requiring identical PNG encoders.

## Rebuild the evidence from public observations

Also install pandas 3.1.2, requests 2.34.2 and Astropy 8.0.3. In a disposable clone with network access, run `python3 obtain.py` then the two commands above. This overwrites the compact evidence in that clone. Downloads are reused under `../../data/cache/tertiaries`. Use an empty cache for a full retrieval. Gaia and MAST may time out. Do not interpret a failed request as an empty result. Raw response hashes can change with archive packaging. The TESS digests cover the science arrays.

| Evidence keys | Units, selections and sources |
|---|---|
| `gaia`, `controls` | [Gaia DR4 DataLink](https://gea.esac.esa.int/archive/), epoch astrometry and target photometry joined by transit ID. Each entry is a string ID and time-ordered visit rows. Columns are barycentric TCB JD−2400000, scan angle east of north in degrees, parallax factor, median along-scan position and error in mas, accepted CCD count, broader position/error/count, blend or multipeak flag, G electrons/s, BP−RP, median gate. Zero flux or color marks missing input here. |
| `prior`, `times` | [Xiao et al. archive](https://doi.org/10.5281/zenodo.17986248), 1,024 rows per target sampled without replacement from posterior 006 with seed 42025. Columns P days, e, ω, mean anomaly at J2017.5, i, Ω (angles in radians), K km/s, parallax mas, inner mass in solar units and quadratic timing coefficients in seconds with years as input. Time rows are JD−2400000, O−C and error in days. Only CY Ari timings enter new fits. |
| `tess` | [TESS-SPOC](https://archive.stsci.edu/hlsp/tess-spoc) TIC 247003050. Each sector includes quality-zero positive finite paired count, cadence in seconds, SHA-256 of little-endian float64 arrays TIME+57000, SAP, PDCSAP and QUALITY before filtering, plus three arrays of block measurements and a recentering check. Each row is mean BJD TDB−2400000, primary SAP/PDC then secondary SAP/PDC offsets in seconds before the 69 s adjustment. |
| `supplementary` | Main and supplementary NSS excerpts, plus two reductions with corrected flags. Accept AF flags 0/8192, also 9024/9040 at AF1 and 832 at AF2–9 for gate 4 only. Exclude blended transits. Repeat with five samples before and after three scaled median absolute deviations of clipping. Gaia’s unpublished flags prevent an exact reconstruction. |
| `aux`, `raw_sha256` | Gaia orbit summaries and field, median epoch G zero point, [MAST GALEX](https://mast.stsci.edu/) cone, [IRSA dust](https://irsa.ipac.caltech.edu/applications/DUST/) central map values, [Montréal model](https://www.astro.umontreal.ca/~bergeron/CoolingModels/) temperature, G3 and NUV at ≥10 kK by mass and atmosphere. Selected raw input hashes identify this retrieval. |

The verifier repeats the retrospective joint mass and light test on both corrected scan selections. Each row lists added χ², fitted inner mass, outer mass and third-light fraction. Each three-row block compares the UV ceiling, a mean dwarf and a dwarf with 0.3 mag extinction. The first block fixes the pair’s mass and the second rescales it. `astrometry.physical_profiles` includes the tabulated dwarf mass and absolute G columns. `aux.wd_extra` extends the original six plotted cooling curves with ten additional tracks for this sensitivity check.

## Choices that affect replay

- [obtain.py](obtain.py) gives exact queries. Each comparison pool requires epoch astrometry and finite color. Use the 16 nearest in squared magnitude/color distance with scales 0.35/0.50 mag, no orbit cut. CY Ari uses G 11.4–12.2 within 1.25°, V Pup 3.9–5.05 within 30°. The positions use at least three finite positive-error astrometric-field CCDs accepted by AGIS. Exclude Sky Mapper. A repeat admits all finite AF positions. Use 1.2533 times the larger of scaled median absolute deviation and median formal error divided by √N, then add 0.045 mas for CY Ari and the benchmarks or 0.25 mas for bright V Pup and its controls in quadrature.
- [geometry.py](geometry.py) and [astrometry.py](astrometry.py) use the five-parameter plate at JD 2457936.875 and Kepler's equation. The two rows of the orbital projection multiply cos E − e and √(1−e²) sin E. Singular values yield the apparent scale and inclination. The verifier checks the signed round trip. Every forecast refits only early plate terms. Later gains are weighted residual sums under the no-orbit model minus the corresponding forecast sums. Held-out semesters elsewhere are 182.625 d bins anchored to JD 2457902.5.
- [clocks.py](clocks.py) uses HJD 2458124.03145 + 0.380167 E. The three variants are ±0.15 cycles, ±0.11 and ±0.15 with tilt, each averaged over nine subexposures. The sector error combines 50 s, 5 s for the approximate time conversion, half the primary–secondary difference and maximum variant shift in quadrature. Xiao's CY Ari quadratic runs from the first timing. The timing-only fit uses capped yearly weights, not a complete covariance likelihood. See the [journal](JOURNAL.md) for post-hoc choices, tests that failed and calibration limits.
- This release replays from reduced visits and block estimates. Reaggregating CCDs, refitting individual light curves, auditing source matches and checking model-table revisions require archive access. Gaia data are from ESA/Gaia/DPAC. TESS-SPOC is produced by NASA Ames and distributed by MAST, which also hosts GALEX. The spectral grids are by Bergeron and collaborators. Use the linked publications for original credit and terms.
