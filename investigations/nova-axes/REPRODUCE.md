# Reproduce RS Ophiuchi

## Offline, including in a fresh clone

Run from this directory. Only NumPy and SciPy are needed for the numerical replay, plus Matplotlib for the figure. The replay reads local derived measurements. No credentials, network, archive cache, Astropy, pandas or PDF tools are needed.

```sh
cd investigations/nova-axes
python3 verify.py
python3 verify.py --details --table /tmp/rs-velocities.csv --figure /tmp/rs-nova.png
diff --strip-trailing-cr velocities.csv /tmp/rs-velocities.csv
```

The first command after changing directory checks the packet digest, benchmarks, forecasts, absorption and emission velocities, paired contrasts, control injections, uncertainty bounds and sky measurements. The second prints variants and shuffles. Expect the PASS line with 35 matched VLT nights and 42 ARAS spectra. Rendering can differ across fonts and Matplotlib versions. The numerical replay and detailed export passed on Linux in a cache-free Python 3.12.14 clone. The table was byte-identical and all decoded PNG pixels matched the Windows render. The encoded PNG hashes differed. Windows analysis used NumPy 2.5.5, SciPy 1.18.1 and Matplotlib 3.11.2. Limit BLAS to one thread for the small matrix fits.

[velocities.csv](velocities.csv) is an export, never an input. Velocities are km/s. `UVES_full` and `UVES_paired` overlap. Their red columns are **relative** to a template. Each series and wavelength region has its own arbitrary offset. Hα and troughs use approximate laboratory zero points. The four historical-window columns hold velocities per date, not fitted amplitudes. The two mask columns remove all Mg b regions. ARAS values retain observer offsets. Date is JD−2400000 in each source's convention. The 453.6-day phase is relative to 45043.54.

## What is replayed

[evidence.npz](evidence.npz) stores numeric arrays plus a JSON string. Read with `np.load(..., allow_pickle=False)`. The following prints an example row.

```python
import json, numpy as np
with np.load("evidence.npz", allow_pickle=False) as a:
    meta = json.loads(a["metadata"].item())
    print(meta["uv"][0], meta["aras"][0], a["ARAS"][0])
```

| Keys | Meaning |
|---|---|
| `metadata` | UVES product ID, SHA-256, BJD(TDB)−2400000, barycentric correction, longer-setting bit and S/N. ARAS filename, SHA-256, JD−2400000, observer, site, reported resolving power and velocity header. Also image hashes, Gaia IDs, control order and archive file hashes. |
| `uv`, `peaks`, `nlines`, `alpha`, `legacy` | 73 × 14 windows × (relative velocity, correlation, seed velocity), deep/shallow mean absorption profiles, line counts, local continuum-subtracted Hα profiles and the disfavored zero-fill trial. Missing short-wavelength regions are NaN. `uves.SEG` gives the order. |
| `bands`, `mag`, `cores` | The 39 short-setting rows in manifest order. Two giant templates in `tracers.REFS` order. `bands` contains shift, correlation and the same pair for a shifted control. Rows cover 5190 and 5200 at Fe mask radii 2.5, 0 and 4 Å each, then three red regions. `mag` retains all 15 exploratory masks from `tracers.mag`. `cores` gives sideband-normalized samples at `REST` wavelengths on `VV` in km/s. |
| `ARAS`, `header`, `blur`, `injectA`, `injectB` | Five columns of measured red, 5184, 6439, red−5184 and 6439−5184 velocities. `blur` refers to the 39 matched UVES exposures. `individual` holds six red velocity/correlation pairs. `local` gives the two nearby blue fits. `air` gives Earth correction, telluric lag and correlation. |
| `DK94`, `FJHS00`, `CASLEO`, `wings` | Date and median velocity per date from Brandi et al. Table 1. Five CASLEO rows contain only wings. |
| `RS`, `T`, `V` | Gaia transit date, then RS Oph velocity, formal local error, peak score, scale, cross-fitted self, blue, red and line-inclusive velocities. T CrB has cross-fitted and catalogue velocities. V3890 has the four correlation outputs. |
| `scan*`, `field0–23`, `nss` | Sorted Gaia transit summaries from `reduce_scan` and the DR4 orbit comparison. Columns are time, position angle, parallax factor, along-scan median, error and accepted count, analogous values for all finite CCDs, blend flag, G flux, BP−RP, gate, field of view, color factor, RP flux. Zero denotes missing photometry. |
| `stamps`, `cd`, `xray` | 43-pixel Hubble cutouts plus local WCS, and two-band Chandra count maps. `obtain.HST` and `CHANDRA` give order. |

## Archive rebuild

The online path repeats the measurements from external files. It additionally used Astropy 8.0.3, requests 2.34.2, pandas 3.1.2 and pypdf 6.21.4. The latter version matters for the text layout of the historical table. Allow several GB under the ignored `data/cache/axes` at repository root. Do not commit that directory.

```sh
python3 obtain.py /tmp/rs-fresh.npz
python3 verify.py --compare /tmp/rs-fresh.npz
```

Use a new output name. The comparison checks array values and order, identities, image and spectrum hashes and lists changed transport hashes separately. A changed live sample can fail a count assertion. Check the stored manifest before accepting any update. To rebuild the exact sample if the ARAS page grows, select its 42 recorded filenames and their original metadata. The offline test starts **after** raw extraction. It cannot verify wavelength solutions, re-extract spectra, or recover saturated pixels.

### Acquisition and estimators

- [ESO Science Archive](https://archive.eso.org/) ObsCore box RA 267.550–267.560°, Dec −6.713 to −6.703°, UVES, 54000 < MJD < 59000, upper wavelength above 550 nm. Programs 089.D-0198(A), 091.D-0165(A), 093.D-0554(A). Both red settings included. Additional UVES epochs around the 2021 eruption were outside the quiescent design. Use extracted counts, positive errors, finite positive flux and zero quality flags where supplied. Two products lack the quality column. Barycentric correction at mid-exposure from Paranal with Astropy, no live IERS download. Log wavelength spacing 1 km/s. Suppress emission by clipping to 0.35–1.15 times the local median, divide by a Gaussian-smoothed continuum (σ 70 km/s), clip fractional deviations to −0.45 to +0.07. Correlate within ±75 km/s, update the co-moving median template twice, align to the high-S/N seed and require correlation ≥0.3 for the final segment median. Night groups use integer JD. Hydrogen and individual trough tests use separate unclipped profiles. Double-Gaussian Hα wings use 6562.80 Å in air, continuum from ±17–23 Å relative to −39 km/s.
- The narrow comparisons use independent UVES templates of Aldebaran and Arcturus. Use the same unmasked observed samples at each lag, normalized correlations, and parabolic peak interpolation. The mask is excluded from the score. Each core uses a 4 km/s Gaussian smoothing scale (σ), 2 km/s sampling and the deepest point in the fixed search interval. The ARAS search and attribution are in [the report](README.md#acknowledgements) and [the freeze](JOURNAL.md). Each red estimate uses 6000–6250, 6330–6500 or 6600–6790 Å at the listed resolving power. Earth’s heliocentric velocity at mid-JD minus the lag of a 6276–6311 Å terrestrial template sets the primary scale. Header alternative subtracts BSS_VHEL instead. Geocentric corrections omit sub-km/s site rotation, common to both features. Synthetic controls use the real dates, sampling, resolving powers and noise estimates from first differences. No raw ARAS spectra redistributed.
- [Gaia archive](https://gea.esac.esa.int/archive/) DR4 DataLink includes invalid data explicitly. Barycentric RVS spectra use 846–870 nm, 0.025 nm per sample, with the Ca triplet, hydrogen and diffuse-band masks in `lines.window`. Subtract the template continuum, scan −180 to +100 km/s and retain a free line scale. Group adjacent transits within seven days. The free RV and sky searches use 2,200 and 2,600 equally spaced frequencies from 0.001 to 0.010 cycles/day. Time from Gaia's JD 2455197.5 TCB convention. Legacy published dates and ARAS dates use their tabulated scales. Minute-scale differences are negligible for this orbit.
- Fit sky position, motion and parallax with each orbit. Omit Sky Mapper, require three accepted astrometric CCDs per transit and combine a median error proxy with a 0.045 mas floor. Use half-year deletions and the fitted covariance separately. Vary phase by 0.01 cycle for propagation. The 24 comparisons are closest by squared G and BP−RP differences scaled by 0.35 and 0.5 mag within 3°, 9.7–11 mag. The injected orbit has i = 70°, node 180°. The radio speed check draws 50,000 joint realizations per covariance from the linearized model, with explicit alternative speed errors.
- NASA/ESA HST program [11004](https://archive.stsci.edu/proposal_search.php?mission=hst&id=11004) ACS/HRC drizzled images, and [Chandra via HEASARC](https://heasarc.gsfc.nasa.gov/FTP/chandra/data/byobsid/) 7457, 9952, 12403, 12404. Measure half the argument of Σ weight × exp(2i PA), east of north. HST weights are positive residual brightness at 0.09–0.25″ with alternate radii, ±0.01″ centering and 0–100% subtraction of a core-normalized PSF. For X-rays use 0.5–1.8 and 2–7 keV, 0.8–2.5″ in 2007/09 and 1–4″ in 2011. No PSF deconvolution. Credit ESA/Gaia/DPAC, ESO, STScI/MAST and the Chandra X-ray Center.
