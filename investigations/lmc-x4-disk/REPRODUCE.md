# Replay LMC X-4

## Offline

From the repository root in a clean checkout with Python 3.12, NumPy, SciPy, pandas and Matplotlib installed, run

```sh
cd investigations/lmc-x4-disk
python verify.py
python figure.py
```

Reference environment on Windows used NumPy 2.5.5, SciPy 1.18.1, pandas 3.1.2 and Matplotlib 3.11.2. No archive login, network, raw FITS or cache is needed. Keep Python assertions enabled. The last line reports a pass **only if the shape passes and all three failed timing and weak-component decisions reproduce**. The second command rebuilds [shadow.png](shadow.png). For the full design and numerical predictions see [JOURNAL.md](JOURNAL.md).

* [early.csv](early.csv) and [reserve.csv](reserve.csv) give sectors, first physical column and row, WCS coordinates and local sky derivatives, cadence counts and SHA-256 over little-endian time, quality and flux arrays with normalized NaNs. Their paired NPZ files contain sector s, time dt in microdays since BJD TDB 2458000.5, median-subtracted flux in 0.001 electron/s, and six field components in 0.0001 normalized units. Flux columns are 0.65, 0.37 and 1.05 pixel Gaussian widths then twelve apertures on a four-pixel detector ring. The two off-detector sectors remain in the files. See `side.onsky`.
* The two maps files store signed 13 × 13 amplitude images in electron/s from simultaneous per-pixel regressions. In order, minus the ordinary double cosine, plus upper first, minus upper second and minus lower second. The figure takes the median after bilinear registration. [field.csv](field.csv) is the Gaia DR3 G < 18.5 field within 65″. The four maps are not independent data.
* `bat.npz` contains Her X-1 and LMC X-4 daily series and LMC X-4 orbital samples. Columns are microdays since MJD 58000, rate and uncertainty in 10⁻⁸ count cm⁻² s⁻¹. Daily times are archive MJD. Orbital times are mid-exposure TT. The difference from a full barycentric correction is below 0.0002 slow cycle. We ignore it. Optical time in `clock.py` is BJD TDB minus 2400000.5.
* `gaia.csv.gz` stores one record per crossing with source and transit IDs, AF count and median flux, a flag-zero variant and target BP/RP flux and time where present. Read IDs as strings. CCD epochs from Gaia DR4 are days since JD 2455197.5 TCB, converted to TDB. We keep positive finite returned AF readings, equally weight the visits and normalize to their mean. `ground.csv.gz` retains BJD TDB, camera, band, quality, flux and error in mJy, including rejected flags. Use only quality zero, finite times and fluxes and finite positive errors, retaining nondetections. Average by camera and integer BJD, fit intercepts by camera and July–June season.
* `clock.py` and `wavefit.py` implement the phase references, sector regression and fixed forecasts. `calibrate.py` and `tests_clock.py` generate the empirical controls and both timing nulls. `localize.py` fits a Gaussian plus background. `side.py` checks the competing heuristics. `optical.py` and `ground.py` implement the independent signed tests. Both project the other terms out of data and template, then flip signs of whole groups of score contributions. `verify.transfer` refits nuisance terms on every deletion.
* Figure A–B add back the same sector-specific ordinary orbit in all three series, then average on the observed sampling in 32 phase bins. C multiplies the mean of the two optical readings by 30.34 d. The error is the larger deletion scatter with a 0.020-cycle floor. The Swift error combines cycle deletion and the development scatter of the mean offset in quadrature. Smooth predictions are fixed references. The timing decision uses both readings separately with equal weight.

## Optional rebuild from public archives

Use a separate clone. These commands rewrite the compact inputs. Install Astropy and requests as well (8.0.3 and 2.34.2 here). From the same investigation directory run

```sh
python obtain.py 1 2 3 4
python pixels.py early
python pixels.py reserve
python -c "from pixels import bat, field, images, GROUPS; bat(); field(); images(GROUPS[0]+GROUPS[1],'early'); images(GROUPS[2]+GROUPS[3],'reserve')"
python resolved.py
python -c "from obtain import saveground, neighbor_checks; saveground(); neighbor_checks()"
python verify.py
python figure.py
```

The archive scripts write raw products to the ignored repository path `data/cache/lmc-x4-disk/`. The original sequence separated early and reserved TESS sectors and obtained the two external series later. For review, compare the science digests to Git before accepting any changes. TESSCut FITS metadata, principal-component signs and compressed container bytes can vary. Gaia and the monitoring archives can revise or add measurements. The analyses use the compact snapshot of 30 December 2026 UTC.

The TESS reduction uses the nominal time at exposure center. Reject nonzero quality and nonfinite stamps, subtract the median of faint outer pixels beyond 3.5 pixels, reject extreme backgrounds at 12 robust deviations, and require at least half of the nominal exposures in a half-hour bin. Retain bins with median outer excursion below eight and central excursion below ten robust deviations. A robust deviation is 1.4826 times median absolute deviation, with an outer-pixel floor of one electron/s. Compute field components on the outer data clipped to ±8. The tests are about persistent variations. Fast flares can be attenuated or clipped.

Swift good points have zero DATA_FLAG and finite rates with positive errors. SHA-256 at retrieval for Her daily, LMC daily and LMC orbital respectively

```text
0e2c6ae71f639f25fb92458389476eb022682f1c13e080e6e66b94600f13a1bb
4a8d279c9dc43f50680ffdce9a4348c925779d61f0875fd41a3f15eed2fbaae9
bac8a666321777e04f3109c10af37cf2185c716ef858c289421593dfa94db5c6
```

Gaia selection is the literal ADQL in [resolved.py](resolved.py). The target plus 28 controls with epoch photometry came from the nearest 100 rows satisfying that selection. ASAS-SN V3 star 92868135 returned 9,280 rows, SHA-256 `c34e88042a8bcb24539861e3f3eb0d0681d12dda92832e011265314ce84f2f14`. The live update layer was unavailable. Use the published release alone for comparison. The four additional ground-neighbor checks, per-CCD flag audit, raw-pixel reduction and source-catalog queries require archive access.

## Credit

NASA TESS data were obtained from [MAST TESSCut](https://mast.stsci.edu/tesscut/). Funding for TESS is provided by the NASA Explorer Program. Swift/BAT transient monitor results provided by the [Swift/BAT team](https://swift.gsfc.nasa.gov/results/transients/) ([Krimm et al. 2013](https://arxiv.org/abs/1309.0755)). This work used [ESA Gaia](https://www.esa.int/Science_Exploration/Space_Science/Gaia) observations processed by DPAC, funded by national institutions participating in the Gaia Multilateral Agreement, and CDS SIMBAD and VizieR and the AAVSO International Variable Star Index.

[ASAS-SN Sky Patrol V3](https://asassn-v3.ifa.hawaii.edu/docs/citation.html), Shappee et al. in preparation, [Kochanek et al. 2017](https://doi.org/10.1088/1538-3873/aa80d9), [Shappee et al. 2014](https://doi.org/10.1088/0004-637X/788/1/48), release `85548276addd484b`, serve ID `59a069d24cd114b7`. ASAS-SN is supported by the Gordon and Betty Moore Foundation (GBMF5490, GBMF10501), Alfred P. Sloan Foundation (G-2021-14192, G-2026-79678) and NSF (AST-2407205).
