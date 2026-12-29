# Reproduce the Beta Pictoris measurement

From `investigations/betapic-iron/` in a clean clone, use Python 3.12 with NumPy 2.5.5 and SciPy 1.18.1. The plot needs Matplotlib 3.11.2. No network, archive cache, Astropy or pandas required here.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python3 verify.py
python3 verify.py --audit
python3 figure.py
git diff --check
```

The first command after setup checks the full array digest, IDs and stage counts, then repeats the primary fit, both ground-line contrasts and uncertainty checks. The audit also runs the pre-endpoint benchmark, real-spectrum injections, width and sampling controls, independent instruments, later-year diagnostic, the full 27-exposure April 2025 night deletion, equal-area Gaussian width test, calcium cuts and column fits. The final screen rows give the reference and extrema across 81 variants. Read the columns as early and late ground-state column (10¹² cm⁻²), required late width (km/s), thermal ceiling (K), relative covering, strong-line warm minimum and three weak-line predictions (mÅ, in README order). The figure is regenerated from the same data. Do not disable Python assertions.

## Inputs

* `roster.csv.gz` freezes all 9,751 Phase 3 dispositions, including 224 UVES products outside the coverage cut. `t_min` is MJD UTC and `t_exptime` is seconds. The night key is floor(MJD − 0.5). Seasons use floor(decimal year − 0.5). The file preserves the original `skip` assignments. `measure.rows()` marks 72 of those as `pair` in the replay, spaced by rounded indices on the six overlapping nights.
* `profiles.npz` holds the 1,287 selected products in roster order after that change. Match on `dp_id`. The float32 `flux` array is product × line × velocity. Line order is in `measure.LINES` (air Å). The last dimension runs −85 to +85 km/s in 1 km/s steps relative to +20.2 km/s barycentric, linearly interpolated and divided by the median within each cutout. Two UVES products have missing or zero continuum windows redward of 3859 Å. Missing values remain NaN. Both ground lines are complete. The primary analysis uses only the 968 HARPS `cal`, `bridge` and `late` rows. See `checks.status()` for all twelve UVES pointing dispositions.
* `frame` is the input wavelength frame. `berv` is km/s, applied only for topocentric UVES. `res` is nominal resolving power, `pipeline` the ESO PROCSOFT string and `ncomb` the input count per product. These are 5,040 constituent spectra, often short integrations coadded by ESO. Each `sha` hashes the original wavelength bytes followed by flux and, when supplied, UVES reduced-quality bytes over [3790, 4235) Å or the covered subset. This excludes FITS packaging. No telescope images or full spectra are tracked.

## Archive reconstruction

Optional. Add requests 2.34.2, pandas 3.1.2 and Astropy 8.0.3. Start with an empty `../../data/cache/` in a separate checkout. Allow several GB of network traffic. Access [ESO's public science archive](https://archive.eso.org/scienceportal/home) by the immutable product identifiers. Credit the ESO La Silla Paranal Observatory and the original observing programs recorded in the FITS headers. The product links use `https://dataportal.eso.org/dataPortal/file/` followed by the complete identifier.

```sh
python3 obtain.py cal
python3 measure.py cal
python3 obtain.py bridge
python3 measure.py cal bridge
python3 obtain.py check
python3 obtain.py late
python3 obtain.py pair
python3 measure.py cal bridge late check pair
```

The intermediate commands reproduce the access boundaries, not a claim of fresh blindness. All archive arrays stay local. Restart the same download command after a service failure. It skips completed cache entries. The final command checks the regenerated arrays against the tracked file, including exact input-region digests. A 3 × 10⁻⁶ absolute tolerance on BERV and interpolated flux accommodates numerical differences. UVES uses the exposure midpoint, ESO site coordinates, fixed target coordinates and bundled Earth-orientation data. [ESO UVES release notes](https://www.eso.org/sci/observing/phase3/data_releases/IDP_UVES_ECH_release_description_v1.3.pdf) describe the topocentric wavelength scale.

For a separate metadata check run `python3 roster.py`. It compares cached or live ESO ObsCore queries with the dated manifest without overwriting it. The live check is expected to fail if the archive changes. Published IDs suffice for the extraction. A later attempt to extend the search to additional raw instrument configurations timed out. No completeness claim extends beyond the stated collections.
