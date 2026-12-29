# Reproduce the Proxima source-path test

## Offline

From the repository root, use Python 3.12 with NumPy, pandas, SciPy, Astropy and Matplotlib installed. Tested versions are 2.5.5, 3.1.2, 1.18.1, 8.0.3 and 3.11.2 respectively. Keep Python assertions enabled.

```sh
cd investigations/proxima-lens
python verify.py
python figure.py
python verify.py --ledger > visits.csv
python verify.py --vlt > offsets.csv
```

The first two commands also run by path from the root. The two optional exports write 24 Hubble visit rows and the ten published relative positions with independent trajectory predictions. Keep the generated tables outside Git. Use the final PASS line, the reported values and [figure](lens.png) as checks. Font and rendering libraries can change PNG bytes. The verifier fails on a change to the distributed [measurement file](positions.npz) and checks numerical outputs independently of the hash.

* The ledger has one row per visit per background star, with median exposure midpoint (UTC MJD), frame counts, predicted lens distance and the far-fit flag. East and north are median image positions in mas on a gnomonic plane about ICRS 217.39278333°, −62.676364°. The unbent and expected shift columns use the far path and a 0.12 M☉ point lens. Saturated measurements are blank. The lens count repeats across the two stars. The close-visit ledger positions use the ordinary profile fit. Use the verifier’s halo table for the glare-subtracted test.
* Load `positions.npz` with `numpy.load(..., allow_pickle=False)`. The structured arrays keep Gaia IDs as strings. `manifest` gives 120 FLC hashes, `lib_sha256` hashes the profile and distortion libraries in that order. `centres` contains 11,469 long-frame candidate matches before quality selection. `short` retains the bright lens and eligible short-frame references. `plates.py` refits the plate transformations and `motion.py` fits the paths, controls, same-roll pairs and orientation alternative. Angles are mas, pixel locations start at zero, and `pe,pn` are dimensionless annual factors. `E,N` denote catalogue predictions before weak bending.
* `variants` contains alternate reductions at visit level. `halo` contains the count and median recovered offsets for real and transferred stars by encounter, template, visit and shift. The independent noise unit is a visit. `image,masked,locations` reproduce panel A from icpc04dmq. They are for display. `gaia` keeps transit summaries in barycentric JD (TCB), including scans failing the final used-CCD cut. `stars` keeps the three DR4 rows. `eso` gives SPHERE archive starts, program IDs and sequence identifiers.
* [sphere.py](sphere.py) transcribes Tables 3–5 and approximates uncertainties from Figure 6 of [Zurlo et al.](https://arxiv.org/pdf/1807.01318). To check the timing independently, filter the ten `OBJECT,CENTER` rows of 097.D-0516(B) with 20 or 40 integrations. Compute mean MJD + 320/86400 − 57112.15 and compare with 478.34. Only that epoch changes. Published offsets are rounded to 0.01 mas and the dates to 0.01 d. The module includes both a release-model-based fit and a direct fit.

## Rebuild from the archives

This step requires network access, requests, several GB of free disk space and the public archive services. Run from this directory in a clean checkout. [build.py](build.py) writes to the ignored `data/cache/lens/` under the repository root. It leaves the distributed measurement file untouched.

```sh
python build.py
python verify.py ../../data/cache/lens/positions.npz
```

1. [obtain.py](obtain.py) lists all 12 associations from HST programs 12985, 13466 and 13847 and the [Gaia Archive](https://gea.esac.esa.int/archive/) field query. It expands [MAST](https://mast.stsci.edu/) associations to individual FLC products. [scans.py](scans.py) gets epoch astrometry through Gaia DataLink with VALID_DATA=false, then applies the explicit CCD selection. [build.py](build.py) contains the exact ESO TAP query and STScI library URLs.
2. [reduce.py](reduce.py) refits 9×9 pixel patches on UVIS chip 2. A focus perturbation learned from other stars supplements the spatially interpolated library. The variations reset the star finder, profile, background and distortion treatment. [halo.py](halo.py) reruns the unsaturated transfers in real Proxima wings. The short-frame check uses a static library, 300-electron minimum, quality <0.35 and centroid proxy <0.12 pixel. This stage requires the pixels. The compact offline data cannot recreate a different pixel extraction.
3. Compare the manifest and library hashes first if a new reduction disagrees. Reprocessing and updated catalogue records can change a fresh download. The path argument runs the same numerical checks on the new file without requiring byte identity. In the VLT export the east and north columns are **source minus lens** in mas. Both JD columns use the printed epoch except that the test column substitutes the ESO July time. The external prediction has no fitted camera offsets. The first row is the Hubble datum shared with the published study. The distribution does not include raw SPHERE images or reproduce the original authors’ full reduction.

Observations from NASA/ESA Hubble via STScI/MAST, ESA Gaia and DPAC, and ESO Paranal through the [ESO Science Archive](https://archive.eso.org/). See [Gaia acknowledgements](https://www.cosmos.esa.int/web/gaia/credits) and [the research record](JOURNAL.md) for attribution and limitations.
