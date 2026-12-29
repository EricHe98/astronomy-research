# Reproduce the KH 15D spectra

## Offline in a clean checkout

Run from the repository root with Python 3.12 and NumPy + SciPy installed. Only the plot needs Matplotlib. Reference versions are 3.12.14, 2.5.5, 1.18.1 and 3.11.2 respectively. Use normal Python with assertions enabled. No cached archive, credentials, network, FITS reader or sibling investigation is needed.

```sh
cd investigations/kh15d
python3 verify.py
python3 verify.py --details --table /tmp/kh15d.csv --figure /tmp/kh15d.png
```

The default output also includes `mirror_symmetry` (width differences, velocity centers and mass-ratio sensitivity) and `observable_windows` (UTC dates and the three-clock planning grid). The grid uses JD UTC directly as a planning approximation. A few minutes of heliocentric and time-standard correction matter for an actual observed-minus-predicted test.

On Windows substitute writable output paths. A single BLAS thread is sufficient. The default reads and hashes both evidence files, checks dimensions and signs, refits the profiles, tests the independent exposures and historical-window exclusion, reconstructs the three orbital predictions, checks the scattering counterexample and lithium rival, and repeats the trough controls and injections. The second command also prints the sensitivity runs, exports every eclipse fit including March 10 and renders the figure from the same arrays. The synthetic and archival regression checks live in [verify.py](verify.py). No reference files are updated.

## From public spectra

This longer path also needs requests, Astropy and pandas (tested with 2.34.2, 8.0.3 and 3.1.2). Run in the same directory.

```sh
python3 archive.py
python3 profiles.py
python3 verify.py --details
```

[archive.py](archive.py) reconstructs the ignored repository cache `data/cache/kh15d/` (about 288 MB). [observations.json.gz](observations.json.gz) contains 129 public file records with URLs and SHA-256 fingerprints. Groups are 14 UVES red products, 3 FEROS, 21 GIRAFFE targets and 21 simultaneous comparisons, 3 centered GIRAFFE, 18 original and 5 later Keck/HIRES files including standards, 38 wavelength products, 3 PHOENIX inputs and 3 Gaia DR4 data products. Retrieve Gaia with `VALID_DATA=false` to preserve the invalid flags. Hash the decompressed Gaia CSV, and normalize only the delivery timestamp and server version (2.0 or 2.1) in the variable ESO hotfly FITS COMMENT. The science bytes are compared in full. A changed response stops the rebuild. The public archive may reprocess or move files.

[profiles.py](profiles.py) checks all files and compares every re-extracted array against the committed data at rtol 1e−5, atol 3e−5. Its explicit `--save` flag is for maintaining a deliberately changed reduction only. It replaces the NPZ and requires separately reviewing and updating the digest. The default never writes the reference. Field offsets in the manifest are ancillary Gaia nearest-source distances in arcseconds, frozen at identification time. The spectral comparison does not query a live catalog.

## From pixels to the plotted values

* Time is JD UTC minus 2450000 in the orbital code. Use ESO exposure midpoints from the manifest and Keck UT day + filename seconds + half exposure. No photon-weighted correction or barycentric light-time correction to dates. A maximum ~0.0064 d time shift is small compared with the night spans and model disagreement. Evaluate velocities for each integration midpoint and average within a night. Under Poon's elements, separation varies by 0.85, 2.16 and 3.85 km/s across those midpoints.
* Normalize sky-subtracted spectra locally. Use air wavelengths in Å and positive velocities for redshift. Retain heliocentric ESO wavelengths where provided, otherwise apply an Astropy barycentric correction at the observatory. The solar-system velocity convention difference is negligible on our km/s scale. UVES uses 4800–6815 Å, 80 Å blocks with ≥420 usable samples, a 201-pixel median continuum and a PHOENIX-ACES 4500 K, log g 4, solar template smoothed by 5 km/s. Also test 4000 K. See [PHOENIX](https://doi.org/10.1051/0004-6361/201219058).
* For 2004 Keck, trace 24 orders on the nightly HD 36003 standard, apply the measured cross-slit continuum offsets (−0.56, +0.63 binned pixels), subtract sky at 5–7 pixels, reject excursions across frames and subtract a smoothed continuum. Use the central 1771 pixels per order before wavelength cuts. Fit the log wavelength distortion using the standard against PHOENIX on 170-pixel pieces. Correlate the target against the observed standard with a differential barycentric correction and [HD 36003](https://simbad.idia.ac.za/simbad/sim-id?Ident=HD+36003) at −55.48 km/s. Repeat against PHOENIX. Later HIRES uses retraced red orders with KOA vacuum wavelengths, O₂ offsets on order 8 and a standard-star check. Sky, continuum, contrast clipping and masks are explicit in the extraction code.
* In [velocities.npz](velocities.npz) the final correlation axis runs −250 to +250 km/s in 2 km/s steps. For each wavelength block subtract its mean, divide by its wing scatter at |v| > 118 (floor half the median block scatter), sum and divide by √N. UVES `uv1` and `uv2` share block indices. `1alt`, `2alt` change template. Keck `10` and `12` have four stacks each (full, synthetic reference, first and second exposure halves). `slit10/12` are mean unstandardized correlations at seven slit positions. Sky is estimated at ±5–7 pixels for the central spectrum. The six displaced extractions each use only the opposite strip and exclude that strip from the signal weights. `li*` are local uncalibrated fluxes per integration over 6679–6715 Å in 0.05 Å steps. No independent-pixel errors are assigned to correlations or resampled flux.
* Other arrays retain screening evidence. `uv*` and `feros*` use manifest indices. Year keys are later Keck profiles, `tr*` contain order, trace contrast and median flux. `oxygen` contains year, relative shift and correlation, `standard` the order velocities. `fiber` contains JD then target and comparison triples (velocity, peak, contrast), with zeros for absent centered comparisons. `gaia` contains time, G and invalid-reason code alongside `rvs` profiles. The literature velocities in `verify.A` come from [Winn et al. Table 1](https://arxiv.org/abs/astro-ph/0602352) at relative flux ≥0.9.
* [plot.py](plot.py) normalizes each night's profile relative to the median far wing and the peak. The Gaussian fits use |v| ≤130 km/s. The one-peak fit can move freely and widen to 110 km/s. The two-peak centers can each move 18 km/s from their data-selected grid peaks. The middle panels divide each median lithium strip by its local continuum and overlay a 0.10 Å Gaussian smoothing. The blue and red points in the exported table are centroids of the correlation functions, not resolved velocities of named stars.

## Provenance

Data from the [ESO Science Archive](https://archive.eso.org/), [NASA/IPAC Keck Observatory Archive](https://koa.ipac.caltech.edu/), [ESA Gaia Archive](https://gea.esac.esa.int/archive/) and [Göttingen PHOENIX library](https://phoenix.astro.physik.uni-goettingen.de/). The observers, reduction teams and Gaia DPAC produced the public inputs. Instrument metadata, archive identifiers and program attribution are retained in the original headers accessible through the manifest. See the [journal](JOURNAL.md) for boundaries between calibration, discovery and retrospective checks.
