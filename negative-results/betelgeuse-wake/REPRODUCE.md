# Replaying the Betelgeuse comparison

## Offline

From the repository root, with Linux and Python 3.12. The only inputs are the tracked extracts. In a prepared environment the following requires no archive cache or network.

```sh
cd negative-results/betelgeuse-wake
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python3 verify.py
python3 figure.py
git diff --check
```

Reference environment uses NumPy 2.5.5, SciPy 1.18.1, pandas 3.1.2, Astropy 8.0.3, Matplotlib 3.11.2 and requests 2.34.2. The latter is imported by the acquisition module. The verifier checks the supplied ledger without rewriting it. Use `verify.py --export` only to replace the derived `visits.csv`. The joint registration output lists extrema by date (2019 then 2025) and within date by line (iron then magnesium). The final pair gives the minimum decrease when the same errors recur in both visits. The figure is generated from the extracted measurements. Fonts and rasterization can vary with Matplotlib and system libraries.

* `test.py` prints the frozen historical analysis and earlier Hubble centres. `history.py` prints the pooled and period checks. `calibrate.py` replays the empirical controls and injection grid. For the specific 29-row literature comparison only, install pypdf and pass `python3 verify.py --paper /path/to/2601.00470.pdf` using the [arXiv manuscript](https://arxiv.org/pdf/2601.00470).
* `spatial.py` prints both spatial predictions and individual transitions. `mapping.py` prints season tests, shifts and the common-profile stress test. Figure panels A–D use `odxg07` and `ofgk02`, panel E uses `prediction(gradient(a,50))`, and panel F uses `estimate`, `pool` and `rebin`. Use the recorded seasons, not calendar years, for the 53 directed-roll and 94 axis-matched comparisons. Opposite rolls swap the two offsets. Panel E retains scan order. Fixed seeds are in the scripts. No online archive validation is implied by a successful offline run.

## Data dictionary

* `spectra.csv` gives one row per exposure, in the order of `spectra.npz`. Samples hst and older are modern and historical Betelgeuse STIS. ori, tau and gcru are IUE Betelgeuse, Aldebaran and Gacrux. Times are archive exposure-start MJD (UTC). Exposure is in seconds. For STIS, offset is POSTARG1 in arcseconds and pa is PA_APER in degrees. comment preserves the FITS quality text. SHA-256 covers each decompressed FITS file.
* `spec` in both NPZ files has axes exposure, transition, field, native sample. Fields are heliocentric velocity relative to the adopted star in km/s, flux and error in 10⁻¹² erg s⁻¹ cm⁻² Å⁻¹, then quality (zero passes). Padded samples are NaN. The seven lines in `profiles.TERMS` use air wavelengths converted to vacuum. Velocities subtract 20.7, 54.3 and 21.0 km/s respectively for Betelgeuse, Aldebaran and Gacrux. The IUE MXHI wavelength zero corresponds to STARTPIX, indexed from one. STIS uses the extension's SDQFLAGS mask.
* `cc` stores two cross-correlation curves per exposure at 5 km/s steps from −50 to +50. These are the retained summary of the off-line alignment spectrum. `align.py` excludes each target transition and Mg II, using only 2430–3040 Å. Reference is the median unflagged modern centre spectrum after continuum removal, or the other spectra of the same control star. Verifying the correlations themselves requires the archive. `ratio.py` uses pixel overlap, divides by unmasked velocity width, then applies the coverage and signal cuts. The STIS-to-IUE blur is an approximation to instrumental resolution.
* `spatial.npz` stores the 247 STIS ids, x and y in mas east and north from commanded aperture and target coordinates, uv (median valid 2900–3000 Å spectral flux density) and `spec` in order Mg II k, h, C II] 2325, 2328. Carbon uses a local sideband median, ≥85% usable width and positive line means. `c30` and `c50` vary the half-width. Coverage is relative to window width so the narrower variant is measurable.
* `visits.csv` includes all 43 STIS visit prefixes, even incomplete ones. The date and phase refer to the first exposure, not necessarily the central one. Centre columns are absolute log blue/red values. Suffixes 25, 50 and 75 are radii in mas. The signed differences are **positive POSTARG1 minus negative**, before any sky reversal. On the five specified visits this is NW minus SE. Panel E projects the sign only, without correcting the amplitude for rotation. clean means both members have blank or OK quality. Blank measurements lack sufficient data. iron is the mean of the four log ratios, peakFe uses maxima and rawFe skips velocity correction. k and h use maxima, kint uses integrated wings. carbon and unsub compare log line ratios with and without background subtraction. uv is the log brightness difference, dv the difference of alignment shifts in km/s.

## Optional archive reconstruction

Use a separate clone. These commands download FITS products into ignored `data/cache` and rebuild the tracked extracts. Catalogue contents and archive calibration can change. The counts and source checks deliberately stop on an altered selection.

```sh
python3 obtain.py calibrate
python3 profiles.py --calibrate
python3 align.py --calibrate
python3 calibrate.py --calibrate
python3 obtain.py history
python3 profiles.py
python3 align.py
python3 test.py
python3 spatial.py --extract
python3 verify.py
python3 figure.py
git diff -- spectra.csv
```

Run `python3 obtain.py census` separately to check 1995 GHRS metadata and download the 14 excluded 2011 STIS extractions. It prints the aperture and wavelength range, verifies the offsets and leaves the science ledger untouched.

[ESA Hubble archive](https://hst.esac.esa.int/) metadata selects the STIS programs in `obtain.py`. Read calibrated x1d products from the public STScI S3 collection. [MAST IUE](https://archive.stsci.edu/iue/) supplies high-dispersion NEWSIPS MXHI spectra. The program and exposure keys reconstruct exact URLs with `obtain.url(id)`. Compare decompressed hashes and array values, since ZIP metadata and native floating-point results can vary. Data credit to NASA/ESA Hubble, STScI, MAST, the IUE project and the original investigators, especially the STIS teams who planned the repeated spatial scans.
