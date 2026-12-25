# Replaying the velocity search

Run from this directory under Python 3.12.14 with assertions enabled. Set OPENBLAS_NUM_THREADS and OMP_NUM_THREADS to 1 before Python starts. The original run used the project's Windows environment. Leave WD_METADATA unset for a fresh archive download. Point it to an existing ignored parent cache to reuse the exact input versions specified by the scripts. The reference run reused the public survey metadata and literature lists from the previous white dwarf searches. The spectra in this search are the full individual-exposure files.

```sh
python -m pip install numpy==2.5.5 pandas==3.1.2 scipy==1.18.1 astropy==8.0.3 pyarrow==26.0.1 requests==2.34.2 pypdf==7.4.1
python archive.py parent legacy pilot
python velocities.py legacy pilot
python controls.py
python timing.py pilot
python check.py pilot
python smear.py
python verify.py
```

The first command after installation builds a metadata-only crossmatch from the [Gaia EDR3 white dwarf catalogue](https://warwick.ac.uk/fac/sci/physics/research/astro/research/catalogues/), the [DR20 Astra](https://www.sdss.org/dr20/mwm/astra/output-files/) 0.8.1 SnowWhite stellar summary and the BOSS v6_2_1 daily field list and trace mask. Require unique SDSS and Gaia identities. Match field, observatory, MJD and catalogue ID. Use full DR17 spectra from reduction 26 for the two legacy benchmarks. Do not substitute lite spectra, combined visits or daily coadds. The reference execution has 251 DR20 calibration files plus two legacy files.

Only after checking the calibration and injection results, run

```sh
python archive.py hunt
python velocities.py hunt
python timing.py hunt
python check.py hunt
python prior.py
```

The archive client reuses completed downloads, writes via a temporary file and retries failed requests. The final number of files must match the sample. Cached intermediate results live in the ignored directory `data/cache/rv` at the worktree root. Keep the original input hashes with the results. Compare the hash of each TSV manifest and all output hashes in `verified_hunt.json`. Use a fresh cache after changing the parent metadata. Slight numerical differences on other BLAS builds can change byte hashes. Do not use an incomplete download as a nondetection.

## Estimator and diagnostics

- Use one full DR20 MJD_EXP extension per integration. Pair DR17 red and blue arms by exposure number. The clock is TAI-BEG plus half EXPTIME in seconds. Use only within-night time differences in Sloan. The 21 velocities for each MMT benchmark use the published heliocentric dates and quoted errors from Table 1 of the papers in [the journal](JOURNAL.md). The duration is fixed at 480 or 300 s in those two timing checks, so the free amplitude absorbs the mean integration loss. No absolute phases are compared across observatories.
- Fit the first four hydrogen Balmer lines at vacuum wavelengths 6564.614, 4862.683, 4341.684 and 4102.892 Å. Remove nonfinite and zero-weight samples and isolated excursions over eight pixel errors from a five-point median. The velocity coordinate is c ln(λ/λ₀). Fit a continuum and slope and a nonnegative absorption depth separately in each exposure. The profile is a broad Lorentzian plus a core of 16% height and 1/√10 the width. Select a common width for each transition per sequence from eight values between 190 and 4,600 km/s. These are relative velocities, without an atmospheric line-shift or gravitational-redshift correction.
- Scan ±1,050 km/s in 15 km/s steps. Interpolate the summed profile-likelihood peak and estimate a local error from curvature over 45 km/s. Keep finite interior solutions below 980 km/s in magnitude with formal error below 100 km/s and two lines with peak absorption gain above 16 each. Remove duplicate times. The scan accepts a pair separated by at most 90 min only when three valid exposures occur within three hours of the pair midpoint. Report false positives on comparison stars with this opportunity. The score is the pair difference divided by its propagated error after floors. A reversal uses the weaker of two opposite velocity changes at a turning point.
- Scan uniformly in frequency between 18 and 360 min. Average each sinusoid over the actual integration, allowing a separate phase, amplitude and offset for stretches separated by more than six hours. Bound the amplitude with the edge-on velocity of a test particle orbiting a 1.44 solar mass companion. This envelope is conditional on the white dwarf hypothesis. Fit the best linear trend in each stretch as another rival. A near tie can occur even when the data clearly show motion. The gap is the lower of the slower-orbit and trend χ² values minus the fast χ². The tests cannot provide phase-connected ephemerides or a count of all binaries. The `unique_fast` count printed by `timing.py` checks only the gap. The full timing and deletion decisions are in `detail.csv`.
- The extra broadening check in `smear.py` averages shifted profiles at 17 substeps per exposure. Compare with a single shift at the average velocity. Fit each period separately with common orbital phase, amplitude, velocity offset and four widths. Depth and local continuum remain free. The selected benchmark periods were known for this retrospective diagnostic. The raw-spectrum fit and reported velocity scan share the same observations. The numerical verification repeats the broadening at 41 substeps and compares 120 constrained fits with a separate phase-grid calculation.
- Each synthetic shift is integrated at 25 times. It uses a smoothed average of observed profiles and keeps the individual residuals. Gaussian smoothing, template noise, blended spectra and changed photon noise limit realism. Long-period simulations share the controls with the short-period trials. Report recovery per injected trial with the star as the bootstrap unit. The fastest systems can be nearly erased by exposure averaging.

The output `outcomes.csv` retains each star. `priority.csv` adds positional flags from published lists and an exact-ID DR19 comparison. A catalogue proximity flag is only a lead to check identity. Literature and follow-up tests must distinguish matching a previously reported source from measuring a new orbit. The [SDSS data releases](https://www.sdss.org/dr20/), Gaia/DPAC, the original velocity teams and each catalogue author retain credit for their observations and compilations.
