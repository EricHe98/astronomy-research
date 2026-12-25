# Replaying the velocity search

Run from this directory under Python 3.12.14 with assertions enabled. Set OPENBLAS_NUM_THREADS and OMP_NUM_THREADS to 1 before Python starts. The original run used the project's Windows environment. Leave WD_METADATA unset for a fresh archive download. Point it to an existing ignored parent cache to reuse the exact input versions specified by the scripts. The reference run reused the public survey metadata and literature lists from the previous white dwarf searches. The spectra in this search are the full individual-exposure files.

```sh
python -m pip install numpy==2.5.5 pandas==3.1.2 scipy==1.18.1 astropy==8.0.3 pyarrow==26.0.1 requests==2.34.2 pypdf==7.4.1 matplotlib==3.11.2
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

- Use one full DR20 MJD_EXP extension per integration. Pair DR17 red and blue arms by exposure number. The clock is TAI-BEG plus half EXPTIME in seconds. During the initial Sloan screen use only within-night time differences. The later J0831 test uses absolute barycentric midpoints. The 21 velocities for each MMT benchmark use the published heliocentric dates and quoted errors from Table 1 of the papers in [the journal](JOURNAL.md). The duration is fixed at 480 or 300 s in those two timing checks, so the free amplitude absorbs the mean integration loss. The benchmark tests do not compare absolute phases across observatories.
- Fit the first four hydrogen Balmer lines at vacuum wavelengths 6564.614, 4862.683, 4341.684 and 4102.892 Å. Remove nonfinite and zero-weight samples and isolated excursions over eight pixel errors from a five-point median. The velocity coordinate is c ln(λ/λ₀). Fit a continuum and slope and a nonnegative absorption depth separately in each exposure. The profile is a broad Lorentzian plus a core of 16% height and 1/√10 the width. Select a common width for each transition per sequence from eight values between 190 and 4,600 km/s. These are relative velocities, without an atmospheric line-shift or gravitational-redshift correction.
- Scan ±1,050 km/s in 15 km/s steps. Interpolate the summed profile-likelihood peak and estimate a local error from curvature over 45 km/s. Keep finite interior solutions below 980 km/s in magnitude with formal error below 100 km/s and two lines with peak absorption gain above 16 each. Remove duplicate times. The scan accepts a pair separated by at most 90 min only when three valid exposures occur within three hours of the pair midpoint. Report false positives on comparison stars with this opportunity. The score is the pair difference divided by its propagated error after floors. A reversal uses the weaker of two opposite velocity changes at a turning point.
- Scan uniformly in frequency between 18 and 360 min. Average each sinusoid over the actual integration, allowing a separate phase, amplitude and offset for stretches separated by more than six hours. Bound the amplitude with the edge-on velocity of a test particle orbiting a 1.44 solar mass companion. This envelope is conditional on the white dwarf hypothesis. Fit the best linear trend in each stretch as another rival. A near tie can occur even when the data clearly show motion. The gap is the lower of the slower-orbit and trend χ² values minus the fast χ². The tests cannot provide phase-connected ephemerides or a count of all binaries. The `unique_fast` count printed by `timing.py` checks only the gap. The full timing and deletion decisions are in `detail.csv`.
- The extra broadening check in `smear.py` averages shifted profiles at 17 substeps per exposure. Compare with a single shift at the average velocity. Fit each period separately with common orbital phase, amplitude, velocity offset and four widths. Depth and local continuum remain free. The selected benchmark periods were known for this retrospective diagnostic. The raw-spectrum fit and reported velocity scan share the same observations. The numerical verification repeats the broadening at 41 substeps and compares 120 constrained fits with a separate phase-grid calculation.
- Each synthetic shift is integrated at 25 times. It uses a smoothed average of observed profiles and keeps the individual residuals. Gaussian smoothing, template noise, blended spectra and changed photon noise limit realism. Long-period simulations share the controls with the short-period trials. Report recovery per injected trial with the star as the bootstrap unit. The fastest systems can be nearly erased by exposure averaging.

The output `outcomes.csv` retains each star. `priority.csv` adds positional flags from published lists and an exact-ID DR19 comparison. A catalogue proximity flag is only a lead to check identity. Literature and follow-up tests must distinguish matching a previously reported source from measuring a new orbit. The [SDSS data releases](https://www.sdss.org/dr20/), Gaia/DPAC, the original velocity teams and each catalogue author retain credit for their observations and compilations.

## Reproduce the two follow-ups

After the hunt run these in order, keeping the same environment. The reference used the public [DESI DR1](https://data.desi.lbl.gov/doc/releases/dr1/) iron reduction, [Jiang's five period files](https://zenodo.org/records/15517675), [Swan's tables](https://zenodo.org/records/23453342), [Gaia](https://gea.esac.esa.int/archive/) and [ZTF DR24](https://irsa.ipac.caltech.edu/Missions/ztf.html).

```sh
python follow.py
python desi.py
python photometry.py gaia ztf
python evidence.py
python figure.py
python verify.py --orbit
```

For **offline inspection** only the last command, NumPy, Matplotlib and the committed [evidence.json](evidence.json) are needed. To refit the orbit without refetching any archive, read the nominal table from that file. The following prints the best short and longer peaks. Run it in this directory with the listed packages installed.

```python
import json
import pandas as pd
from orbits import scan, estimate

with open("evidence.json", encoding="utf8") as f:
    result = json.load(f)["J0831"]
d = pd.DataFrame(result["nominal_data"])
groups, flat = scan(d, 32)
print(flat, groups[0][0], groups[1][:3])
print(estimate(d, groups[1][0][0])["K"])
```

Expect χ² ≈ 405.51 for the two constants, 80.31 for the best 18–60 min orbit and 6.28 at 85.67927 min with K ≈ 154.71 km/s. Test a clean comparison directory before replacing local outputs. The full pipeline uses several GB. Raw files never go into Git. The download cache is intended for these specific release versions. Regenerate affected stages if changing inputs or settings. A fresh service response may change row order, metadata or a bibliography. Review such differences before accepting any new checksums.

### Velocities and time standards

- For J0831 the initial DR20 exposure set is field 15254, MJD 59276, catalogue 4544917490. Use calibrated survey wavelengths including the supplied velocity correction. Do not apply a second observer-velocity correction. Convert Sloan TAI mid-exposures at Apache Point and DESI UTC starts plus half the individual duration at Kitt Peak to TDB with barycentric light travel time using Astropy. Check all 13 against the geometric DESI BMJD column with the 69.184 s clock difference to 0.2 s. Disable IERS network updates. A fixed Gaia position is adequate here.
- `nominal_data` provides mid-time t as BJD_TDB − 2,400,000.5 (days), exposure length s in seconds, v and e in km/s (e includes the 15 km/s floor), site and exposure ID. File `desi.tsv` in the cache links all 26 arm files to SHA-256 digests. Verify fiber and target identity and use pixels with valid inverse variance and zero DESI mask. Model Hα in red and Hβ–Hδ in blue. The separate arm trials use per-line curvature or combined blue inverse variance with the floor. The published-velocity trial combines the hydrogen spectroscopic arm results by inverse variance with error at least half their disagreement.
- The repeated-motion model uses phases θ = 2π × 1440 × (t − 59276)/P for P in minutes. Multiply A cos θ + B sin θ by sin(x)/x with x = πs/(60P). Add a constant for each instrument. Solve by weighted least squares. K = √(A²+B²). The absolute zero points (51.0 and 40.2 km/s) absorb line shifts. Do not interpret them as the center-of-mass speed. After screening, allow even implausibly high amplitudes in the alias comparison. Profile the frequency grid at ≥32 steps per inverse baseline with local refinement for the reported comparisons, including band edges. Tabulated peaks are [period, χ², K]. The earlier initial screen's coarser frequencies and within-night nuisance parameters explain small differences between the two tables.
- `fits` gives coefficients, local covariance matrices including P, predictions and phases. The local Jacobian includes the duration factor's derivative. The night deletions repeat the full 18–360 min search. The jackknife standard error is √[(N−1) × population variance of the deletion estimates]. Panel A displays the leading mode. We test the three leading DESI-only modes in `DESI_to_Sloan`. For each, propagate the local parameter covariance through the model to get a correlated prediction covariance. Add the Sloan variances, then fit one offset with that full matrix. The green bars show marginal DESI model errors before fitting the offset. The orange rival fits Sloan alone across the rounded paper window. Panel B shows the common instantaneous velocity and integrated predictions. Panel C uses the illustrative 0.30-solar-mass case. Panel D refits both instruments jointly.
- For J0657, field 15282, catalogue 4478236038, add MJDs 59273 and 59274 after the screen. This contributes three accepted velocities out of four. The [journal](JOURNAL.md) identifies the missing ZTF series. These retrospective checks are outside the blind recovery counts.

### Period evidence and physical scales

Use the same flat prior on the instrumental offsets in all models. Marginalize the two velocity coefficients with independent zero-mean Gaussian priors of standard deviation 200 km/s. If M is the inverse covariance projected off the offsets and U the two duration-averaged columns times 200, put R = I + UᵀMU and b = UᵀMv. The log Bayes factor against constant velocity at one frequency is (bᵀR⁻¹b − log det R)/2. Use normalized log-uniform period priors within 18–60, 60–360 and 360–2,880 min. Integrate by midpoint quadrature at 48 and 96 samples per inverse span (four times finer for the slow band). Doubling resolution changes all nominal log integrals by less than 0.00001. Report the fraction inside ±0.005 min of each leading intermediate-period peak. This window is for counting local modes, not an error interval.

Add a fourth model with independent Gaussian excess scatter, integrated over 513 log-spaced values of 10–500 km/s, and a fifth with constant velocities. Include the covariance and offset-normalization determinants when the noise model changes. Use equal family weights or 40, 1, 9, 49 and 1 percent respectively. The latter is a deliberately skeptical sensitivity test. A separate variant adds a shared 20 km/s Gaussian offset to each integer barycentric day. Selection on velocity change is not modeled. A periodic impostor producing the same line shifts would share the same likelihood.

For a circular orbit f = PK³/(2πG) = M₂³ sin³ i/(M₁ + M₂)² with P in seconds. Solve for minimum mass at sin i = 1. Use Kepler's law for separation, R = √(GM/g) for the visible star and the [Eggleton approximation](https://ui.adsabs.harvard.edu/abs/1983ApJ...268..368E/abstract) for the Roche lobes. The wide bracket combines K ±13 km/s, 80.85–91.12 minutes and an assumed primary mass range. The illustrative brightness semi-amplitudes in millimagnitudes use 1,086 times 2K/c for beaming and 1,086 × 1.5(M₂/M₁)(R₁/a)³ sin² i for tides. The factors 2 and 1.5 are order-of-magnitude choices. For circular point masses use the leading quadrupole formula for face-on strain with frequency 2/P and the Peters time 5c⁵a⁴/[256G³M₁M₂(M₁+M₂)]. Both are hypothetical.

### Independent brightness tests

Use Gaia DR4 G transit times from JD 2455197.5 TCB converted to TDB, with at least four readings and positive signal-to-noise. Fetch all transits, retaining finite values under these cuts. Use [ZTF exposure midpoints](https://irsa.ipac.caltech.edu/data/ZTF/docs/releases/dr13/src/dr13.html) (API MJD plus half EXPTIME) converted from UTC at Palomar to the same barycentric scale. Require zero catflags, positive errors, finite magnitudes, at least 15 measurements per object ID and no duplicate exposure/filter combinations. Fit separate means per ID. Add 0.005 mag in quadrature. Model photometric points at the midpoint. The durations are small compared with 85.68 minutes.

For each listed period and its first harmonic fit sine and cosine terms, residualizing the data and templates against the means. Report semi-amplitudes and single-comparison sign-flip p values with a +1 correction. Use 16,384 shared signs per integer-day grouping across 36 Gaia and 336 ZTF days for J0831. Trials and exploratory scans (0.1–160 cycles/day) are correlated. The `amp90` diagnostic adds random-phase signals to the resampled coefficient noise and estimates the semi-amplitude for 90% recovery at the 99th percentile of the null. At twice the primary frequency it is 6.4 and 11.6 millimagnitudes, respectively. This tests sensitivity at one frequency only.

The retrospective signed fit uses magnitude terms +cos θ and −cos 2θ with phase re-zeroed at maximum recession. Positive coefficients indicate Doppler dimming when receding and brighter quadrature for tides. Propagate the local spectroscopic phase and period uncertainty with 2,048 joint Gaussian draws. This does not cover discrete aliases or give a trial-corrected significance. All amplitudes in `photometry` are in magnitudes.

## Extended validation and repeat search

After the original run above, use the same environment and cache. The repeat search needs room for 3,699 Sloan files including shared observations. The final evidence step appends to the original record. A partial download stops the complete run.

```sh
python evidence.py challenge
python photometry.py tess
python prior.py overlap
python prior.py download
python prior.py measure
python prior.py review
python evidence.py extend
python figure.py
python verify.py --orbit
```

- **Missing nights.** Group by integer barycentric MJD TDB. Subtract training-set log evidence ratios from full-data ratios under identical priors at 48 frequency steps per resolution element. This keeps all cycle aliases and propagates coefficient uncertainty. A shared flat instrumental mean cancels in model differences even when all Sloan points are omitted. The stress case uses 30 km/s plus a common 20 km/s per night. The eccentric test is local to five peaks, with 17 integration nodes, multiple starts and bounded eccentricity components. It cannot rule out other eccentric solutions.
- **Spectral check.** Use vacuum 3971.20 ± 22, 3890.158 ± 22 and 3836.479 ± 18 Å. Profile a continuum, slope and nonnegative absorption depth per spectrum. Select one width per line and instrument, then fit a common zero point per combination to each frozen velocity curve. Sum the excess χ² above individual unrestricted profile fits for 2,843 pixels. See `extension.spectroscopy`. Shared calibration and correlated wavelength samples preclude using this as another independent likelihood.
- **TESS.** Request 13×13 [TESSCut](https://mast.stsci.edu/tesscut/) images. Require active [detector coordinates](https://ntrs.nasa.gov/api/citations/20180007935/downloads/20180007935.pdf#page=41), zero quality flags and finite values. Replace the boresight correction with the projected terrestrial barycentric position, neglecting up to about 1.5 s of spacecraft delay. Use a two-pixel aperture, median sky at 3.5–5.5 pixels and an approximate 0.8-pixel Gaussian response. Project out an offset, linear trend and sky separately per day from data and templates. For weak waves only, remove residuals beyond six scaled median absolute deviations and refit. Average each harmonic over the recorded cadence. Use the sector median daily scatter as a floor. Randomize the signs of whole days 32,768 times, taking the maximum absolute standardized coefficient across two components and four periods. The day errors are root sums of squared day contributions. Draw 256 local ephemerides per solution as a sensitivity check. The rough 90% sensitivity adds 1.282 standard errors to the family 99th percentile and assumes [zero point 20.44](https://heasarc.gsfc.nasa.gov/docs/tess/faq.html) and T = 18.
- **Retrospective eclipse test.** Refit without clipping (1,086 / 10,174 / 9,866 readings). Use uniform disks, circular motion, 0.15 solar masses, log g 5.93 and K = 141.72 km/s for the primary. Solve for secondary mass at 90°, 75° and 65° and interpolate a 5 Gyr radius. Search each sector at 128 phases for each of three periods and three inclinations with exposure averaging. Use 8,192 day-sign draws for the 1% threshold over 1,152 trials per sector. For panel F inject a different ten-minute trapezoid with four-minute ingress and egress into aperture residuals at 256 off-grid phases per depth. Recompute daily variances and test the nearest grid phase at the matching inclination against the original search threshold. These are deterministic sensitivity trials on shared data, not measured star counts or completeness for other shapes.
- **Stellar models.** Use Pan-STARRS DR2 108271277829990890 and UKIDSS LAS DR11+ 433870468764, matching within 0.3″ after proper motion. Reject blended Legacy Survey WISE fluxes. Anchor [Montréal DA colors](https://www.astro.umontreal.ca/~bergeron/CoolingModels/) to grizy with a floating normalization and 0.04 mag floor. The grid stops at log g 7, appreciably above the published gravities. Add 5 Gyr [BHAC15](https://perso.ens-lyon.fr/isabelle.baraffe/BHAC15dir/BHAC15_iso.ukidss) light in YJHK only at the central DR4 distance, with 0.08 mag floor. Vary temperature and reddening. Compare radii from 1, 5 and 10 Gyr tracks against Eggleton lobes for 401 masses up to 0.6 Suns. This approximation ignores the companion’s optical light.
- **Cadence experiment.** For each design simulate 4,096 uniform phases at K = 155 km/s, four-minute exposures every five minutes with independent errors. Fit a free offset per night and one shared sine and cosine for each of the five fixed periods. Require Δχ² ≥ 12 against all four alternatives. An observing design comparison, not a prediction of future data.
- **Extension sample.** Exact Gaia DR3 ID, hydrogen model, unique DESI exposures, ≥3 on ≥2 dates, ≥3 nominal unmasked Sloan slots and ≥10 combined. After Sloan measurement discard repeated times and reapply counts. Use the rapid cuts plus a separate η rank. The blue consistency statistic uses the original errors for ranking only. Check the four prespecified choices in the published DESI H spectroscopic velocities. Test each arm and their inverse-variance combination with error at least half their disagreement, then add 15 km/s in quadrature. Inspect the largest mask fraction and worst Sloan deletion. `extension.repeat_search` contains counts, all threshold crossings, file-manifest and table digests and all four reviews. No survey-wide significance from this exploratory extension.
