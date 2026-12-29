# Replaying MGAB-V1222

## Offline first

In a clean clone use Python 3.12 with assertions enabled. From this directory run the following commands. Only package installation needs a network connection. The check imports the archive modules but never opens or creates a cache.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -m pip install numpy==2.5.5 pandas==3.1.2 scipy==1.18.1 astropy==8.0.3 requests==2.34.2
python3 verify.py
```

The verifier reconstructs all eleven Hα, Hβ and Hγ profiles from the saved velocities, continuum residuals and noise. Projecting the same weighted quadratic a second time leaves each residual unchanged. It repeats the line fits, phase ordering, Hα reference grid, deletions, forecasts and red-light budget. It checks the wing predictions from saved absorption velocities. It cannot independently check spectral extraction, the measured sky vector, catalogue selection or photometry from these sufficient statistics. The full rebuild below does those steps.

## Archive rebuild

Use the same environment settings and run

```sh
python -m pip install numpy==2.5.5 pandas==3.1.2 scipy==1.18.1 astropy==8.0.3 pyarrow==26.0.1 requests==2.34.2 matplotlib==3.11.2 beautifulsoup4==4.15.0 pypdf==7.4.1
python archive65.py
python motion.py
python alias.py
python alternate.py
python priority.py
python evidence.py
python figure.py
```

The figure alone needs only the committed record, NumPy and Matplotlib. Archive commands default to the ignored project cache under data/cache/j0657. To reuse an existing PR #25 cache, set J0657_CACHE to its absolute data/cache/rv directory. No other checkout is needed. The archive service may throttle queries. Rerun after a failed request. The four daily files, L2 cutouts and 206 MB ZTF quadrant stay out of Git. Compare SHA-256 values under rows, light.hashes and light.TESS before interpreting a changed result. TESSCut file creation metadata can vary. Keep the raw SHA-256 for each download and compare science_sha256 for replay. It covers TIME, TIMECORR, QUALITY, FLUX, sector, time system and reference, integration length, detector origins and the normalized celestial WCS. Arrays use fixed little-endian types and canonical NaNs. On the first migration from a record without science digests an exact raw match is required. For a fresh download after migration compare the entire record except the five raw TESS hashes. All five re-downloads changed those raw hashes but reproduced the science digests, all results and the PNG. A test change to one flux element changed the digest. A header DATE edit did not.

## Inputs and identities

- [SDSS-V DR20](https://www.sdss.org/dr20/), BOSS v6_2_1 daily full spectra, Apache Point field 015282, MJDs 59273, 59274, 59275, 59293, catalogue 4478236038. Check SDSS ID 74637484, Gaia ID, field, date, catalogue and pointing within 0.2″. Use each individual integration once. The coadds never enter. Convert TAI-BEG plus half EXPTIME to barycentric MJD TDB at Apache Point. Treat the pipeline wavelength grid as vacuum with the survey velocity correction already applied. Require both the catalogue and fiber center to agree, scaling right ascension by cos(dec). Select each line by wavelength coverage, rejecting ambiguous duplicates. The Hα sky vector comes from its own wavelength range. For terrestrial [O I] 5577 Å (5578.887 Å vacuum), subtract the median at 400–900 km/s, centroid nonnegative sky residuals inside ±300 km/s and add HELIO_RV to undo the survey wavelength correction. The 6300 Å region is blended.
- [Gaia archive](https://gea.esac.esa.int/archive/), DR4 source and epoch photometry for 3101596034218137728. Retain all 76 distinct G visits. Convert the G observation times from MJD 55197 + days TCB to TDB. The formal magnitude error is 1.085736 divided by flux S/N, with 0.006 mag added in quadrature.
- [ZTF DR24 release notes](https://irsa.ipac.caltech.edu/data/ZTF/docs/releases/dr24/ztf_release_notes_dr24.pdf#page=16). The eight shorter series come from the public light-curve service. Its MJD precedes mid-exposure by EXPTIME/2, verified against HJD. Use MJD + EXPTIME/172800 in UTC at Palomar. For the two large red series use [field 411, r, CCD 4, quadrant 1](https://irsa.ipac.caltech.edu/data/ZTF/lc/lc_dr24/0/field000411/ztf_000411_zr_c04_q1_dr24.parquet), converting mid-exposure HMJD UTC to TDB and adding the projected barycentric Sun position divided by c. Half-exposure corrections must not be applied twice. Target and west OIDs, median separations and counts are recorded under light.ZTF. Require the median position within 0.5″, zero catflags and positive errors. Remove duplicates within each series. Add a 0.01 mag floor. Match red HMJDs to 2 s for the differential test, assert one-to-one and add 0.02 mag to the quadrature error. Fit each OID separately.
- [TESSCut](https://mast.stsci.edu/tesscut/), 13×13 pixels centered at 104.4979811°, −5.08175495°. The two early edge sectors put the target at columns 2113.95 and 40.85 outside the active 45–2092 range. Use zero quality flags, finite values, radius 2 pixels and median sky at 3.5–5.5 pixels. Replace the boresight correction with the projected Earth position at TDB, neglecting up to about 1.5 s of spacecraft delay. Remove daily offset, slope and sky, discard residuals beyond six scaled median absolute deviations, refit and project the same nuisance terms from the exposure-averaged template. Assume a 0.8-pixel Gaussian response for the flux scale. The independent result is the phase and sign. Aperture dilution prevents assigning an intrinsic TESS magnitude amplitude.

## What the programs fit

Phase φ = ((MJD TDB − 59276) × 1440 / 187.25150 − 0.335) modulo one. Positive velocity means recession. The light test fits +cos(2πφ) in magnitude and −cos(2πφ) in flux, with an independent mean per curve and inverse variance weights. One shared sign per integer day, 32,768 draws, one-sided plus-one p. The day error is the finite-block corrected root sum of squared daily residual scores divided by the total template power. Figure bins have the larger of the formal mean error and the day-cluster estimate, including √[G/(G−1)] for G > 1 observing days. For the retrospective TESS phase fit also project the negative sine, solve the two normal equations and propagate the day-cluster covariance through atan2. Test sector scatter about the inverse-variance weighted mean with two degrees of freedom. Local free-phase fits search 187.249–187.253 min only. Omit one 365.25-day block at a time relative to MJD 59000. See the [full initial scans](https://github.com/EricHe98/astronomy-research/tree/9a384bbbd60400e6bcd0e9fadf6183600f460bf3/investigations/wd-velocity) for the original Gaia and partial ZTF selection.

For broad absorption, fit independent depths and slopes with a shared center for Hβ, Hγ and Hδ. Require finite flux and positive inverse variance. Apply the five-pixel median guard at 8σ only outside ±500 km/s of all four Balmer lines. Store the 326388 core and OR_MASK values, including the zero-weight interpolations. Verify the original ten usable spectra and exclude the failed exposure before selecting common wing widths on the discrete grid. Locate the profile maximum on a 15 km/s grid with parabolic interpolation. The main comparison excludes |v| ≤ 650 km/s. Competing masks are 0, 400, 900 and 1200 km/s. Also fit Hγ and Hδ alone at 650. Compare constant, photometrically locked and free sine/cosine velocities, averaging over integration time with a sinc factor. Use the curvature error plus 15 km/s, or 35 km/s with an additional 25 km/s offset correlated across each night.

For emission, work within ±1500 km/s of vacuum 6564.614, 4862.683 and 4341.684 Å. Project a quadratic continuum from the data and line model, allow one nonnegative Gaussian height per integration with half-normal scale 15 in flux units of 10⁻¹⁷ erg s⁻¹ cm⁻² Å⁻¹, and integrate the height analytically. Average over a common Gaussian width of 65, 90, 125 or 165 km/s. For each locked period and phase, nine midpoint substeps approximate intra-exposure broadening at a reference speed of 250 km/s. Subtract their mean from the substeps. Apply the analytic sinc attenuation once to the centroid. Subtract the maximum before exponentiating and restore its log normalization after smoothing. For a signed Hα flux diagnostic fix the width to 90 km/s, average nine Gaussians along the fitted motion and solve for the height and quadratic continuum jointly. Multiply the height by √(2π) σ λ₀/c and propagate the conditional linear covariance. Check the profile with broadening switched off. Projecting the measured SKY vector as one more nuisance term is a separate stress test.

For each signed speed on a 5 km/s grid from −500 to +500 and offset from −200 to +200, interpolate the integrated pixel likelihood, with either zero or 35 km/s extra scatter per exposure. Repeat at 2.5 km/s spacing. Intervals in the record give the 2.5, 16, 50, 84 and 97.5 percentiles. The principal figure uses the 35 km/s case. The seven emission markers have individual peak log likelihood ratios above 10 against a flat continuum and show half the central 68% range with 35 km/s added in quadrature. The 3.12 h bands vary both marginal coefficients together to show scale, reversing the asymmetric speed errors when the sine is negative. Panel D shades phases outside 0.35–0.64 and draws dashed extensions there. Its 6.24 h comparison uses the odd-cycle medians and 16th–84th percentiles of the predictive grid described below, connected between calculated phases. Panel C leaves gaps where native samples are missing. No calendar ephemeris is offered.

The corrected three-period calculation in motion.py integrates 96 phases and positive speeds from 5 to 495 km/s in steps of 10. Use the ramp library below for each speed, phase and period, extending to 252 km/s ramp half-width. Smooth each night with a shared 25 km/s shift at 5 km/s spacing out to ±500 km/s, then average uniformly over grid points in the ±200 or ±300 km/s systemic prior. Rebuild the evidence without each night. Test the three possible periods with the same flexibility, then repeat without extra profile broadening on 192 phases with speeds up to 695 km/s. The weights use equal odds or 1/89/10 percent for 3.12/6.24/1.56 hours. Use the revised comparison below for 3.12 vs 6.24 hours. For historical comparisons only, in the [516b041 tree](https://github.com/EricHe98/astronomy-research/tree/516b041/investigations/j0657-reflection) with the same raw inputs, run

```sh
python -c "from motion import sample,emission; r=sample(); print([emission(s)['free_phase']['equal'] for s in (r,[x for x in r if x['day']!=59273])])"
```

The within-night ordering test holds each exposure’s line kernel fixed and permutes only the assigned center phases. It is a diagnostic of sequence order, not a calibrated search false-alarm probability.

## Retrospective tests added after 516b041

**Profiles and time averaging.** In alias.py use the same eleven integrations and height, width and continuum priors as above. Let C be the unwrapped brightness cycle, m = 1 or 2 and θ = 2π(C/m + δ). For duration t and trial orbital period P, average the velocity as γ + K sin(θ) sinc(t/P), where sinc(x) = sin(πx)/(πx). Approximate the velocity distribution by a uniform ramp centered there with half-width |K cos(θ) sin(πt/P)|. This matches the endpoint difference and the exact mean. Curvature within a 15-minute exposure is approximated, especially near a velocity extremum. Tabulate the convolved line on 5 km/s velocity and 12 km/s ramp grids. Interpolate **log** likelihood bilinearly. Integrate the line height separately per spectrum and the common width once per fit.

Use uniform K from 0–700 and γ from −200 to +200 km/s, midpoint and trapezoid rules at 10 km/s respectively. Average 96 equally spaced phases δ. Convolve likelihoods with 35 km/s scatter per integration, then 25 km/s per night after combining the exposures of each night. Use an explicit 8σ Gaussian radius for both convolutions and the predictive densities. Pad the mean-velocity prior by eight nightly standard deviations per side (200 km/s at reference, 360 km/s for the larger scatter). The ±1,800 km/s library covers that padding plus the orbital speed and the exposure kernel. These margins do not widen the systemic-velocity prior. Repeat on twice-finer grids in all four dimensions. Also vary the mean bound to ±400 and ±600, project SKY with pixel errors ×1.5, then raise scatter to 65/45, and replace Hα by Hβ. These are separate sensitivities. Free-phase evidence averages over δ. For a heated face take δ = 0. For the tidal alternative average δ = 0 and 0.5 with equal weights, allowing either star to emit. Integrate uniform windows ±0.05 and ±0.10 of the corresponding orbit around those phases. No extra penalty for choosing the direction of the tidal velocity.

**Tail convergence.** Run this in a fresh Python process from the investigation directory with the spectra available. Set the cutoff before importing `alias` so both modules use 12σ. Compare the two reference locked differences, free-phase difference and Hα semi-amplitude against the stored 8σ results. This check leaves the saved fits untouched.

```python
import json
from pathlib import Path
import numpy as np
import motion

motion.TAIL_SIGMA = 12
import alias

rows = motion.sample()
ha = motion.emission(rows)["tests"]
lib = alias.library(rows, 0, 1.0, False, 35.0)
a, b = [alias.score(rows, lib, fold, None, detail=False) for fold in (1, 2)]
stored = json.loads(Path("evidence.json").read_text(encoding="utf8"))
ref = stored["scrutiny"]["alias"]["reference"]["delta"]

def summary(tests, locked, free):
    short = tests["all_35"]
    return [tests["fold2"]["log_evidence"][0] - short["log_evidence"][0],
            locked, free, short["K"][2]]

wide = summary(ha, a["locked"] - b["locked"], a["logZ"] - b["logZ"])
base = summary(stored["Ha"]["tests"], ref["locked"], ref["logZ"])
np.testing.assert_allclose(wide, base, rtol=0, atol=1e-6)
print(wide)
```

**Conditional tests.** Store natural log likelihood ratios to the projected continuum. Subtract the two orbit log integrals after marginalization. For a held-out night subtract the training log evidence from the complete log evidence separately for each period before comparing. For intermittent emission use a 50/50 mixture in likelihood space of the complete fit and the fit omitting night 59273. A missing line has likelihood ratio one on both exposures together. The 50% is a stress assumption. For the wings integrate the Hα phase distribution against opposite-sign wing motion with a separate flat mean and uniform 0–350 km/s amplitude. This checks compatibility only. No multiplication across masks or lines.

Panel E uses the posterior excluding 59273, evaluated at the two actual first-night midpoints and at 5-minute integrations in two successive cycles (only four predictions plotted). Mix over phase, speed, mean and width, bin at 2 km/s and add the new-night and exposure velocity scatter in quadrature. Intervals describe the true line with those offsets, conditional on a detectable tracer, fixed clock and chosen cycle parity. They exclude any new instrument’s measurement noise. A calendar prediction would also require clock propagation. Panel F uses the same priors on each deletion. When also dropping 326388, recompute its night’s likelihood before smoothing. The first-night deletion and predictions are retrospective.

**Alternating light.** In alternate.py use all five target ZTF series, the largest western red control, Gaia G and each usable TESS sector, also pooling the three sectors. Fit sinusoids with both phases at 1 and 2 times the brightness frequency. Compare adding both phases at ½ and 3⁄2 times that frequency. Average over exposures (instantaneous Gaia visits, 30 s for bulk red). Project TESS nuisance terms from both data and basis. Flip whole days of restricted residual scores 16,384 times with seed 310159. Compare the four-coefficient quadratic form using the null second moment and plus-one counts. For an approximate upper scale add the fitted fundamental vector norm to the 95th percentile of the day-perturbation norm under the full fit. This is a conditional noise estimate. It does not bound a signal removed by detrending or time-variable modulation. Repeat at both ends of the period sensitivity range.

**Energy budget.** Use the weighted mean AB magnitude in the 742-point r series and its signed semi-amplitude A. With distance d from parallax and a rectangular 560–700 nm passband of frequency width Δν, approximate the peak-to-trough power by 4πd² × 3631 Jy × 10^(−0.4r) × Δν × 2 sinh(0.4 ln(10) A). A companion of radius 0.20 solar radii at separation 0.90 solar radii intercepts a fraction (R₂/2a)² of the primary luminosity. Start at 3100 K. Thermalize all intercepted power uniformly on one hemisphere, radiating 2πR₂² σ(T_day⁴−T_night⁴). Integrate πBν over the same band. Compare fully visible day and night faces at edge-on inclination without eclipses or extinction. The record also gives a deliberately generous Lambertian ceiling of four times the intercepted power directed into the band, and the primary's red flux relative to the measured mean. These are energy scales only. No fit to passband response, albedo, atmosphere or extinction.

**Red-light consistency check.** In verify.py approximate the faint and bright magnitudes by the reported weighted mean ± the fixed-phase amplitude. Subtract the flux of a 3,100 K night face from the extinction-corrected faint flux. At each trial primary temperature this fixes the primary radius. Find the temperature that reproduces the bright flux under the same hemispheric heating assumptions above. For the reference geometry compare predicted and observed g and i semi-amplitudes, approximating the bands by 410–550 and 700–850 nm rectangles. Use half the magnitude difference between day and night. These are sensitivity checks on the same light curves. Irregular phase coverage, the difference between fitted and extreme magnitudes, real response curves and nonblackbody atmospheres all matter. For a circular stellar orbit the maximum possible projected speed of star 2 is [2πG M₁³/(P(M₁+M₂)²)]^(1/3). The test values are illustrative masses.

**Priority and replay.** priority.py records URLs, catalogue hashes, paper IDs, match counts and control results in scrutiny.priority. It caches public responses under J0657_CACHE/priority26 and can reuse WD_METADATA/wd-eclipses/prior for older comparison lists. For published classifications, infrared colors and epochs, query VizieR within 12″ and require exact identifiers and positions within 0.6″. Check the MGAB page against Gaia coordinates, name and period. Convert both catalogue HJD epochs as UTC using the same heliocentric-to-barycentric correction as for ZTF. Compare the selected fields rather than volatile web-page headers. The SDSS archive path for the DR19 DA binary sample is under DR20. Require the published J0831 identifier in the article text and both catalogue extensions. Search the paper text after lowercasing and removing characters other than ASCII letters, digits and decimal points. PDF extraction can skip figures and tables, especially when pypdf warns about nested forms. The machine-readable joins are separate. Live services can time out, change or require credentials. Treat failures as unknown. Compare changed catalogue snapshots separately before replacing the record. The raw files stay outside Git.

The [journal](JOURNAL.md) records the selection history and failed tests. Checks in evidence.py cover identities and counts through the analysis routines, numerical convergence, sign stability under deletions and the opposing wings. All tabulated profile pixels, plotted photometric bins, integrated fits, raw file hashes and conditional mass calculations are in [evidence.json](evidence.json).
