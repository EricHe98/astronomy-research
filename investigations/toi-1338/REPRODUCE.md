# Reproducing the TOI-1338 measurements

From the public repository root, in a clean checkout with no archive cache, run the following. Tested on Linux with Python 3.12.14 and the versions shown. Set up dependencies once. The checks themselves use no network.

```sh
cd investigations/toi-1338
python3 -m pip install numpy==2.5.5 scipy==1.18.1 matplotlib==3.11.2
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python3 verify.py
python3 verify.py --orbits
python3 figure.py
git diff --check
```

The optional `--orbits` requires g++ and compiles into a temporary directory. It checks all six projected minima, integrated times, each residual block for the early and all nine updated solutions (including the three zero-outer-mass comparisons), future centers and the December conditional predictions. Default replay refits all 14 TESS windows and alternatives, checks the held-out statistics, control counts and every LCO comparison, and checks the decision under deletions and nonlinear retries. It does not reacquire pixels, repeat a complete orbit optimization, or re-download comparison stars. Fonts and floating-point implementations may change rendered PNG bytes.

## Inputs to the figure and verifier

* `prediction.json.gz` is the [immutable pre-season evidence](https://github.com/EricHe98/astronomy-research/commit/3833fb606f4685665e689ebe4bab14ab8ba5657f). Its keys are calibration (fits, trials, field controls and stellar eclipse checks), rv (instrument code 0/1/2, BTJD, velocity and error in m/s, rejection flag), fits (training choices, parameters, normalized covariance, forecasts and component costs), refits (Sobol perturbations), no_outer and digests. Read via `score.load()`.
* `windows.npz` contains only reduced windows within ±0.81 d, named by sector plus `_sap` and `_pdc`. Rows are BTJD, flux, flux error, background (rates in electrons/s) and quality. For S3 these are alternative apertures. No finite corrected series exists in the S30 window. Timing fits use the same central 0.79 d each side as in the full sector.
* `test.json.gz` stores the later fits and controls, 10-sector coverage ledger, difference-image summaries, stellar residuals, refit retries, updated orbits and five reduced LCO time series. Ground rows contain BTJD, normalized flux and error, then the supplied covariate(s). Public files, tables and observing notes are indexed by ExoFOP file ID and SHA-256. Source files remain outside Git. TESS digests hash shapes and canonical little-endian float64 arrays, including times and flags. Compare science contents, not FITS creation dates.

The default verifier also prints the retrospective edge check. Read the two offsets as minutes from the published first and last contacts to the fitted half-depth transitions. Average them to remove symmetric ingress/egress offsets. A missing edge invalidates the average. The 18 variants measure sensitivity to choices, not sampling uncertainty.

## Archive rebuild

For a fresh online acquisition use a disposable clone. It writes ignored files to `../../data/cache/toi/`. Install `astropy`, `requests` and `pypdf==7.4.2` as well. Keep the original prediction file. The archive commands overwrite local derived test products, so first save a separate copy for comparison.

```sh
python3 obtain.py
python3 calibrate.py
python3 -c 'import json,obtain as o; (o.C/"rv.json").write_text(json.dumps(o.velocities()))'
python3 forecast.py
python3 -c 'from forecast import stress; stress()'
python3 -c 'from forecast import retry; from score import load; retry(load())'
python3 measure.py
python3 -c 'from forecast import future; future()'
python3 audit.py
python3 ground.py
python3 verify.py --orbits
python3 figure.py
```

Compare regenerated calibration and RV rows to the frozen inputs before interpreting differences. The dynamical replay deliberately reads those frozen rows. The fits and stress commands place numerical comparisons in the ignored cache. Run the future update after measurement because it reads the four new timings from test.json.gz. The initial scores printed during measurement use the frozen perturbations. The audit and verifier print the 192 converged fits. Re-running `measure.py` rewrites the test record, so follow with both audit and ground. Do not re-freeze after unsealing. The original forecast commit contains the pre-unsealing acquisition and decision code. The [amendment](https://github.com/EricHe98/astronomy-research/commit/7c3bc62a2d64c339bb1e9255310bfaf8410b4504) corrects long-sector coverage and adds a fourth shape. Reconstructing the earlier human decision to reserve observations requires the Git record.

## Provenance and conventions

TESS observations come from the [MAST TESS archive](https://archive.stsci.edu/missions-and-data/tess) for TIC 260128333 and the [MIT target lists](https://tess.mit.edu/observations/target-lists/). Use two-minute SPOC series when available, TESSCut for early full-frame images, and SPOC target pixels to compare the stellar eclipse and planet. Twenty-second measurements overlap the two-minute exposures and are not extra epochs. Wavelength, pixel size and extraction are shared across TESS seasons. NASA’s Science Mission Directorate funds TESS. The Space Telescope Science Institute operates MAST.

[ExoFOP](https://exofop.ipac.caltech.edu/tess/target.php?id=260128333) is operated by Caltech/IPAC under contract with NASA. LCO observations and reductions by Rick Schwarz and Chris Stockdale are independent of TESS. `ground.py` names the file IDs and retrieves each via `get_file.php?id=ID`. Archive timestamps are already barycentric. The ground kernel uses 90 s exposures and a slightly weaker quadratic limb-darkening law than TESS. Model comparisons profile site baselines and a shared nonnegative depth with block covariance, leaving the sign and magnitude of the result visible under changed detrending.

Standing et al. [Tables 3–5](https://arxiv.org/pdf/2301.10794) give BJD minus 2,400,000 and km/s. Remove flagged rows only. The dynamical state at BTJD 1300 uses the Jacobi element order in [Wang & Liu Table 2](https://arxiv.org/pdf/2404.18415). Positive z points toward us. The code applies first-order light travel, transverse Doppler and varying companion redshift, omits tides and relativistic precession as in the reference, and uses a sixth-order [Yoshida composition](https://doi.org/10.1016/0375-9601(90)90092-3). `python3 -c 'from forecast import check; check()'` compares the integration with SciPy DOP853. Steps of 0.12 d changed the standard test centers by under a second. The new fits use local numerical derivatives and correlated errors. Future windows extrapolate those fits without claiming calibrated coverage.
