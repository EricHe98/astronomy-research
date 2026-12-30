# Replaying the Kepler-9 comparison

## Offline

From the repository root, using a local Python with NumPy, SciPy and Matplotlib installed, run

```sh
cd investigations/kepler-9
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python3 verify.py
python3 figure.py
python3 verify.py --inject
```

The first command after setup refits the Kepler and ground photometry, compares the 31 pairs of orbital solutions, propagates the two main orbits independently with adaptive SciPy DOP853, tests held-out quarters, replays TESS scores and reads the saved injection results. The figure command writes [crossings.png](crossings.png). The optional last command additionally refits 12,160 synthetic transits in archived stellar backgrounds. No archive, compiler or network is needed for these three commands. Tested with Python 3.12.14, NumPy 2.5.5, SciPy 1.18.1 and Matplotlib 3.11.2. In PowerShell use `$env:OPENBLAS_NUM_THREADS='1'` and analogous variables and invoke your Python executable.

To regenerate **all** optimizer endpoints, mass profiles, the 512 local forecasts and the injection fits offline, run `python3 refit.py` in the same directory on Linux with g++ and C++17 support. This overwrites the two orbital/Kepler bundles. Follow with the three commands above. Use a disposable clone for rebuilds. Expect optimizer stopping diagnostics and the last digits of propagated times to vary by platform. The scientific comparisons use tolerances. Do not run before preparing the data if you removed the tracked inputs.

## Where each number comes from

- [prediction.csv](prediction.csv) stores Freudenthal et al. [Fig. 5 and Table A.1](https://arxiv.org/pdf/1807.00007v1). The early epochs have **approximate linear times** to sample the figure and zero as an error placeholder. They are never timing measurements. The later epochs are the selected TESS windows. [modes.csv](modes.csv) is the 40 printed starts from [Jin et al., Tables 3–4](https://arxiv.org/pdf/2604.09268v2).
- `kepler.npz` contains `events` (planet 0/1 for b/c, one-based epoch, quarter, finder center, coverage flag, point count), `points` (zero-based event row, hours relative to finder, relative flux in parts per thousand), and `short` with the same columns after averaging five consecutive short exposures. `noise` has quarter and 36 consecutive off-event fluxes in parts per thousand. `recovery` gives fitted width and formal error in hours by event, injected branch and realization.
- To export individual measurements, run `python3 -c "import numpy as np,verify; np.savetxt('transits.csv',verify.data()[0],delimiter=',',header='planet,epoch,quarter,BJD_TDB_minus_2450000,T14_h,center_se_h,T14_se_h,depth_scale,rms_ppt')"`. Local errors exclude the added variance floors. Panel B aggregates these by quarter.
- `external.npz` stores all 9,567 rows of [J/A+A/618/A41](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/A+A/618/A41) with BJD TDB, normalized flux, scaled error and supplied detrending terms. The source file stems are the array keys. `wang` gives site (0 Xuyi, 1 Nanshan), relative hours and flux from [Fig. 2](https://arxiv.org/pdf/1712.06297v1). The x-axis has 345.6 plot units per 10.4 hours. The inverted magnitude axis has 26.4 units per 0.01 mag.
- `external.npz:tess` gives epoch, sector, alternate-aperture flag, eligibility, cadence in hours, scatter in parts per thousand, hours relative to forecast and relative flux in parts per thousand. For these selected events the epoch alone identifies the planet. `calibration.npz` stores per-epoch improvements over no dip for empty/constant/forecast trials × 384 draws × two templates, plus noise and number of available background placements. Rebuilding TESS injections needs the original out-of-event curves.
- `orbits.npz:variants` is indexed by `verify.LABELS`, then branch (0 opposite sides, 1 same side). Each row is branch, stellar radius in au, timing and width costs, then the 13 orbital elements. `sky` follows the same order with 375 b and 187 c rows giving planet, BJD TDB minus 2450000, projected radius in au and speed in au/day. `search` records start index, function calls, optimality diagnostic, two costs and elements. `mass` begins with branch and fixed b mass in place of start index. `draws` holds predicted centers and hours for c epochs 168–175, by branch and realization.

## Orbit conventions and uncertainty

The elements are b mass, period, eccentricity, inclination, argument of pericenter, mean anomaly, then the same six for c with the relative node inserted before c's argument of pericenter. Use Earth masses, days and degrees at assumed BJD TDB 2454969.305. The first node is zero and the line of sight is +z. Use Jacobi initial conditions and the outer effective mass in [TTVFast](https://github.com/kdeck/TTVFast/blob/master/c_version/TTVFast.c), then integrate the astrocentric Newtonian equations. The printed relative-node column initializes Ωc here. Its sign and the epoch are working reconstruction choices. The sign with smaller timing discrepancies does not give an exact replay of the authors' costs. Refit the periods and mean anomalies first, then release all 13 elements, imposing the bounds encoded in [refit.py](refit.py). Use the long-cadence time and duration errors separately. The local mass scan fixes b's mass and releases the other 12 quantities.

The solver searches for minima of projected separation with the planet in front. The first-to-last duration is twice the half chord at radius R★ + Rp divided by the instantaneous sky speed. It neglects curvature within an event, finite light travel time, tides, relativity, the small inner planet and any other companion. We use the SciPy DOP853 coefficients with a fixed 0.62-day step and local Newton refinement, then 0.32 days for saved trajectories. Recomputing costs at the finer step changes them by less than 0.001. The adaptive check shares the initial elements and equations but uses a different step controller and event finder. The maximum center difference through the 2027 interval is under 0.2 s.

For each branch, compute the local Jacobian of all weighted residuals by central differences, invert via the singular values and draw 256 correlated Gaussian displacements without reducing the errors for low χ². Propagate by direct integration at step 0.50 days. These are local curvature sensitivities at fixed stellar assumptions. Dotted lines span all full-baseline refits including quarter deletions, excluding the early-only and late-only fits. The additional quarter jackknife scale is √(16/17 × sum of squared deviations from the deletion mean). No model averaging or conversion of a cost to odds.

## Rebuild from public archives

Use the same environment with Astropy 8.0.3, requests 2.34.2 and pypdf 7.4.2. Run `python3 gather.py`, **then** `python3 refit.py`, then the offline checks. Keep the tracked prediction table in place for imports. The archive command reconstructs the light-curve files, both literature tables and the TESS simulations. It writes raw products only under `../../data/cache/kepler-9/`. Delete no tracked evidence to start. The temporary bundle from `gather.py` lacks the injection fits until the refit runs.

- [Kepler at MAST](https://archive.stsci.edu/missions-and-data/kepler) via STScI public S3, target 003323887, 17 long and 32 short files. Use pipeline-corrected flux, finite times and zero quality flags. Cadence durations are nominal, including readout.
- [TESS](https://archive.stsci.edu/missions-and-data/tess) TIC 120571842. [tess.py](tess.py) pins the SPOC products and QLP v01 filenames and queries TESSCut for 11-pixel square cutouts. Alternate apertures use a truncated Gaussian and the first six components of surrounding pixels outside 2.5 pixels. Fit them away from predicted centers. Use the computed flux arrays for replay because generated cutout headers can change.
- The [VizieR light curves](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/A+A/618/A41), published tables and vector plots are parsed in [gather.py](gather.py) and [obtain.py](obtain.py). Use the pinned preprint versions for plot extraction. NASA's Kepler and TESS teams, the SPOC and QLP teams, MAST, KOINet, CDS and the cited investigators supplied the data and published predictions.
