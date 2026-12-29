# Reproduce J0526+5934

## Offline, starting at a clean clone

Run with Python 3.12 and the following packages installed. Network access is needed only to install missing dependencies or to rebuild from the public archives. Tested with NumPy 2.5.5, SciPy 1.18.1, pandas 3.1.2, Astropy 8.0.3, Matplotlib 3.11.2 and requests 2.x.

```sh
cd negative-results/j0526-inspiral
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 verify.py
python3 verify.py --extended --figure /tmp/j0526.png
```

The default command verifies the ledger and forecast hashes, control projections, five held-out forecasts, season deletions, larger integration, night rotations, field corrections, timing and physical fits, alternative orbits, sensitivity fits, velocity phases and plotted timing offsets. It uses the stored benchmark period candidates. The extended command also repeats the three blind ZTF searches, rebuilds the training predictions in memory, checks daily and cycle aliases, refits the separate-phase grid for all 32,768 seasonal flips and simulates 5,120 light curves. Allow several minutes. Neither command writes into the archive cache or replaces evidence. Use a single BLAS thread for small solves.

Compare the 46-point gains (48.585, 40.840, 47.516, 49.927, 45.493), the ground-only rate (−6.6535 ± 0.9772) and the counters in [evidence.json](evidence.json). The verifier checks numerical arrays, not identical graphic bytes across font renderers. For the weak Gaia-only deletion range allow 0.001 in rate units. For the nearly collinear outer-orbit coefficients check the predicted arrival to 0.02 s at 500 dates across the observed interval as well as fitted χ² and delay amplitude. The ground rate has no such exception. An external comparison can inspect the [frozen prediction file](predictions.json) directly at [547a84b](https://github.com/EricHe98/astronomy-research/tree/547a84bcbe71cc7029bd42420ea462dbadd5e9ee/investigations/j0526-inspiral).

## What is in the ledgers?

[timing.zip](timing.zip) contains reduced tables, with integer source and exposure identifiers. The raw FITS files, catalogue responses and literature downloads are outside Git.

| Member | Columns and units |
|---|---|
| train | Archive times are ZTF UTC start `mjd`, heliocentric `hjd` and Gaia `g_obs_time` in TCB days from MJD 55197. All 1,178 target ZTF records and 93 Gaia visits. `clean` is the selection. `id` is exposure or transit, `oid` sets the zero point. `t` is BJD(TDB) − 2400000.5, `exptime` seconds, `mag` and `magerr` magnitudes. Gaia `dt` and `wt` are comma-separated CCD offsets in seconds and normalized flux weights. `flagged` records bit 7. |
| J*-z | Benchmark ZTF series, with HJD cross-check residuals in seconds |
| J*-p | All four Pan-STARRS series. `obsTime` is MJD(TAI), `utc` is MJD(UTC), `t` as above. PSF and aperture fluxes and errors share their respective per-filter scale. `sep` is arcsec, filter IDs 1–5 mean grizy. |
| psf, ap | Comparison-star fractional residuals relative to that star on other dates, by object, image, filter and frame. The frame groups chips by integer imageID divided by 100. |
| external | Lin et al. velocities and Lijiang median-subtracted photometry, with BMJD(TDB), exposure seconds and errors in km/s or magnitudes. ULTRASPEC is a published epoch in [physics.py](physics.py). |
| sha256.json | Provenance hashes of original inputs to the reduction. Archive formatting and row order can change. |

In the JSON files, `v` contains epoch offset in seconds from BMJD 59000, period correction in ms to 1230.37467 s, rate in 10⁻¹² s/s, sine and cosine light delay in seconds and optional survey drift in seconds per Julian year. Free-phase fits fix the arbitrary epoch and fit sine and cosine amplitudes. Forecast `mu` appends the mean g/r first cosine, first sine and second cosine in magnitudes. `cov` includes fitted shape, timing and season terms. The extra 10 s transfer scatter is added when drawing. `future` and `oc` use seconds relative to a 1230.37467 s reference with a minimum 195 s before BMJD 59000. Compare the nearer brightness minimum modulo half a cycle. These are model comparisons, not exposure schedules.

Panel A uses inverse-variance bins after per-band centering, with the larger of nominal and clustered night errors. Panel B profiles a time translation of the ground fit with fixed waveform and baselines in three early groups split at BMJD 55700 and 56330, then in each ZTF season. Bars take the larger of the residual-scaled unit-χ² profile extent and delete-night scatter. These display points share nuisance parameters. The curves and their propagated one-error bands come directly from the individual observations. Panel C removes separate systemic velocities and divides by the exposure sinc for display. Panel D compares correlated refits. All numeric plot inputs come from the released ledgers and [figure.py](figure.py).

## Optional public-archive rebuild

Use a separate clone for a new snapshot. Raw responses cache under `data/cache/j0526` at repository root. [obtain.py](obtain.py) gives the exact cones, object IDs and columns for [ZTF DR24](https://irsa.ipac.caltech.edu/Missions/ztf.html), [Gaia DR4](https://gea.esac.esa.int/archive/) and [Pan-STARRS DR2](https://catalogs.mast.stsci.edu/panstarrs/). [physics.py](physics.py) checks both Lin et al. files against their [deposited checksums](https://doi.org/10.5281/zenodo.8074854). No keys are required.

```sh
python3 obtain.py controls
python3 calibrate.py
python3 obtain.py train
python3 prepare.py
python3 obtain.py early
python3 early.py
python3 verify.py --pack --extended
```

The last command deliberately rebuilds the reduced ZIP and compares against the tracked evidence. It also fetches the field and auxiliary datasets. A changed checksum requires inspecting the affected rows and raw provenance. Keep the published ledger for exact replay. Only after reviewing a deliberate new reduction would `python3 verify.py --write --figure timing.png` regenerate the evidence and plot. The write option is generation, not an independent check. The original forecast writer uses exclusive creation and cannot replace the sealed predictions.

ZTF dates use UTC start plus half an exposure at Palomar, cross-checked against archive heliocentric dates. [Pan-STARRS times](https://outerspace.stsci.edu/spaces/PANSTARRS/pages/298812205/PS1%2BFAQ%2B-%2BFrequently%2Basked%2Bquestions) are already midpoints in TAI at Haleakalā. Astropy adds the barycentric correction and converts to TDB. [Gaia G times](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry.html) are already barycentric in TCB, offset from JD 2455197.5. Convert the scale once. Integrate each 4.42 s CCD read at its own offset. The 40 s box is a sensitivity check only.

The default replay computes `ground_minima` in evidence.json. It solves for orbital phase equal to 337913/2 and 440578/2 cycles relative to the fitted pivot, at the same half-cycle labels for every rival. Time is BMJD(TDB) = BJD(TDB) − 2400000.5. The linear comparison has epoch BMJD 59000 − 195/86400 and period 1230.37467 s. The verifier checks the absolute timestamps to 0.02 s and independently recovers each residual from that linear clock. Quoted errors use the local fit plus season-deletion covariance for each fit. They exclude the spread across assumed rates, waveform models and outer periods. These minima mark the second harmonic alone, so compare them to a fitted harmonic phase, not the faintest exposure.
