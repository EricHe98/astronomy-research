# Reproduce the GX 301−2 comparison

## Offline

Use Python 3.12 with NumPy, SciPy, Astropy and Matplotlib. No FITS files, network, cache, browser or access keys are needed. From a clean checkout with those packages installed run

```sh
cd investigations/fast-orbit
python3 verify.py
python3 figure.py
```

Set `OPENBLAS_NUM_THREADS=1` and `OMP_NUM_THREADS=1` before starting to avoid threading overhead in the small fits. The equivalent PowerShell commands are `$env:OPENBLAS_NUM_THREADS='1'` and `$env:OMP_NUM_THREADS='1'`. The scripts also work by path from the root. The verifier checks every stored array by SHA-256, regenerates the Vela control, fits, predictions, calibration tests, deletion uncertainties, model variants and spin comparison. The figure reads the same arrays and writes [motion.png](motion.png). Font rendering may vary. A development environment used Python 3.12, NumPy 2.5.5, SciPy 1.18.1, Astropy 8.0.3 and Matplotlib 3.11.2.

For a short independent check from this directory, this prints the late costs with the supplied clock, then with the early Swift clock, and the before-and-after derivative bins. All six cost comparisons reuse the same later pulse measurements.

```python
from verify import data
from alternatives import spin_clock, spin_steps, held
from flares import Days
x, r, sw, *_ = data()
p, lag = spin_clock(Days(sw[sw[:, 0] <= 59927]))
print(held(x, r, sw).sum(axis=1).reshape(-1, 2))
print(spin_steps(r, p, lag=lag))
```

Expected first row about 1842.19 and 1273.11. The five derivative rows give bin center in days, pair count, orbit count, archived mean and its orbit error, then re-timed mean and error in 10⁻¹³ Hz/s. [alternatives.py](alternatives.py) contains the independent clock and stream rival. [velocity.py](velocity.py) applies the two different binary corrections. [stress.py](stress.py) and [blocks.py](blocks.py) contain the nuisance models and block errors. [forecast.py](forecast.py) and [flares.py](flares.py) compute the two scores. [calibrate.py](calibrate.py) contains the injections.

## Numerical inputs

[series.npz](series.npz) holds reduced numerical columns, readable with `numpy.load(..., allow_pickle=False)`. No event files or pulse-profile arrays are needed.

| Array | Shape | Columns in order |
|---|---:|---|
| early, late | 2,571 × 11 and 437 × 11 | Pulse emission MJD, frequency and formal error in µHz, duration in days, average applied line-of-sight velocity divided by c reconstructed from the header orbit, 0 for BATSE or 1 for GBM, pulsed flux or amplitude and its error in native units, barycentric delay minus header prediction in seconds (zero placeholder for BATSE), stop and start MJD |
| swift | 6,979 × 3 | Local MJD + half-day convention, 15–50 keV counts cm⁻² s⁻¹ and error |
| eclipse | 6,598 × 2 | Vela X-1 Swift time and rate |
| control | 2,230 × 4 | Vela GBM emission MJD, frequency and error in µHz, duration in days |

BATSE MEANTIME is binary-corrected barycentric TDB in truncated Julian days, shifted by 40,000 to MJD. Its exposure boundaries are UTC. GBM supplies PSRTIME and BARYTIME in MJD and TSTART/TSTOP in spacecraft TT. The main model uses the corrected pulse epoch plus or minus half the span. Timing differences below the resolution of those spans are not precision pulse arrivals. Swift's daily TIME column is integer MJD with TIMEPIXR 0.5 and TIMEREF LOCAL. We used TIME + 0.5 consistently. Shifting all its time labels by half a day shifts the reported absolute lag. The learned profile absorbs a constant offset. We do not use that absolute lag to date INTEGRAL periastron.

Split Fermi by whether **TSTOP** exceeds MJD 59927 (14 December 2022). The first later interval straddles the date. The later fit drops its three-record boundary piece and the two-record final one. BATSE and early GBM train on 2,567 points. The full fit joins the split piece, so 3,002 survive rather than 2,567 + 432. Swift segments are partitioned before the 24-day cut. The all-years recurrence fit rejoins them and uses 6,838 days in 178 segments. Missing and nondetected pulse intervals carry no imputed frequency. Missing low-flux observations can affect phase coverage.

## Optional archive comparison

Install `requests` as well and run `python3 obtain.py`. It downloads the five FITS products to the ignored repository folder `data/cache/fast-orbit/`, checks orbital conventions, prints file hashes and compares the overlapping array prefixes to the frozen values. Later observations can append rows. Reprocessing or replacing old rows can fail the comparison even if the scientific result is unaffected. Use a separate clean checkout for a fresh server check. `python3 obtain.py --snapshot` writes the candidate series to the cache only. Neither command overwrites the evidence. Raw-to-reduced selection and checks of rejected rows and headers require these archives.

| Public input on 29 December 2026 | SHA-256 of downloaded bytes |
|---|---|
| [BATSE GX](https://gammaray.nsstc.nasa.gov/gbm/science/pulsars/batse_lightcurves/gx301m2_batse_psr_hist.fits.gz) | `b6694e62faaac326b454c414efaa1474b2356900f5a40e707cbb7fefc66ad933` |
| [GBM GX](https://gammaray.nsstc.nasa.gov/gbm/science/pulsars/lightcurves/gx301m2.fits.gz) | `b0e60caf778f3ea1832d73473bda84f604a1c3669f5bdf5ee53a995aec649c19` |
| [GBM Vela](https://gammaray.nsstc.nasa.gov/gbm/science/pulsars/lightcurves/velax1.fits.gz) | `d0ed0c46824c4853510a94e1a54a840f47d96e4e18472a8758266142a91a1090` |
| [Swift GX](https://swift.gsfc.nasa.gov/results/transients/GX301-2.lc.fits) | `6dce18f2860300e6a755a5d64f3aafc83b2ab93ddf9c1c4b7523f42d2ea5a336` |
| [Swift Vela](https://swift.gsfc.nasa.gov/results/transients/VelaX-1.lc.fits) | `dc412a4a5e216d3652f216c6f698bb09b40a2b541a8e511b81e972ba609427c2` |

Credit the NASA Marshall BATSE and GBM Pulsar Projects, the Swift/BAT transient monitor team and the instrumental methods of [Malacaria et al. 2020](https://doi.org/10.3847/1538-4357/ab855c) and [Krimm et al. 2013](https://arxiv.org/abs/1309.0755). The MAXI follow-up has no data in this snapshot and is excluded throughout.
