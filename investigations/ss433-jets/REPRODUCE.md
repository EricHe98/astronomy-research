# Replay the SS 433 line-pair comparison

## From a clean clone without network access

Install NumPy and SciPy before disconnecting. Matplotlib is needed only for the figure. Reference environment on Windows used Python 3.12.14, NumPy 2.5.5, SciPy 1.18.1 and Matplotlib 3.11.2. Run from the repository root, without Python's `-O` option.

```sh
python investigations/ss433-jets/verify.py
python investigations/ss433-jets/figure.py
git diff --check
```

The first command opens the bundled 1.2 MB archive, verifies its SHA-256, checks all 34 stored predictions and all 366 line-search rows, replays the five benchmarks and 1,200 injections, and prints both failures and the retrospective profile comparison. Expect three groups, rank 1/6, one locally retained night, then three retrospective matches. The second command writes [jets.png](jets.png) next to the script. Fonts and renderer versions can change PNG bytes.

- [optical.csv](optical.csv) records both 2018 Hα forecasts per night, rejected rows included. The fixed comparison subtracts the measured pair midpoint and adds γ₀ − 1 to each redshift, preserving the observed splitting. Predicted wavelengths use the air laboratory values on the barycentric scale.
- [lines.csv](lines.csv) contains the highest peak of each independent search. `low/high` means sorted by predicted redshift. `initial` uses the original ±0.025 search. `wide` and `local` are the second optical and optical-centered infrared checks. `independent` gives the wider infrared search without a measured optical seed, defined retrospectively. `pass` applies to a single row, before requiring two branches and agreement. `nan` indicates no positive maximum. Height is relative to local continuum, width is Gaussian σ, coverage is retained squared template weight, rival is the next score beyond 1,600 km/s divided by the winner (0 if absent). Score is the positive, continuum-projected template product divided by template norm. It is not noise normalized.
- In [spectra.npz](spectra.npz), `MJD_ARM` contains binned flux and approximate standard error in 10⁻¹⁵ erg cm⁻² s⁻¹ Å⁻¹, then contributing pixel count. `MJD_ARM_meta` holds ESO product ID, original download SHA-256, programme, processing version, observation-span midpoint MJD UTC, barycentric correction in km/s, exposure seconds, resolving power and science-array SHA-256. Rebuild the topocentric air wavelength axis in nm with `obtain.grid(arm)`. Multiply by 1 + correction / c to compare against the laboratory line. The search uses the errors to reject poor bins. Its empirical uncertainty budget comes from other spectra, injections and profile changes.
- [jet.py](jet.py) implements the local search and masks. [calibrate.py](calibrate.py) replays calibration. [optical.py](optical.py) checks the initial forecasts. [transfer.py](transfer.py) applies the two decision rules. [profiles.py](profiles.py) fits competing profiles and computes their reflected overlap. [checks.py](checks.py) tests splits, stationary features and helium. The exact zoom intervals and trial centers are in the code.

## Rebuild from the public archive

Install Requests, pandas and Astropy (tested with 2.34.2, 3.1.2 and 8.0.3 respectively). With network access, run the following from the root.

```sh
python investigations/ss433-jets/obtain.py
```

[obtain.py](obtain.py) queries [ESO ObsCore](https://archive.eso.org/tap_obs/) and downloads the 66 public Phase 3 spectra, one per arm per night, into ignored `data/cache/ss433`. The roster requires SS 433 before MJD 58400 in the supplied box, verifies the two programme IDs and checks pointing and time. The file service writes a processing timestamp on retrieval. The archive replay therefore checks the SHA-256 of WAVE, FLUX, ERR and QUAL concatenated as little-endian float64, metadata and binned arrays. Only if the bundle is absent will the script write one. Keep the original for offline checks against its byte hash and the original receipt hashes in the optical ledger.

Use only QUAL = 0 samples with positive error, require at least two pixels and 60% of the available samples in each 80 km/s bin, and store the median. The error is 1.2533 times the larger of the robust scatter and median pipeline error divided by √N. No independent re-reduction of raw detector frames, telluric standard division, extinction correction or absolute luminosity fit. See the [ESO release description](https://www.eso.org/sci/observing/phase3/data_releases/xshooter_echelle_v1.2.pdf). Credit ESO, programmes 099.D-0666(B) and 0101.D-0696(A), and the X-shooter teams.
