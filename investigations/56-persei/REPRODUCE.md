# Reproduce the 56 Persei test

## Offline

From the repository root, in a fresh Python 3.12 environment with the packages below already installed, run

```sh
cd investigations/56-persei
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python verify.py
python figure.py
```

Test environment (install once while online)

```sh
python -m pip install numpy==2.5.5 scipy==1.18.1 pandas==3.1.2 matplotlib==3.11.2 astropy==8.0.3 requests==2.34.2
```

On Windows set the three environment variables in PowerShell instead of using `export`. No archive cache, credentials, external data, network time conversion or working Git history required. Allow a few minutes on a laptop. The verifier prints the comparisons, including failures, then `PASS`. The figure command regenerates [orbit.png](orbit.png). The verifier checks fitted numbers with tolerances. Rendering can vary with fonts and library builds.

To enforce a socket block, the two Python commands above can be replaced by

```sh
python - <<'PY'
import runpy, sys
def guard(event, args):
    if event.startswith("socket.") and event != "socket.gethostname":
        raise RuntimeError(event)
sys.addaudithook(guard)
for file in ("verify.py", "figure.py"):
    runpy.run_path(file, run_name="__main__")
PY
```

## What the replay measures

- [positions.csv](positions.csv) contains all 50 DR4 crossings, split by time. Positions and uncertainties are in mas, scan angle in degrees, epochs in modified Julian days. A visit needs at least three eligible astrometric CCDs. The verifier reselects visits, refits the two standards and the target, and evaluates the original [prediction.json](prediction.json). `forecast.py` can separately rerun the original early search including constrained fits. It prints results and never rewrites the lock. Small changes in period or equivalent phase wraps can arise in ill-conditioned modes.
- `standards.csv.gz`, `rv-standards.csv.gz` and `field.csv.gz` hold crossing summaries and comparison velocities for the calibration. [field.csv](field.csv) identifies the 64 controls and their matching scores. `recovery.py` repeats the simulated relative-astrometry calibration. `orbit.py` solves linear sky terms at each orbital geometry. `physical.py` retains the original mass restrictions. `tilt.py` profiles the final physical models using smooth 3D rotations. [hip.csv](hip.csv) contains the optional Hipparcos scan test.
- `reference.npz` and `reserve.npz` contain small Hubble cutouts and per-frame arrays [MJD, exposure seconds, flattened 2 × 2 pixel-to-sky matrix in mas]. The verifier recomputes the 2001 position, tests empirical point-source recovery, and uses the four published astrometric measurements transcribed in `orbit.HST`. It cannot redo detector calibration or improve the distortion solution.
- [spectra.csv](spectra.csv) is the full 23-visit line ledger, including the published velocities (km/s), alternative single-template shift, inferred unsigned separation and predictions. `profiles.npz` contains the metal-line depressions on selected Gaia pixels (846 + 0.025 × pixel in nm) and ten sets of HERMES correlation profiles (solar autocorrelation, 2013, 2014, each on −130…+130 km/s). Fits, clocks, full day-permutation scans, model comparisons and empirical profile injections run offline. Reproducing the correlations, single shifts outside this wavelength mask, or CCD selection requires the archive.
- `light.csv.gz` contains the times, sector, spacecraft half, 30-minute bin, median SAP, PDCSAP, background and count. All model fits use the actual median time of each bin and equal bin weights. Each spectrum is treated as instantaneous over a multi-day orbit. No integration correction is applied for the short TESS bins. Bin averaging could blunt a sharp periastron feature.
- For other observing times, evaluate `abs(split.line(t, p))` for each row of `split.FROZEN` with `t` an array of barycentric TDB Julian dates minus 2,400,000.5. Each row contains period in days, eccentricity, periastron epoch in cycles relative to 57754, argument in radians and sum of velocity amplitudes. The nominal HERMES lock and figure footer use the listed archive MJD or midnight MJD directly. `verify.uncertainty` also converts UTC to TDB and applies the geocentric light-time correction with the built-in ephemeris. It changes the archived velocities by ≤0.06 km/s. For January use those corrected central values. The brackets use a day/year deletion and template grid or the catalogue ±1 marginal-error corners (period, epoch, eccentricity, argument, amplitudes varied together for the latter two K values). These are sensitivity examples. They do not include full covariances, alternative cycle counts or profile-model bias.

The narrowest visit (78622435253704180) has a flat minimum within one interpolation cell. Linux returned zero and Windows 0.313 km/s on an 8.7 km/s pixel grid. Only this visit can differ by that much. The verifier requires both widths below 0.5 km/s and the unsplit residual to agree within 10⁻¹⁰. Refitting the locally extracted widths with that value set to zero gives 16.80451 d (sum of squares ≈220). The main replay uses the archived measurement to preserve the original clock.

## Optional public archive rebuild

Run in a separate working copy from the same directory. The commands overwrite derived products in that copy. The Hipparcos distribution alone is about 350 MB. Network availability and archive revisions can affect this path.

```sh
python obtain.py standards field
python -c "import velocity, hubble; velocity.fetch('standards'); hubble.products(['1999','Jan03','Dec03','2012'], 'reference')"
python assemble.py
python verify.py
python figure.py
```

1. ESA [Gaia archive](https://gea.esac.esa.int/archive/) and [DR4 RVS data](https://arxiv.org/abs/2612.04042). The full ADQL comparison query and DataLink options are in `obtain.py`. Fetch all flags, then select explicitly. For source 172817599818083712 check `gaiadr4.gaia_source`, `nss_two_body_orbit` (SB2), `nss_masses` and `nss_acceleration_astro_supp` individually by source ID. The catalogue parameters and errors are transcribed in `split.py` and `aliases.py`. `assemble.py` rebuilds both partitions together, the RVS depressions, [TESS SPOC](https://archive.stsci.edu/missions-and-data/tess) sector summaries, 2001 cutouts, HERMES correlations and ESA Hipparcos-2 [Java solution](https://www.cosmos.esa.int/web/hipparcos/hipparcos-2) scans (HIP 20591, archive SHA-256 in `hip.py`).
2. NASA/ESA Hubble via [MAST](https://mast.stsci.edu/). `hubble.SETS` lists each calibrated WFPC2 c0m and WFC3 drc product, including GO 9072. `tides.FILES` gives the five SPOC light-curve stems for TIC 429102184. Gaia TCB days are converted to TDB, with the recorded barycentric correction for the astrometric visits. The BJD offset for TESS is 2,457,000. Hubble UTC dates and approximate Hipparcos Julian years suffice at decades-long periods.
3. [Mercator HERMES](https://mercatorvo.ster.kuleuven.be/hermes/q/web/form) public reduced spectra and the [MELCHIORS](https://royer.se/melchiors.html) Ganymede reference. `hermes.py` checks the two header identities and times and lists wavelength blocks within 4108–6800 Å. Interpolate on a 1 km/s logarithmic grid, normalize by a broad Gaussian continuum (90 grid steps), correlate with the solar reference and divide by its squared norm.
4. Raw products stay under the ignored repository cache. Use of Gaia data is credited to ESA and Gaia DPAC, Hubble and TESS to their teams and MAST, and HERMES to the Mercator telescope, KU Leuven, instrument consortium, archive and observers. This replay does not reprocess raw satellite telemetry or ground detector frames.
