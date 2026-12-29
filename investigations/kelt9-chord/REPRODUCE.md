# Replay the KELT-9 b transit-width test

From the repository root with Python 3.12 and the listed packages available, no archive cache is needed. Linux reference environment used Python 3.12.14, NumPy 2.5.5, SciPy 1.18.1 and Matplotlib 3.11.2.

```sh
cd investigations/kelt9-chord
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python3 verify.py
python3 verify.py --audit
python3 figure.py
git diff --check
```

The first verification command refits all events and all controls, checks their dispositions, repeats the baseline and occultation tests and scores the stored injection recoveries. The audit also regenerates every planted series from the 23 input light curves, runs the physical simulations, checks the two predictions and prints all five trajectory scores. Expected endpoint shift −2.693 ± 0.684 min and fixed-path RMS 0.347 min. Figure rendering can differ across fonts and library versions. Only `verify.py --write` deliberately replaces the two derived CSVs. Verification never rewrites them.

## What the files contain

- [manifest.csv](manifest.csv) identifies each SPOC file, camera, CCD, cadence, on-target flux fraction, time limits, total and surviving rows. K is KELT-9, F its faster cadence, T is TOI-1518 and H is HAT-P-7. Science SHA-256 covers the complete TIME, SAP_FLUX, PDCSAP_FLUX and QUALITY arrays in that order, including rejected samples, canonical NaNs and little-endian float64.
- [series.npz](series.npz) holds the selected measurements. Each key combines tag and decimal sector number. Three signed int32 rows store successive time differences in ms (initial zero relative to start_btjd), then SAP and PDCSAP in tenths of a part per million relative to each good-sector median. Mid-exposure times are BTJD, BJD TDB minus 2457000. Fits average across nominal 120 s or 20 s cadence windows. No raw FITS in Git.
- [events.csv](events.csv) includes every search window crossing the data span, including missed events. Cycle and predicted center reference the linear clocks in [edges.py](edges.py). Each flux treatment has width, midpoint residual, then entry and exit outward offsets and half-lengths in minutes, local step and residual RMS in ppm. Positive outward means earlier entry or later exit. Width is nominal separation plus those offsets. Empty fields mean insufficient timestamp coverage.
- [injections.csv](injections.csv) gives the imposed annual rate, phase in percent of an orbit, eligible crossings, signed 2024 minus 2019 changes and working errors in minutes, both-sector check and wider-bound result. [physics.py](physics.py) includes the printed spectroscopic table values and physical alternatives. The figure uses the same first-reduction numbers with asymmetric errors from Table 1.

## Optional public archive replay

Add Astropy 8.0.3 and requests 2.34.2. In the same directory run

```sh
python3 obtain.py all
python3 obtain.py published
```

The first fetches the exact [MAST TESS products](https://archive.stsci.edu/missions-and-data/tess), validates FITS identities and compares the rebuilt manifest and arrays with the committed measurements. The second reads all ten historical single-sector SPOC Data Validation XML files listed in [obtain.py](obtain.py) and prints the first planet’s all-transits duration and formal uncertainty in minutes. These XML reports are a retrospective literature comparison and are unnecessary for testing the photometry. Both commands cache only in `../../data/cache/k9/`. Updated archive files can fail the digest check and should be compared as a new reduction.

For the original order run `obtain.py controls`, then `stats.py controls`, then the same pair with `early`, followed by `physics.py` and finally the full retrieval. Use Python 3 for each script. The earlier code and design are recorded in commits f335915, d372c5b and cfd6b13. The final fetcher corrects the separator in the 20 s product names. The six-sector split itself is unchanged.

Data credit goes to the NASA TESS mission, the Science Processing Operations Center and the Mikulski Archive for Space Telescopes at STScI. The TESS mission is funded by NASA’s Science Mission Directorate.

## Infrared replay

The offline commands also verify the three signed track projections, common-shift calibration and laboratory-frame velocities. `--audit` adds time blocks, leave-one-line-out fits, alternate baselines, exposure integration, weaker injections and the pulse plus atmosphere comparison. The latter is `july_joint` in [shadow.py](shadow.py). The output gives speed (km/s), slope (km/s per hour), gain over the atmospheric fit and the best gain at 23 km/s. `figure.py` redraws both [chord.png](chord.png) and [shadow.png](shadow.png). For just the infrared result, run `python3 -c "import shadow; shadow.verify(audit=True)"`.

[shadow.npz](shadow.npz) stores three date prefixes. For each, `ids` gives SPIRou polarization sequence numbers, `btjd` the APERO BJDFWCEN value minus 2457000, `t` hours from the nearest 1162.09128 + 1.48111916 × cycle, `yr` years since 15 June 2019 and `berv` the barycentric correction in km/s. The released Stokes I spectra already have this correction. `profiles` and `skip7` are mean-subtracted line stacks on `V` (barycentric km/s), before velocity filtering. `L` lists the selected vacuum wavelength, depth, zero-based order and squared S/N. The 3 × 3 `injection` gives each planted track’s response under each filter, in ppm, ordered outward, fixed and reversed. `w` and `f` hold the common vacuum wavelength grid (nm) and normalized carbon-region flux. The complete science packet is under 0.5 MB.

**Optional full archive audit.** With Astropy and requests installed, run `python3 spirou.py` in this directory. It retrieves [Lavail’s public tarball](https://doi.org/10.5281/zenodo.21806418) and the [BOSZ 2024 grid](https://archive.stsci.edu/hlsp/bosz) into the ignored cache. Allow about 10 GB for download and expansion. SHA-256 is checked before reading individual spectra. The code accepts only the expected dates, counts and numeric file names. It rebuilds all 98 projections, synthetic responses and carbon cutouts and compares against the shipped arrays. Only `python3 spirou.py --write` replaces the packet. No scripts bundled in the archive are used.

For the method history, `git show 35154a3:investigations/kelt9-chord/spirou.py | sha256sum` in a full clone recovers the hash recorded before July scoring. That historical version lacks the empty-order guard. Run the current version for the archive replay.

On a raw rebuild, `check_frame` independently transforms the UTC flux-weighted MJD at CFHT into barycentric time and radial-velocity correction using Astropy, without downloading Earth-orientation updates. Across 98 sequences the largest differences from the headers were 0.00073 s and 0.00020 km/s. The shift of the native order-7 wavelength grid against that correction has slopes 1.0001, 1.0020 and 0.9980. Applying the correction a second time would be an error. This verifies the sign and time conventions, not the absolute stellar velocity.
