# Reproduce the HAT-P-2 comparison

From a clean clone, use Python 3.12 with NumPy, SciPy, Astropy and Matplotlib. Linux replay used NumPy 2.5.5, SciPy 1.18.1, Astropy 8.0.3 and Matplotlib 3.11.2. Run from the repository root.

```sh
cd investigations/hat-p-2-tides
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
python3 verify.py
python3 verify.py --audit
python3 figure.py
git diff --check
```

No archive cache, internet, downloads or source-tree imports are needed. The first command after setup checks the packet hash and identities, blind benchmark frequencies, six sectors and all pooled fits, orbit deletions, empirical ranks, simultaneous bounds and the differential WFC3 reduction. The audit adds 768 control trials at each strength, frequency and phase checks, alternative windows, the temperature and tidal examples and the 729-template stress grid. The last Python command redraws `tides.png`. Font and rendering library versions can affect PNG bytes.

## What is in the packet

`photometry.npz` is compressed, read without pickle and pinned in `verify.py`. For each of 44 NASA TESS two-minute SPOC light curves, keys begin with `TIC_sector_`. The packet stores the MAST product basename, source-file SHA-256, and a metadata row in order of TIC, sector, camera, CCD, total rows, retained rows, CROWDSAP and FLFRCSAP. It includes two benchmark files, 36 field-star files and six HAT-P-2 files. The target’s 20 s products in sectors 78/79 overlap these visits and would supply no independent orbit. The 120 s integration has less than 0.1% attenuation at either frequency.

- Time is round((BJD TDB − 2458000) × 8640000) in 0.01 s ticks. Divide by 8640000 and add 1000 for BTJD. Each flux array is 10⁶ × (flux / sector median − 1). Use SPOC QUALITY = 0, valid time and finite positive PDCSAP. Target SAP uses those same rows. The primary fit adds no residual clipping. The default verifier also replays the retrospective periastron and planet-light checks in `hubble.py`. Transit masks and trend cuts run at replay time.
- `hst_time` is the individual extracted-spectrum date minus 2457000. `hst_id` stores exposure identifiers. The three sums contain common wavelengths 1.12–1.655 µm, split at 1.39 µm. The two SHA-256 strings refer to the compressed spectrum segment and clock cross-check segment of the published ZIP. For SPARS25, NSAMP 8, 512 subarray we approximate integration with the [161.302 s read span](https://hst-docs.stsci.edu/hpiom/chapter-12-wide-field-camera-3-wfc3/12-3-wfc3-ir-observing-mode/12-3-1-predefined-sample-sequences-for-multiaccum-mode). The differential check starts with extracted spectra. It does not reconstruct individual detector reads.

## Optional archive check

Install requests and run `python3 obtain.py` from this directory. This compares fresh extraction with the original packet without replacing it. It caches public inputs under the repository's ignored `data/cache/`. Start in a separate clone without that directory for a network replay. The downloader queries [MAST](https://mast.stsci.edu/) by TIC, selects unique 120 s SPOC light curves and verifies file identity and time standard. It requires byte-range support on the [Jacobs et al. release](https://doi.org/10.5281/zenodo.10996753). The central directory, two SHA-tagged segments and member CRCs identify the selected archive content. No notebook from the archive is executed. Source byte changes are reported separately from array comparisons.

To regenerate the packet separately, copy `obtain.py` into an otherwise empty study directory in a disposable clone and run `python3 obtain.py --write`. This refuses to overwrite an existing packet. Raw archive products do not belong in Git.

TESS observations were collected by NASA's Transiting Exoplanet Survey Satellite and processed by the Science Processing Operations Center. Funding for TESS is provided by the NASA Science Mission Directorate. MAST is operated by STScI for NASA. The Hubble WFC3 reductions belong to Jacobs et al., credited above and in the report.

## Recheck the published velocities

The default verifier includes [velocity.py](velocity.py). Run `python3 velocity.py` for just the spectroscopic comparison, or `python3 velocity.py --archive` with requests and network access to compare every [velocities.csv](velocities.csv) entry against the [VizieR copy of de Beurs et al. Table A.4](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/AJ/166/136/table4&-out.all&-out.max=unlimited). All 103 reduced observations retain the printed BJD minus 2450000, radial velocity, quoted error in m/s and instrument label. The program subtracts another 7000 days before using the optical ephemeris. No archive fallback or cache is used for the offline path. See the [velocity model](JOURNAL.md#retrospective-velocity-test).
