# Reproducing the Kepler-1658 velocity experiment

## Offline from a clean clone

Use Python 3.12 with NumPy, SciPy, pandas and Matplotlib. The offline path reads the cross products and the ledger shipped here. No login, archived FITS, network or persistent cache is needed.

```sh
cd investigations/hidden-binary
python3 verify.py
python3 figure.py
```

The reference environment used Python 3.12.14, NumPy 2.5.5, SciPy 1.18.1, pandas 3.1.2 and Matplotlib 3.11.2. A single BLAS thread is recommended. The figure is derived from the same arrays. Rasterization can vary with the font stack.

- [products.csv](products.csv) gives every primary input in extraction order. `4` denotes KOI-4 in both archives. The relative paths use [NEID](https://neid.ipac.caltech.edu/) and [SDSS DR17](https://www.sdss4.org/dr17/irspec/spectro_data/). Archive MD5s are transfer checks provided by IPAC. SDSS identities are checked against the FITS headers. Keep the target's 11 infrared visits separate from the controls.
- `controls.npz` holds the two known pairs' one-dimensional correlations and metadata, three standard-star checks, and sufficient statistics for ten same-plate stars (indices 0–9 in ledger order) and WASP-12 (10). The additive arrays `a` are the response of the fitted template to a different injected spectrum, with the same projection operators. They permit replay at any injected strength on that track.
- `neid.npz` and `apogee.npz` contain the target's three bands for each template. Visits are sorted by BJD. Columns are BJD TDB, barycentric velocity correction in km/s, archived exposure field in seconds, pipeline optical CCF velocity (absent for infrared), median inverse normalized noise and usable grid count. APOGEE EXPTIME is per dither position. `primary` gives the broad line correlations on −240…240 km/s. For each variant and band, `n` is the visit by velocity array of centered template dot products, `g` the packed lower triangle of the template Gram matrix, and `w` the visit weights. The trial velocities are −140…140 km/s in steps of 2. A fixed template at any velocity is exactly degenerate with the stationary spectrum.
- The `-rivals.npz` files hold the three-component normal equations at the measured track (data, moving cool spectrum, moving hot spectrum), surface-flux ratios and apparent A velocities after subtraction. These test a specified spot contrast. An arbitrary new spot spectrum or a different wavelength mask needs the online path.
- `opposite.npz` stores the same cross products after subtracting the IR model of B, for a 3,300 K spectrum of C. `sensitivity.npz` stores the real-star refit summaries and the summed pairwise numerator and power grids by infrared band. Rebuilding those cross products and the real-star summaries requires the input spectra.
- [velocities.csv](velocities.csv) is checked against the outputs. `B_conditional_peak_kms` is a noisy diagnostic, not an independent input RV. For each night, subtract the average of the other nights, restore their modeled moving spectrum from a fit excluding this night, and take the strongest velocity peak from −90 to +44 km/s. A weak epoch can pick an unrelated peak. Panel C/D colors omit the restoration entirely. `omit_K_kms` and `omit_exceed_999` use all other nights. `verify.py --write` intentionally refreshes the table.

## Rebuild from the archives

Add Astropy (tested with 8.0.3) and requests. Set aside about 7 GB including temporary files, more if keeping two runs. Start in a fresh checkout with an empty ignored `data/cache/hidden-binary/`. The aligned arrays are a speed cache, not a source of record. Start fresh if changing the masks, models or inputs.

```sh
python3 obtain.py models benchmark field template control
python3 calibrate.py
python3 obtain.py optical
python3 science.py NEID
python3 -c "from assess import evaluate; evaluate('NEID')"
# Compare the optical track to the recorded prediction before proceeding.
python3 obtain.py reserve
python3 science.py APOGEE
python3 -c "from rivals import diagnostics; diagnostics('NEID'); diagnostics('APOGEE')"
python3 -c "from rivals import third; third()"
python3 sensitivity.py
python3 verify.py
python3 figure.py
```

For the public optical inventory query `neidl2` at the [NEID TAP endpoint](https://neid.ipac.caltech.edu/TAP/) by `qobject = 'Gaia DR2 2052194374009877376'`. Cross-check `qrad` from 294.31 to 294.40 and `qdecd` from 38.89 to 39.01. The standard-star ledger fixes the selected low-airmass visits. For infrared visits query [VizieR III/286/allvis](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=III/286/allvis) within 8 arcsec of each target, checking the 2MASS identifier and telescope. Field controls come from the same three plates. Solar-metallicity templates use the [Göttingen grid](https://phoenix.astro.physik.uni-goettingen.de/). Spectra and calibration products remain in the archive cache.

Use the [NEID BJD and correction](https://neid.ipac.caltech.edu/docs/NEID-DRP/dataformat.html) medians over the selected orders. APOGEE [JD-MID](https://www.sdss4.org/dr17/irspec/use-radial-velocities/) is the exposure-weighted visit midpoint, treated as UTC at Apache Point and converted to barycentric TDB using the header coordinates. A minute of clock error shifts a 27 km/s sine by at most 0.031 km/s. Motion during a roughly two-hour visit can span 3.7 km/s near eclipse, small against a 13 km/s resolution element. We use the central velocity. This is not a precision eclipse-timing analysis.
