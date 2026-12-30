# Reproduce the Egg Nebula comparison

Use Python 3.12. From this directory in a clean checkout, install the analysis dependencies once. The replay itself needs no network, archive credentials or cache.

```sh
python -m pip install numpy==2.5.5 scipy==1.18.1 pandas==3.1.2 matplotlib==3.11.2
python verify.py
python figure.py
```

The same two scripts can run from the repository root with the prefix `investigations/egg-nebula/`. The figure script rebuilds [rings.png](rings.png) beside the scripts. Font or renderer versions can change the PNG. The verifier checks numbers before rounding and every row of [sectors.csv](sectors.csv). It does not write new reference values unless given `--write`. Run each script in a fresh process. Allow a minute on a laptop.

## What the offline path actually tests

- [profiles.npz](profiles.npz) contains derived angular profiles, not the original frames. Keys `m02`, `m16`, `m14`, `m24`, `mhr`, `m09` and `mshort` store sector medians over all, alternating even and alternating odd rays. Axes are aggregation, 36 sectors centered at 5° to 355° east of north and 851 radii from 4″ to 21″ in 0.02″ steps. Intensities retain archive units and analyzer throughputs. Do not compare absolute brightness. Corresponding `c` arrays give finite fractions for the four bands. Keys starting with `a` plus year and index give individual analyzer profiles in POL0V, POL60V, POL120V order.
- [tracks.py](tracks.py) and [measure.py](measure.py) define the frozen estimator. [calibration.py](calibration.py) applies it to the reduced profiles, tests the nuisance models and simulates recovery with seeds 2690 and 2702. The nominal shifts computed from the packed profiles must agree with those from the full rays. The archive also contains paired geometry-variant shifts, acceptance flags and labels, measured lobe offsets, two contrast-enhanced display maps, small-field translations and center sensitivities. Changing masks or image registration beyond those variants requires the archive.
- [stars.csv](stars.csv) lists all common held-star matches. Positions x,y are arcseconds east and north of the field origin at J2016.0. Predicted (u,v) and measured (east,north) displacements are in mas. Reuse of the same stars across pairs is intentional. The verifier refits residual distortions including single-star deletions. It does not redetect the stars offline.
- In [sectors.csv](sectors.csv), `low` is the inner radius in arcseconds, `pa` the position angle, `off` the folded angle from the nearer pole, `cov` the lower epoch coverage, `q` the early structure index, `cc` the peak grid correlation, `dx_mas` the interpolated shift and `speed` its annual rate. Both directions carry the same `axis`, `zone`, `valid` and `paired_rate`. Count each pair once. Invalid rows retain their measurements. `valid` does not mean the band qualifies for the latitude comparison.

## Rebuild from public products

Use a separate checkout. This path writes derived files and needs internet, several GB of disk and sufficient RAM for drizzled images. The raw cache is under the repository’s ignored `data/cache/egg-nebula/`. Use one BLAS thread where possible.

```sh
python -m pip install astropy==8.0.3 requests==2.34.2
python obtain.py 02 16 14 24 09 hr
python register.py 02 16 14 24
python reduce.py
git diff -- products.csv
python verify.py
python figure.py
```

[products.csv](products.csv) gives the MAST filenames, programme IDs, starts (MJD UTC), exposure seconds, science-extension ORIENTAT in degrees, filters and SHA-256 of the downloaded files. Compare it **before** interpreting a rebuild. FITS packaging or reprocessing may change hashes. Do not replace a failed reference to make a test pass. [obtain.py](obtain.py) also contains the exact Gaia DR3 TAP query (732 field sources at analysis). [register.py](register.py) matches and resamples the wide fields to 0.04″. It uses linear interpolation to check coverage for a cubic resample. The enlarged mask is a boundary sensitivity. Gaia proper motions are propagated linearly. Differential parallax and color residuals enter the empirical error budget.

[reduce.py](reduce.py) measures the 2002 ACS/HRC and 2009 WFC3/UVIS small fields separately. Do not pass them to the wide-field affine solver. To inspect the original training computation run `python measure.py 02 16` after registration, then `python measure.py 14 24` for the other pair. Times are the representative product starts in [tracks.py](tracks.py) with a 365.25 d year. Fractions of a day within an analyzer triplet have negligible leverage here.

Data credit to NASA, ESA and STScI, the [MAST Hubble archive](https://archive.stsci.edu/missions-and-data/hst), HST teams 9463, 9586, 11580, 13441, 14802 and 17880, ESA [Gaia](https://www.esa.int/Science_Exploration/Space_Science/Gaia) and DPAC. See [the analysis record](JOURNAL.md) for priority and the limits of these checks.
