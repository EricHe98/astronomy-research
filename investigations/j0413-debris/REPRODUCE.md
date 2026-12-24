# Reproducing J0413+0721

Run from this directory on Python 3.12. The reference run used Windows, Python 3.12.14 and one BLAS and OpenMP thread. Set OPENBLAS_NUM_THREADS and OMP_NUM_THREADS to 1 before starting Python. Keep assertions enabled. The scripts write raw and intermediate files only under the ignored data/cache directory, or set J0413_CACHE to an absolute scratch directory. Within it the target directory is wd-debris/gas/j0413.

```sh
python -m pip install numpy==2.5.5 scipy==1.18.1 pandas==3.1.2 astropy==8.0.3 matplotlib==3.11.2 requests==2.34.2 pyarrow==26.0.1
python figure.py
```

This redraws [the figure](debris.png) from [the measurements](evidence.json) offline. It requires no external files. The panels use the wide-sideband absorption pixels, the three calcium windows only, the reference helium model, and the two reference astrometric uncertainty floors. The line stack has 120 km/s bins, inverse diagonal variance weights and full propagated covariance. Models are averaged through the same bins.

## Just the star

Allow about 3 GB and time for 382 cutouts. Repeating a download resumes missing files. Use a fresh cache to test acquisition from scratch. Network errors or changed inventories must be investigated before comparing results.

```sh
python source.py
python gas_spx.py
python evidence.py
```

The last command writes target.json in the target cache. Compare it with evidence.json after omitting the latter's survey key. Only the slow line integrations and ZTF resampling are memoized by code and input digests. Image extraction is repeated by gas_spx.py. After changing that code rerun extraction before evidence.py. To redraw a changed target, run the full build below or supply the new target.json as evidence.json in a separate working copy.

| Input | Retrieval and checks |
|---|---|
| [Sloan DR20](https://www.sdss.org/dr20/) | BOSS v6_2_1, field 103932, MJD 60615, catalogue 63050395130112188, fibre 234. Full and lite coadds must agree. Read the two MJD_EXP extensions separately. Plate controls come from spField. Daily wavelengths are vacuum Å. The DR17 SpecObjAll box includes non-primary spectra. |
| [Gaia DR3](https://gea.esac.esa.int/archive/), [Pan-STARRS DR2](https://catalogs.mast.stsci.edu/panstarrs/), [Data Lab](https://datalab.noirlab.edu/) | Target within 18″ in Gaia, controls within 710″. Most frequently detected PS1 source within 15″. UKIDSS DR11+ GCS 442399812861, 2005.9711. Match frame 442381638589 for astrometry. Legacy Surveys DR10 tractor box ±0.038° for neighbours. |
| [IRSA](https://irsa.ipac.caltech.edu/), [unTimely](https://unwise.me/data/neo7/untimely-catalog/) | Nearest AllWISE source, CatWISE 2020 cross-check and tile 0640p075 in both WISE bands, epochs 000–015. The motion analysis uses neither CatWISE fitted motions nor single-exposure detections. ZTF DR24 light curves, 2″ cone. |
| [SPHEREx](https://irsa.ipac.caltech.edu/data/SPHEREx/docs/SPHEREx_Expsupp.pdf) | SIA collections spherex_dr1 and spherex_qr3, 0.0004° search, 0.055° image cutouts centered at J2016.0. Require 264 and 118 distinct image URLs and no duplicate detector/time pair. No cubes. |
| Stellar and flux standards | [Montréal DA/DB](https://www.astro.umontreal.ca/~bergeron/CoolingModels/), [Pecaut & Mamajek 2013 and online dwarf sequence, 2022.04.16](https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt), [SVO filter profiles](https://svo2.cab.inta-csic.es/theory/fps/) and [CALSPEC Vega 011](https://ssb.stsci.edu/trds/calspec/alpha_lyr_stis_011.fits). Use photon or energy weighting from DetectorType. |
| Earlier work | [VizieR](https://vizier.cfa.harvard.edu/) 6″ all-table query. Preserve the matching A168 row. The all-table response, date headers and order can change. The full search script also queries SIMBAD by name and position. |

The SHA-256 dictionary covers the input products including all cutouts and unTimely catalogues. Dynamic FITS headers and live catalogue ordering may change byte hashes. Compare names, detector, time, wavelength, quality decisions and per-image fluxes before interpreting a mismatch. Every image, including skips, is indexed in spherex.images. Fluxes there have formal errors. Use spherex.bins for the larger empirical errors.

## Entire blind search

The survey code is included to keep this result independently runnable. The same calibration and search underlie [J2307−0002](https://github.com/EricHe98/astronomy-research/pull/22). Allow at least 8 GB extra. The first commands obtain [Gentile Fusillo et al.](https://warwick.ac.uk/fac/sci/physics/research/astro/research/catalogues/), the DR20 Astra 0.8.1 white dwarf summary and the daily trace mask. Use a cache dedicated to this replay if running both investigations. The optional local Montréal White Dwarf Database cross-reference only augments printed names.

```sh
python gas_sample.py
python gas_archive.py legacy
python gas_archive.py pilot
python gas_blind.py pilot
python gas_results.py pilot
python gas_archive.py survey
python gas_blind.py survey
python gas_results.py survey
python gas_prior.py
python evidence.py --full
python figure.py
```

The final two commands require the target steps above. The full build writes evidence.json and debris.png. Compare all six survey.sha256 values. The 16,754-file manifest hash starts cd0ad450f71d and the full score hash starts b75099fd929d. Keep rows with missing coverage. The original search and its full replay yielded identical score tables. The J0413 build rechecked every input spectrum against that manifest.

## Numerical conventions

- Exact source IDs are strings in the JSON. Survey scores are dimensionless. The native daily measurements carry separate noise and continuum sensitivity. Positive widths have the sign of the named phenomenon. Time stamps are release MJDs, fractional Julian years for UKIDSS, and heliocentric Julian dates for the ZTF period scan. The Sloan date labels a visit. No timestamps are phase connected across instruments.
- The primary profile integrals use 2¹⁷ scrambled Sobol draws, increased to 2²¹ for the pair and symmetric three-component shapes. Use the independent scramble to assess integration error. The main and alternate log integrals differ by at most 0.016. The ring's speed arrays contain percentiles 2.5, 16, 50, 84 and 97.5. Inclination is unconstrained.
- The optical fit interpolates magnitude tables in log gravity and temperature. Extinction coefficients in band order appear in gas_sed.py. Dust weights use log-uniform 500–2,500 K and 0.03–1.5 solar radii. Companion weights average complete integer M5–T2 templates with 0.36 mag correlated scatter and 0.16 mag in each colour, using 29 nodes per dimension. Changing from 17 to 47 nodes in the reference test moved the log ratio by 0.006. Models assume no inter-epoch change beyond the stated floors.
- Use the first photometry solution for the displayed prediction. The three older bands are integrated through their passbands. SPHEREx predictions interpolate the stellar continuum in log flux and log wavelength and sample a reddened Planck curve at weighted bin centres. They do not predict individual molecular features. Each red fit uses a common profile-error term and a 7% correlated photosphere term. Quoted amplitude errors condition on the older fitted shape and normalization.

Credit belongs to the Gaia/DPAC, SDSS, Pan-STARRS, UKIDSS, Legacy Surveys, WISE/NEOWISE, unWISE, unTimely, ZTF and SPHEREx teams, their facilities and funding agencies, and to IRSA, MAST, NOIRLab, CDS, SVO and the model providers. Survey products retain their original terms.
