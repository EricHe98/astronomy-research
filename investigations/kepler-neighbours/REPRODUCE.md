# Reproduce the Kepler neighbour investigation

The [report](README.md) gives the methods and the [brief](BRIEF.md) explains the result. This checkout contains the full new code, the shared [Roman range reader](../../scripts/roman_cutout.py) and compact derived evidence. The observing programmes retain the original data. Do not add the multi-gigabyte cache to Git.

## Offline check

From the checkout root, use CPython 3.12 in a clean environment. The saved run used Python 3.12.14, NumPy 2.5.5, SciPy 1.18.1, Astropy 8.0.3, astroquery 0.4.12, pandas 3.1.2, matplotlib 3.11.2 and pypdf 7.4.1. The [study requirements](requirements.txt) include the root lock.

```sh
python -m pip install -r investigations/kepler-neighbours/requirements.txt
python investigations/kepler-neighbours/check.py
```

The check itself uses no network. It reconciles counts, source lists, failures and signed residuals, recalculates the mask comparison, parses the figures, follows relative documentation links and compares the release manifest. Text hashes normalize CRLF to LF. Check the reference checkout before rerunning live queries. A different matplotlib build can change PNG bytes.

## Rebuild from archives

Run from the checkout root. The scripts locate the checkout relative to their own paths. The remote queries require public internet access. No account, tokens or paid API are required. Keep the archive cache if a request times out and rerun the same command. For a fresh comparison use a new checkout with an empty cache. Older scripts in the root M13G analysis are not prerequisites apart from the reader.

```sh
cd investigations/kepler-neighbours
python census.py
python astrometry.py
python app_reports.py
python images.py
python detect.py
python exofop.py
python exofop.py --download
python jband.py
python compare.py
python controls.py
python transits.py
python audit.py
python context.py
python figures.py
python heldout.py --pixels
python masks.py
python veto.py
python mask_figure.py
python check.py --results-only
```

For the pre-pixel control census run `python heldout.py` without the flag. The primary and held-out stamps have separate KIC-based names. Use single-threaded BLAS for close numerical reproduction. On the reference machine the environment variables OPENBLAS_NUM_THREADS and OMP_NUM_THREADS were set to 1 for the reduction. An archive revision, different table ordering or software environment can change products. Compare the [input census](census.json), [control hashes](controls.json), [physical query](physical.json), [archive digests](archive_hashes.json) and manifests before interpreting differences. The results-only option retains the scientific tests and omits the byte check. Do not use the maintainer-only record option to mask a discrepancy.

## Input ledger and output map

| Step | Public inputs and derived evidence |
|---|---|
| Census | [NASA TAP](https://exoplanetarchive.ipac.caltech.edu/TAP/sync), [Furlan Table 8](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/AJ/153/71/table8), [MAST](https://mast.stsci.edu/portal/Mashup/Clients/Mast/Portal.html) Roman WFI 1087 F146. [Signal–pair ledger](population.csv), [nominal footprints](frames.csv), [union after motion](requests.csv). Six prior radii and contrasts are transcribed in [census.py](census.py) with credit in [selection](SELECTION.md). |
| Coordinates | [Cones and hashes](cones.csv), [Gaia rows](gaia.csv), [propagation](positions.csv), [DR25 offsets](dr25.csv). Read Gaia identifiers as strings. [APP archive members](app_files.csv) give byte offsets, lengths and hashes. The 1,019,637,760-byte archive is fetched in ranged segments. The script extracts bytes without trusting archive paths. |
| Roman | [All L2 URLs, versions, header hashes, array hashes and WCS matrices](images.csv), [frame masks and coverage](quality.csv), [all peaks](peaks.csv), [three repeat rules](sources.csv). Values in array hashes are native cutout bytes before float conversion. Cases outside the detector are retained. |
| UKIRT | [ExoFOP image and list identifiers, URLs and hashes](ukirt_files.csv). The complete file inventory and source-list dump are regenerated locally. [Nearest listed objects](j_nearest.csv), [fits](j_peaks.csv), [masks and seeing](j_fields.csv), [all rotated tests](j_tests.csv). The date comes from the first stack input name. |
| Cross-checks | [Gaia](gaia_check.csv), [Furlan including reversed angles](furlan_check.csv), [angle](angle_null.csv), [radius](radius_null.csv), [known coincidences](confusion.csv) and [empirical floors](comparison.json). The no-match rows in [six](six.csv) preserve strict-quality failures. |
| Transits | [Published RV solutions](rv_controls.csv), [direct eclipse matches](off_controls.csv), [aliases and reversals](eclipse_audit.csv), [planet aliases](aliases.csv), [physical parameters](physical.csv), [scales](scales.csv), [all signed geometries](geometry.csv), [summary by signal and neighbour](outcomes.csv). A true screen flag records geometry only. |
| Held out | [190 cones](held_cones.csv), [Gaia](held_gaia.csv), [eligibility](held_positions.csv), [requests](held_requests.csv), [image hashes](held_images.csv), [quality](held_quality.csv), [peaks](held_peaks.csv), [repeats](held_sources.csv), [mask comparison](masks.csv), [bootstrap](masks.json), [reselection cost](veto.csv). |

The inputs live under ignored `data/cache/neighbours` at checkout root. This includes public FITS and source files, detector patches, partial archive downloads, source query responses and catalogue pages. PDFs were checked visually for the Table 1 layout and the Kepler-1906 Figure 2 identification. To inspect the latter with Poppler after a rebuild, from the study directory run the following.

```sh
pdftoppm -f 3 -singlefile -png -scale-to 1200 ../../data/cache/neighbours/app/kplr003756264_K03108_01_dr25_app.pdf ../../data/cache/neighbours/kepler1906
```

The figure check is manual. The plot axes give an approximate location. The comparison to a 6.117″ entry does not require an exact UKIRT ID crosswalk.
