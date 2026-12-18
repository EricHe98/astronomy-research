# Reproduce the Kepler eclipse comparison

Start at the repository root. The calculations use Python 3.12 and the [locked dependencies](../../requirements.lock). No login, private data, credentials or external repository is required. Keep raw tables and individual time series in the ignored `data/cache/kepler-eclipses/` directory. Public evidence here consists of selection records, counts, checksums, fitted parameters and figures. Retrieval is cached by source. Use a fresh directory to audit upstream changes. Network calls are throttled by the archives and may take considerable time.

## Offline checks

From a checkout containing only tracked files, after installing dependencies, run

```sh
python investigations/kepler-eclipses/check.py
```

The check uses the saved measurements to test membership, numerical contrasts, uncertainties, control decisions and links. Its artificial example checks the arithmetic under a change of phase or a constant blend. It supplies no sky evidence.

## From the archives

```sh
python -m pip install -r requirements.lock
cd investigations/kepler-eclipses
python preflight.py
python metadata.py
python ztf_inventory.py
python frame.py
python predictions.py
python survey.py
python ztf_download.py
python released.py
python optical.py
python roman_windows.py
python roman_sample.py
python old_cones.py
python wise_download.py
python infrared.py
python paired.py
python physics.py
python budget.py
python atmospheres.py
python blue.py
python missing.py
python completeness.py
python figures.py
python check.py
```

The first stage queries MAST Roman WFI program 1043, the Kirk catalogue at VizieR, and the Villanova summaries. Keep this snapshot separate from newer 1043 visits. Totals, identifiers, footprint and time metadata are checked in [inventory](inventory.json). The [prior frame](frame.csv) and [models](priors.csv) were constructed from J/ApJS/262/12, with a [body digest](model.sha256) excluding volatile server comments. The selection uses the prior catalogues and the entire light curve comes later. [predictions.py](predictions.py) evaluates uniform specific intensities, not an atmosphere grid.

The second stage uses Gaia DR3 I/355, 2MASS II/246, AllWISE II/328, I/358 and ZTF DR24 object metadata. [All DR24 matches](objects.csv) are from 12″ cones with a 1.5″ match. [Downloads](ztf_download.csv) use IRSA's [light-curve interface](https://irsa.ipac.caltech.edu/docs/program_interface/ztf_lightcurve_api.html) by ID or that same cone. The separate [release check](released.csv) uses all 417 object IDs, `nobsrel` and `ngoodobsrel`. The object table includes 9,031 additional, unreleased records. All 229,360 released records are accounted for. All 205,438 unflagged detections agree with the archive counts. The optical [exclusions](optical_counts.csv), [clock test](clocks.csv), [yearly fits](optical_seasons.csv) and [band fits](visible.csv) distinguish missing records, unusable clocks and measurements.

[Roman sampling](roman_windows.csv) uses BJD in the TDB time scale and a geocentre approximation with extra allowance for Roman's position. [The sparse-visit test](roman_thinning.csv) is made from ZTF observations only. It does not require downloading Roman images.

For the infrared stage, run [old_cones.py](old_cones.py) first to retrieve the last 74 AllWISE positions by Gator in IPAC format, then [wise_download.py](wise_download.py) for the first 20 by TAP and all 94 NEOWISE cones by Gator. The two interfaces query the same AllWISE multi-epoch catalogue. Input [digests](wise_files.csv) cover sorted, non-comment data and column headers after conversion of the 74 IPAC tables to CSV. IRSA timestamps in headers and row order can change. See [frame counts](wise_counts.csv) for the filter and quality exclusions. The [fit table](infrared.csv) retains failed cases. Cross-check [case results](case_tests.csv), [paired scores](pairs.csv), [sample challenges](challenges.csv), [physical interpretation](physical.csv), [block sensitivity](block_influence.csv), [uncertainty components](uncertainties.csv) and [the budget](budget.json). Resampling uses seed 20261218. Treat the uncertainty envelope and the bootstrap intervals as different quantities.

[atmospheres.py](atmospheres.py) reads published STScI Castelli–Kurucz models and SVO filter responses. [Model digests](model_files.csv) cover the FITS files or the wavelength and transmission arrays as little-endian doubles. [blue.py](blue.py) tests the predicted g contrast. [missing.py](missing.py) uses the IRSA image inventory for the 58 measured pairs, deriving the denominator independently of the source catalogue. [completeness.py](completeness.py) fills missing primary measurements only as a stress test. [figures.py](figures.py) builds the three plots and their [binned evidence](figure_points.csv). No telescope images have been simulated.

The local replay uses the cached raw inputs. It checks numerical regeneration and deterministic plot export on the same platform. A fresh download can change the results when live catalogues or service formatting change. Recheck identities, input digests and selection counts first. No failed object should silently disappear.

**Validation on 18 December 2026.** Ran all 23 analysis and check commands shown above with the locked environment and cached inputs. All 46 evidence products regenerated byte for byte. The archive-count audit matched 417/417 ZTF IDs. The offline check also runs without the cache.
