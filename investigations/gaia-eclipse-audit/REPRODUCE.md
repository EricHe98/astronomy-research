# Reproducing the Gaia eclipse audit

Use this branch from the repository root. [The report](REPORT.md) defines the estimators, populations and limitations. The compact tables are intended to remain usable without downloading any mission archive. Treat Gaia source and transit identifiers as decimal strings. A spreadsheet can silently change them.

## Check the released evidence offline

The reference run used CPython 3.12.14 on Windows and the [pinned direct dependencies](requirements.txt). In a clean Python environment with these packages installed, only the second command is needed. Installation requires network access.

```text
python -m pip install -r investigations/gaia-eclipse-audit/requirements.txt
python investigations/gaia-eclipse-audit/replay.py
```

This invokes the [optical](test_optical.py), [Roman](test_roman.py) and [diagnostic](test_diagnostics.py) numerical tests and [evidence checks](verify.py). The latter check the rosters, links, paired statistics, decisions, controls, exact permutations, classifications and [SHA256SUMS](SHA256SUMS). They require no epoch downloads. Hashes normalise CRLF to LF for code, dependencies and evidence tables. Images are hashed as binary. Never use the maintainer's seal option to silence a mismatch.

## Run from the public archives

Use a separate checkout. A replay writes the local evidence tables and figures and checks for changes. All large data stay under ignored `data/cache/gaia-eclipse-audit/`. Allow substantially more than the observed 12.8 GB cache, many hours on a cold run, and transfer of the selected columns of 15,552 detector catalogues. Use a connection suitable for this volume. No login or paid endpoint is required.

```text
python investigations/gaia-eclipse-audit/replay.py all --check-existing
```

The [driver](replay.py) also accepts consecutive named stages, in the order supplied. It sets single-threaded BLAS and OpenMP and starts a fresh interpreter per script. The following partition makes it easier to locate a failure. The geometry stage needs the manifests obtained during selection. A rerun reuses completed downloads.

```text
python investigations/gaia-eclipse-audit/replay.py selection optical outside geometry --check-existing
python investigations/gaia-eclipse-audit/replay.py archive roman --check-existing
python investigations/gaia-eclipse-audit/replay.py labels images check --check-existing
```

| Stage | Inputs and products |
|---|---|
| Selection | [DR3 ADQL, URLs and checksums](catalogue_inputs.csv), [model query](model_inputs.csv), [programme geometry and snapshot hash](footprints.py), [association queries](link_sources.csv). [2,029 rows](field.csv) → [294 unique initial stars](targets.csv) and [OGLE controls](roman_controls.csv). [Roman manifests and anchors](roman_inputs.csv) are fetched before geometry. |
| Optical | [ESA DataLink](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_archive/sec_cu9arch_intro/ssec_cu9arch_DataLink.html), [DR3 batches](dr3_files.csv), [DR4 batches](gaia_files.csv), [error calibration](g_calibration.csv), [OGLE photometry](ogle_files.csv), [extra G series](short_files.csv). [Later G](gaia.csv), [paired fits](paired.csv), [stress tests](processing.csv). |
| Outside | [Fixed sample](outer.csv), [associations](outer_link_sources.csv), [DR3](outer_files_dr3.csv) and [DR4](outer_files_dr4.csv) hashes, [independent checks and remaining stars](outer_result.csv), [matching](matched_checks.csv). |
| Geometry | [54 reference frames](axis_inputs.csv), [DR4 astrometry](astrometry_files.csv), [external axes](sky_axes.csv), [all decisions](axis_summary.csv) and [exact tests](axis_permutations.csv). |
| Archive and Roman | [Anonymous S3 reader](acquire.py) reads six columns per public L4 catalogue, checks the ordered float64 column digest and retains only neighbourhoods excluding reserved positions. [Registration](register.py) reruns for all 503 position/date combinations. [Every match and failure](roman.csv), [joint outcomes](joint.csv), [positive controls](positive_roman.csv). |
| Labels and images | [DR4 outcome queries](label_sources.csv) and [later flags](dr4_labels.csv), ten illustrative Roman F146 image cutouts from [versioned inputs](image_inventory.csv) using [the included L2 reader](../../scripts/roman_cutout.py). [Population](population.py), [paired examples and directions](illustrations.py), [failed test](width_figure.py). |

Input positions, visit anchors, the complete early and late source inventories and earlier study flags are pinned to [the timetable study](https://github.com/EricHe98/roman-m13g/tree/a1f78190e6963b3effae3997360d98ceee5b5a1d/investigations/roman-variable-ids). The [reserved list](https://github.com/EricHe98/roman-m13g/blob/458a491c95858be02c61bec340d77265f5eb5787/investigations/lmc/sample/sample.csv) is separately pinned. The [prior SkyDex summary](https://github.com/macrogrants/skydex/blob/3fcfac3ff962f14dd1d8af9ab2b4ad5aa80e1b9c/findings/code/roman-lmc-short-period-variable-candidates/summary_xmatch_catalogs.csv) provides context only. The analysis can run without any other local branch.

The catalogue footprint snapshot ends at 2026-12-18T17:36:15.237 UTC. Archive revisions, changed row order, redirects, ZIP metadata, numerical libraries or fonts can change hashes. A fresh download may therefore require investigation even when the measurements agree. Compare input ledgers first, then per-object tables and counts. For transient download errors retry the affected stage. A cache hit is not a new observation. The checks cover results and recorded inputs, not the integrity of every local intermediate file on every invocation.

## What was executed

All archive inputs were obtained and all stages ran. The cached replay in stages regenerated the selection, optical and outside comparisons, geometry, both Roman dates including registration, later classifications and figures. After adding the tenth illustration the final figure replay reproduced it too. In the reference environment the last replay of each stage changed no existing CSV or PNG. The offline tests and 110 checksums passed. A second full transfer from an empty cache and cross-platform numerical identity have not been tested.

Use the [selection](SELECTION.md), [schema clarification and ESA attribution](EPOCH_RULES.md), [directional test](DIRECTION.md), [repeat criteria](VALIDATION.md) and [log](JOURNAL.md) to distinguish prior choices from checks added in response to a result. Source and method credit is in the [report](REPORT.md).
