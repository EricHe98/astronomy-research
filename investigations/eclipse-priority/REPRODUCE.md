# Check the eclipse periods

Work in a fresh checkout of **this branch or commit**. Use the files in this directory together. Commands below assume Python 3.12, a shell at the repository root and no local changes to the evidence. No accounts, keys or purchased data are needed.

## Read the released results offline

```sh
cd investigations/eclipse-priority
python verify.py
python audit.py
python audit.py --star OGLE-LMC-ECL-04155
python audit.py --list
```

These two programs use only the standard library. Leave assertions enabled. [verify.py](verify.py) compares every file at this directory level except [SHA256SUMS](SHA256SUMS) itself with the manifest. It converts CRLF to LF for text and reads the four pictures as bytes. Save exports outside this directory. [audit.py](audit.py) recalculates the compatibility rules, ranking yields, draw failures and main ground votes from released rows. It expects 5,547 objects, 719,866 Gaia records including overlapping epochs, and 501 separate-era I tests. That checks arithmetic. It provides no new observations.

Use an OGLE name or Gaia source identifier with `--star`. The list option emits 5,421 unique eclipse matches as CSV on standard output. **Import both Gaia identifiers as text.** A spreadsheet's floating-point conversion can change the last digits. Periods in this export are in hours. The tables on disk mainly use days. Blank means unavailable. A match at half or double can still give the wrong orbital cycle. See the [report](REPORT.md) before using the list.

## Rebuild from public data

The reference environment was 64-bit Windows with CPython 3.12.14. [Requirements](requirements.txt) pin the scientific packages used. From the study directory, create the environment at the checkout root. On Windows PowerShell use the following commands.

```powershell
python -m venv ../../.venv
../../.venv/Scripts/python.exe -m pip install -r requirements.txt
../../.venv/Scripts/python.exe test_scores.py
../../.venv/Scripts/python.exe test_policy.py
../../.venv/Scripts/python.exe test_ground_phase.py
../../.venv/Scripts/python.exe replay.py --download
../../.venv/Scripts/python.exe residual_check.py
../../.venv/Scripts/python.exe audit.py
../../.venv/Scripts/python.exe verify.py
```

On Unix, use `../../.venv/bin/python` in place of `../../.venv/Scripts/python.exe`. The tests exercise the visit fits, repeated groups, ordering and ground phase prediction. The residual check prints the severe scatter cut reported separately in the error budget. It requires the rebuilt transit cache.

**Allow about 58 GB of transfer and several hours for a first run.** The retained cache here occupied 3.75 GB. Allow extra room for temporary files, Python and the checkout. [replay.py](replay.py) runs each stage in a fresh process with one numerical thread. The run writes evidence in place and compares every CSV and PNG with its pre-run bytes. The study fixes LF line endings. Check the manifest before starting. For a network interruption, inspect the stage log under the repository's ignored `data/cache/eclipse-priority/` and resume with the same command. Valid cached inputs are reused. Do not accept a changed baseline on a retry. Always compare the final results to the committed checksums.

With the complete cache, use this shorter route in the same environment.

```powershell
../../.venv/Scripts/python.exe replay.py --cached
../../.venv/Scripts/python.exe residual_check.py
../../.venv/Scripts/python.exe audit.py
../../.venv/Scripts/python.exe verify.py
```

The cached run disables archive requests through Python Requests. An incomplete cache should fail. The downloads for this analysis were run in stages, then the full sequence was tested from cache. It regenerated all 69 CSV tables and four PNG figures byte for byte in 860 seconds. There was no second independent 58 GB download. The three software tests and a repeated extraction share inputs and do not count as astronomical confirmation.

## From archive to figure

| Stage | Where to look |
|---|---|
| Prior field and position census | [pilot.py](pilot.py) uses [fixed files](pilot_sources.csv) from the earlier Roman-field audit. [census.py](census.py), [associations.py](associations.py) and [support.csv](support.csv) show how the parent list becomes [positions](positions.csv) plus [other candidates](distant.csv). [Metadata](metadata.csv) records the queries and archive locations. |
| Identity and models | [links.py](links.py), [models.py](models.py), [literature.py](literature.py) and [precursor.py](precursor.py) track neighbours, model parameters, possible training overlap and OGLE-III associations. Input ledgers cover [links](link_sources.csv), [models](model_sources.csv), [literature](literature_sources.csv) and [earlier positions](precursor_sources.csv). |
| Gaia DR3 | [bulk3.py](bulk3.py) selects [87 gzip files](bulk3_files.csv), totalling 1,995,516,086 bytes, from the [ESA checksum list](bulk3_manifest.csv). It checks archive MD5 and keeps a SHA-256 record. |
| Gaia DR4 | [bulk4_index.py](bulk4_index.py) uses the [file list](bulk4_manifest.csv) and 772 Parquet footers to build a [row-group index](bulk4_index.csv). [bulk4.py](bulk4.py) requests columns 1–8 and 20–21, zero-based and inclusive. The [ledger](bulk4_files.csv) records half-open byte ranges, hashes and retained rows for 1,100 groups. The ranges total 53,764,057,162 bytes. Both parts of 4660439502184428288 are needed. |
| Delivery and errors | [assemble.py](assemble.py) uses [epochs.py](epochs.py) for a [DataLink comparison](delivery_check.csv) on 20 IDs per release and the [error correction](correction_source.csv). [Source counts and hashes](transit_counts.csv) cover all selected stars. No separate full DataLink extraction is required. |
| Locked scores and external periods | [scores.py](scores.py) writes [scores](scores.csv) and [variants](variants.csv). [orbits.py](orbits.py) checks their [pre-comparison hashes](https://github.com/EricHe98/roman-m13g/commit/ed6ab6446ed99ea1bf3dbc1e64db71072d0a5fe9) before looking up newer solutions. [references.py](references.py) builds [one row per object](verdicts.csv). See the [orbit](orbit_sources.csv) and [period](period_sources.csv) queries. |
| Primary decision | [policy.py](policy.py), [uncertainty.py](uncertainty.py), [comparison.py](comparison.py) and [guard.py](guard.py) supply [every rank](priority.csv), [comparisons](comparison.csv), [grouped results](resampling.csv), the [failed decision](decision.csv) and [empty draws](empty_draws.csv). |
| Secondary tests | [clock_audit.py](clock_audit.py), [selection_effects.py](selection_effects.py) and [physical.py](physical.py) give [counts](catalogue_counts.csv), [counterexamples](exceptions.csv), [shape matching](type_pairs.csv), [physical scales](orbit_scale.csv) and [example queries](example_sources.csv). |
| Other photons | [optical.py](optical.py) reads [four OGLE archives](optical_archives.csv) totalling 1,372,216,648 bytes. [File records](optical_files.csv) cover 6,676,690 measurements before cuts and all missing combinations. [ground_phase.py](ground_phase.py), [optical_scores.py](optical_scores.py), [ground_summary.py](ground_summary.py) and [replacement.py](replacement.py) yield [all scores](optical_scores.csv), [group totals](ground_counts.csv) and [replacement tests](replacement_tests.csv). |
| Display | [figures.py](figures.py) renders [the warning](warning.png), [orbital diagram](orbit.png), [ranking comparison](cost.png) and [counterexamples](counterexamples.png). [Plot bins](plot_bins.csv) include the individual folded series' bin summaries. |

**If a check fails**, keep the original checkout for comparison. Archive contents and service formatting can change. VizieR and Gaia TAP hashes in the query ledgers use sorted nonempty, non-comment lines, while lengths include the response headers in the file content. DataLink digests use sorted member lines without ZIP timestamps. Other acquisition hashes and the per-source serialization are defined in the linked scripts. Compare the source ledgers first, then object identifiers, visit counts, scores and grouped decisions. Platform differences can affect floating-point output or fonts. Inspect those differences before drawing any inference. Do not relax the score freeze or regenerate the reference manifest to make a rerun pass.
