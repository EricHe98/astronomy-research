# Reproducing the nightly sampling study

Run from the repository root in a disposable checkout of this branch. Every path below is relative to that checkout. M13G has its own separate environment and verification procedure. None of the commands here opens or modifies its data.

## Verify the supplied evidence first

Only standard Python is needed for these two commands. Use Python 3.12 without the optimization flag.

```sh
python investigations/eclipse-aliases/verify.py
python investigations/eclipse-aliases/audit.py
```

[The manifest](SHA256SUMS) covers the complete study directory except itself and subdirectories. Text newlines are normalized to LF. The [independent audit](audit.py) recalculates the period screen from the published periods, checks all 201 counts and reconciles the parent population, all sector rows, failed gates, seasonal errors, conditional size ratio and independent comparisons. It does not remeasure photons.

### What was tested

On 19 December 2026 the scripts retrieved the source data in stages. The two public OGLE archives were reused from a previous cache after verifying their original hashes. We verified **238 unique response files, both archives, 127 extracted members and 594 TESS cutouts**. We replayed stages 1–34 without network access, then added and ran stages 35–37 with the same cached driver. The latter are the sensitivity table, daylight illustration and independent audit. The arithmetic and manifest checks were run on the resulting package. A second end-to-end download into a clean environment was not attempted.

## From the archives

The measurement environment was CPython 3.12.14 on Windows. Use a clean environment and the study-specific [version pins](requirements.txt). The final command installs the public NOIRLab client in the ignored cache. This query uses its standard anonymous mode. No private account, token file or paid service is required.

```sh
python -m venv .venv
```

Activate that environment for the shell in use. For example, in PowerShell run `.\.venv\Scripts\Activate.ps1`. In a POSIX shell use `. .venv/bin/activate`. Then run the following.

```sh
python -m pip install -r investigations/eclipse-aliases/requirements.txt
python -m pip install --target data/cache/eclipse-aliases/noirlab --no-deps --only-binary=:all: astro-datalab==2.22.1
python investigations/eclipse-aliases/replay.py
```

[The driver](replay.py) lists each script in dependency order, starts a fresh interpreter per step and limits BLAS and OpenMP to one thread. Outputs are regenerated **in place**. Preserve a clean comparison checkout. Allow at least 15 GB free. The local cache here was about 11.6 GB. The two original OGLE photometry archives alone total 1.23 GB. Partial downloads can resume. TESS uses at most two workers. Near service capacity DataLink and NOIRLab may take many minutes or fail. Failed requests should be retried, never treated as missing stars.

The request pool is fixed to this study. Changing archive listings, IDs, source contents or access conditions can stop a replay. Use the published requests to identify the change and report it. Do not overwrite the reference digest list or edit an expected count to accommodate a new data release. For an interrupted stage, rerun from that stage number with `--start N` after verifying the earlier stages completed. The same star must always have an exact integer or string identifier. Never parse Gaia IDs through floating point.

Once all inputs exist, these commands use only the retained cache and the checkout.

```sh
python investigations/eclipse-aliases/cache_check.py --images
python investigations/eclipse-aliases/replay.py --cached
python investigations/eclipse-aliases/verify.py
python investigations/eclipse-aliases/audit.py
git diff --stat -- investigations/eclipse-aliases
```

[Cache verification](cache_check.py) compares responses with the manifests already on disk. Run it *before* regenerating those manifests. The optional image check decodes the arrays, WCS and exposure names. The cached replay stops on attempts to connect to a service. The two optical archives are re-read, including files never used in the previous pilot. Time-series and pixel fits run again. Different numerical libraries, catalogue row order, FITS metadata, fonts and plotting versions may change byte hashes. Inspect numerical changes even if the qualitative result survives. The independent audit works without any external packages or cache.

## Inputs, decisions and outputs

| Step | Inputs and implementation | Evidence |
|---|---|---|
| Position and sample | [census.py](census.py), [release4.py](release4.py), the [OGLE-IV collection](https://ogle.astrouw.edu.pl/ogle/ogle4/OCVS/), [VizieR](https://vizier.cds.unistra.fr/), [Gaia Archive](https://gea.esac.esa.int/archive/) | [DR3 requests](position_sources.csv), [DR4 requests](dr4_sources.csv), [parent cuts](coverage4.csv), [positions](positions4.csv). The previous sample is fetched at [immutable commit e9a8763](https://github.com/EricHe98/roman-m13g/tree/e9a8763e0ba02bc854747c2adc80e1c771ce9f9c/investigations/eclipse-priority). |
| Forecast and sky history | [pilot.py](pilot.py), [history.py](history.py), [forecast.py](forecast.py), [controls.py](controls.py), [followup.py](followup.py) | [Pilot requests](pilot_sources.csv), [prior tables](history_sources.csv), [control attempts](control_checks.csv), [control requests](control_sources.csv), [reserved requests](new_sources.csv) |
| Frequency and positions | [periods.py](periods.py), [excess.py](excess.py), [scale.py](scale.py), [sensitivity.py](sensitivity.py) | [Period requests](period_sources.csv), [astrometry requests](scale_sources.csv), [clocks](clocks.csv), [cells](sky_cells.csv), [decisions](frequency_decision.csv) |
| TESS | [MAST TESSCut](https://mast.stsci.edu/tesscut/), [cutouts.py](cutouts.py), [test_tess.py](test_tess.py), [tess_fit.py](tess_fit.py), [tess_rules.py](tess_rules.py), [hardware.py](hardware.py) | [Original](tess_control.csv), [additional](tess_remaining.csv) and [target](tess_pilot.csv) cutout requests and hashes. [All sector masks](detectors.csv), [group intervals](hardware_limits.csv), [deletions](hardware_deletions.csv) |
| Attribution and folds | [fields.py](fields.py), [shape.py](shape.py), [daylight.py](daylight.py) | [Pixel maps](maps_pilot.csv), [waveforms](wave.csv), [daylight illustration](night.csv). All dates including the tail appear in [night sectors](night_sectors.csv). |
| Seasonal predictions | [season_roster.py](season_roster.py), [series.py](series.py), [phase.py](phase.py), [seasons.py](seasons.py), [coverage.py](coverage.py), [australia.py](australia.py) | [Archives](optical_archives.csv), [members](optical_files.csv), [other coverage](other_sources.csv), [series requests](series_sources.csv), [decisions](season_decision.csv), [Australian fits](australia_results.csv) |
| Independent ground camera | [noirlab.py](noirlab.py), [nsc_epochs.py](nsc_epochs.py), [transfer.py](transfer.py) | [Metadata SQL](nsc_metadata.csv), [epoch SQL](nsc_sources.csv), [delivery count](nsc_delivered.csv), [all cuts](nsc_scores.csv), [time and year sensitivity](nsc_deletions.csv) |
| Physical and systematic checks | [duration.py](duration.py), [scan.py](scan.py), [figures.py](figures.py) | [Pair counts](pair_counts.csv), [year errors](hour_years.csv), [scan query](scan_sources.csv), [strict decisions](clean_decision.csv), [fold bins](fold.csv) |

The decisions were recorded in order. [Catalogue and TESS design](https://github.com/EricHe98/roman-m13g/commit/4708d8f8ca4f9a87bee12ffaeff98117e2c6ab88) preceded the larger comparison. [Hardware follow-up](https://github.com/EricHe98/roman-m13g/commit/6d47c446633a7a9e06d34f7b14f74fe40625f355) followed the original control failure. [Season comparison](https://github.com/EricHe98/roman-m13g/commit/42e64a43cc8f857c8eea75f4a4d8b713361fbd7f) followed the first image results. [DECam design](https://github.com/EricHe98/roman-m13g/commit/5bb7002d5b2ab5e678222a907e6b64401dfd927b) followed a partial seasonal run. These are local commits, not a third-party registration.

## File conventions and checksums

- A and B are the DR4 and OGLE periods for candidates. For controls A is the real comparison period, B an artificial competitor. The image tables use frequencies in cycles per day in `first` and `second`. The seasonal roster uses periods in days. Fields ending in `gain` in [season scores](season_scores.csv) are A loss minus B loss for the unprefixed `gain` and `direct_gain`. Negative favours A. In [the overview](season_decision.csv) and the report, positive G or I gain favours A. Blank means unavailable, never zero.
- Text manifests give request URLs, query bodies where relevant and SHA-256. VizieR and Gaia TAP hashes sort nonempty noncomment lines and join with LF. Gaia epoch and NSC response hashes sort all lines and join with LF. Other response files and the OGLE archives and extracted files use raw bytes. Original response lengths can vary even when normalized content is unchanged.
- For each TESS sector hash the time, quality, flux and flux uncertainty arrays in order as little-endian float64, int64, float32 and float32 after normalizing NaNs. Hash stripped full-frame filenames joined by LF separately. The WCS digest covers CRPIX, CRVAL and the flattened pixel-scale matrix as little-endian float64. ZIP headers and temporary download URLs are excluded.
- Raw frames, archives, temporary catalogues, fitted time series, extended control pixel maps and sidebands and all 92,487 short-interval pairs stay in ignored `data/cache/eclipse-aliases/`. The tracked tables preserve denominators, cuts, source identities, compact measurements and every star’s available decisions. The full short-interval list for the 505-day example is retained. The larger pair table is rebuilt as Parquet.

## Credit and use

Credit the OGLE team, Gaia and the Data Processing and Analysis Consortium, CDS VizieR, the TESS mission, MAST and TESSCut, ASAS-SN, VSX, EROS, SkyMapper and NOIRLab. The [report](REPORT.md) links the original methods and catalogues. Source observations remain with the providers. Consult their attribution terms before redistributing data. [Gaia acknowledgements](https://www.cosmos.esa.int/web/gaia/credits) · [OGLE](https://ogle.astrouw.edu.pl/) · [MAST](https://archive.stsci.edu/missions-and-data/tess) · [SkyMapper](https://skymapper.anu.edu.au/) · [Astro Data Lab](https://datalab.noirlab.edu/data/nsc). This work uses survey data. No survey team has reviewed or endorsed the conclusions.
