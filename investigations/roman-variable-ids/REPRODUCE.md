# Rebuilding the Roman eclipse benchmark

Run from the repository root in a clean checkout of this branch. Python 3.12.14 on Windows was used. The small audit and complete replay below serve different purposes. Code assumes no authenticated archive access. All raw observations and intermediate light curves stay under the ignored `data/cache/roman-variable-ids/` directory. No checkout of any other study is needed.

## Check the result offline

The catalogue audit needs only NumPy, pandas and Astropy plus the committed tables. It reschedules the eclipses by intersecting calendar intervals using decimal arithmetic. It uses Astropy for the spherical search independently of the production Cartesian tree. It checks both timetable versions, the two eclipse conventions, the permutation ranks, candidate counts and stability losses.

[check_direct.py](check_direct.py) rebuilds both calendars, direct decisions from the component medians, field totals, allocation comparisons and pairwise ranking areas. [check_scatter.py](check_scatter.py) uses row weights to recalculate all 48 detector ranges independently of the production grouping. It also reconstructs the exception’s two corrected contrasts and measured scatter from the individual measurements. Run these checks with assertions enabled. They audit the reductions and accounting. They cannot establish that every dip belongs to the intended binary.

```sh
python -m pip install numpy==2.5.5 pandas==3.1.2 astropy==8.0.3
python investigations/roman-variable-ids/audit.py
python investigations/roman-variable-ids/check_direct.py
python investigations/roman-variable-ids/check_scatter.py
```

## Rebuild from public sources

Use a fresh environment for the full dependency set. The steps run as separate processes in the listed order. Omit `--verify` in a checkout without the expected outputs. With verification enabled the code compares evidence file hashes before and after the rebuild, including figures. Use a clean working tree because this writes the derived evidence in place. Check `git diff` if anything changes. Plot rendering and binary floating point can differ across platforms. Investigate any changed source digest before comparing results.

```sh
python -m pip install -r investigations/roman-variable-ids/requirements.txt
python investigations/roman-variable-ids/run.py --stage catalogue optical --verify
python investigations/roman-variable-ids/run.py --stage images --verify
python investigations/roman-variable-ids/run.py --stage photometry --verify
python investigations/roman-variable-ids/run.py --stage review --verify
python investigations/roman-variable-ids/run.py --stage scatter --verify
```

The catalogue and optical stages are enough to rebuild the published-event comparisons and the two displaced-eclipse fits. The image stage fetches 355 calibrated cutouts by byte ranges, about 2.38 GB transferred in this run. The direct photometry stage reads six columns of each of 15,552 public source catalogues. Allow many hours and tens of GB of network traffic for a cold rebuild. Carry unfinished downloads forward in the cache. An incomplete archive request is a failure and must be retried. Use `--workers 3` to reduce concurrent transfers. The review stage needs the registered time series from the photometry step. The scatter stage needs both sets of registrations and one additional historical OGLE-III series. Omit the stage options to run all six stages in order. Archive updates, especially changes to footprints, can require a fresh cache and a separate comparison to the recorded hashes.

## Data trail

| Step | Source or executable | Reproducible record |
|---|---|---|
| Optical census | [OGLE-IV Collection](https://ogle.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/), [inputs.py](inputs.py) | [File digests](optical_sources.csv), [field subset](external.csv) and [original exclusions](https://github.com/EricHe98/roman-m13g/blob/458a491c95858be02c61bec340d77265f5eb5787/investigations/lmc/sample/sample.csv) |
| Scheduling | [forecast.py](forecast.py), [MAST](https://mast.stsci.edu/) Roman WFI program 1018, [STScI documentation](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/high-cadence-time-series-datasets) | [Inputs](forecast_sources.csv), [six time anchors](anchors.csv), [all 3,005 systems at each visit](forecasts.csv) |
| Sky matches | [Cao and collaborators](https://skydex.org/roman-lmc-short-period-variable-candidates), pinned [release code](https://github.com/macrogrants/skydex/blob/3fcfac3ff962f14dd1d8af9ab2b4ad5aa80e1b9c/findings/code/roman-lmc-short-period-variable-candidates/12_deliver.py), [match.py](match.py) | [Identities and hashes](identity_sources.csv), [event](event_inventory.csv) and [periodic](periodic_inventory.csv) inventories, [event](event_neighbours.csv) and [periodic](periodic_neighbours.csv) pairs, [spatial trials](shifted_positions.csv) and [shifted pairs](shifted_events.csv) |
| Primary test | [timing.py](timing.py) | [Individual events](events.csv), [all positional decisions](decisions.csv), [timed pairs](all_pairs.csv), [every watch](watches.csv), [sensitivity](sensitivity.csv), [phase trials](phase_trials.csv), [sky shifts](shifted_scores.csv), [test outputs](tests.json) |
| Old schedules | [OGLE-III](https://ogle.astrouw.edu.pl/ogle/ogle3/OIII-CVS/lmc/ecl/), [legacy.py](legacy.py) and [alternating.py](alternating.py) | [Source digests](legacy_sources.csv), [identifier audit](clock_links.csv), [paired clocks](clock_pairs.csv), [primary counts](clock_comparison.csv), [two-centre schedules](alternating_watches.csv), [extra names](additional_names.csv), [alternative scores](alternating_scores.csv), [timing residuals conditional on detection](conditional_clock.csv) |
| Optical contrast | [optical_files.py](optical_files.py) and [ground.py](ground.py) | [Light-curve digests](photometry_sources.csv), [older-only cases](old_photometry.csv), [season counts](seasons.csv), [all shape tests](historical.csv) |
| Eclipse geometry | [secondary.py](secondary.py) | [Extra inputs](extra_sources.csv), [optical fits before time comparison](optical_centres.csv), [all 60 comparisons](secondary_test.csv) |
| Evidence plots | [figures.py](figures.py) and [geometry_figure.py](geometry_figure.py) | [Fractions and intervals](watch_rates.csv), [binned optical points and season ranges](optical_bins.csv) |
| Image positions | [stamps.py](stamps.py), [shared range reader](../../scripts/roman_cutout.py), [spatial.py](spatial.py), [fields.py](fields.py) | [Exposure, image origin, header and cutout hashes](image_inventory.csv), [every mask and smoothing choice](locations.csv) |
| Archive coverage | [acquire.py](acquire.py) and [lightcurves.py](lightcurves.py) | All [early](sources_early.csv) and [late](sources_late.csv) files, with membership of the [STScI list](visit_list.csv) |
| Four-hour flux | [score.py](score.py) and [evaluate.py](evaluate.py) implement the [direct rules](VALIDATION.md) | [Early](direct_early.csv) and [late](direct_late.csv) watches, [primary comparison](direct_primaries.csv), [field controls](field_controls.csv), [optical splits](optical_splits.csv), [sensitivity and omitted detectors](direct_tests.csv), [combined decision](replication.json) |
| Both timetables | [replay.py](replay.py) and [comparison design](REPLAY.md) | Older [early](older_direct_early.csv) and [late](older_direct_late.csv) watches, [paired parents](paired_watches.csv), [every comparison](replay.csv), [combined decision](replay.json) |
| Nearby components | [score.py](score.py) and [examples.py](examples.py) | Updated [early](neighbours_early.csv) and [late](neighbours_late.csv), older [early](older_neighbours_early.csv) and [late](older_neighbours_late.csv). Each includes the band medians, comparison scatter, rejected frames and all rows out to 2″ |
| Diagnostic objects | [examples.py](examples.py) | [Early](special_early.csv) and [late](special_late.csv) statuses, [early](component_tests_early.csv) and [late](component_tests_late.csv) tests, [early](neighbourhoods_early.csv) and [late](neighbourhoods_late.csv) positions, [early](examples_early.csv) and [late](examples_late.csv) series |
| Control allocation | [order.py](order.py) and [design](ORDER.md) | [Early](swap_tests_early.csv) and [late](swap_tests_late.csv) comparisons. Updated [early](swap_direct_early.csv) and [late](swap_direct_late.csv) and older [early](swap_older_direct_early.csv) and [late](swap_older_direct_late.csv) measurements side by side with their initial decisions |
| Interpretation | [ranking.py](ranking.py), [watch_figure.py](watch_figure.py) | [Matched rankings](ranking.csv), [cumulative returns at every budget](rank_trace.csv), [example measurements](example_12356.csv) and [main figure](four_hours.png) |
| Target-specific scatter | [stress.py](stress.py) | [Every reduction](scatter_watches.csv), [comparison intervals](scatter_tests.csv), [exception sources](quarter_inputs.csv), [fits](quarter_fits.csv), [individual measurements](quarter_series.csv), [diagnostic](quarter.png) |

## What the identifiers and hashes mean

- MAST exposure names are kept through the analysis. The footprint hash covers a sorted, newline-normalized selection of name, polygon, product level and exposure start time, through the cutoff in [forecast.py](forecast.py). The six header hashes cover ASDF YAML through the end marker. Dates are UTC. Positions are degrees in the catalogue sky frame. Distances on the sky are arcseconds.
- Each archive key resolves below `https://stpubdata.s3.us-east-1.amazonaws.com/roman/public/1018/`. For calibrated images append `L2/{key}_cal.asdf`. For source catalogues use `L4/{key}_cat.parquet`. Image checksums concatenate the local data, quality and error planes in that order. The recorded ETag, object version and calibrated header identify the surrounding image. A catalogue column hash covers every row, cast to little-endian float64 in the column order in [acquire.py](acquire.py), before the local spatial mask. These digests identify the material read. They cover only part of each remote file.
- The source coordinates are taken at face value for the primary matching experiment. The two editions of OGLE supply the original HJD minima and periods. Only the old OGLE dates stored relative to 2450000 require adding that offset. Roman times are exported as MJD, converted to JD by adding 2400000.5 and corrected to the Sun using the spacecraft ephemeris. The sign in the timing tables is observed minus predicted. An older-to-newer period difference is positive if the newer period is longer. A positive flux drop means a fainter centre.
- Products named `events` contain only the unmasked event sample. A missing cell for an event or counterpart indicates no assignment. Missing photometry, insufficient comparison stars and failure to cross a threshold remain separate in the reduction. Read the row’s status before treating any blank as a limit.
- Code, checks and documentation were produced with automated assistance. The upstream archive teams discovered and measured the systems and the Cao team identified the Roman events. None of the fitted eclipse labels, brightness changes or probabilities constitutes an external confirmation by those teams.

## Verification on 19 December 2026

Ran the catalogue and optical stages together, images separately, photometry and review together, and scatter separately, each with `--verify`. Each replay reported no changed evidence files. The six stages cover 77 CSV tables, three JSON decisions and eight figures. The three offline checks passed, including the recalculation of all 48 scatter comparisons. The replays used the previously acquired archive cache, including the selected masked source rows. They test repeat processing and numerical consistency. No second cold download or independent reduction by a separate team was performed.
