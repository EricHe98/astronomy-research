# Reproducing the two-frequency audit

Use a fresh checkout and run from its root with Python 3.12. The tested interpreter was 3.12.14 on Windows. Set `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS` and `OMP_NUM_THREADS` to 1 before launching Python. The [version list](requirements.txt) pins the analysis libraries used here. Network retrieval is anonymous. Avoid running the full archive stage on a metered connection. It reads tens of GB and may take hours. The scripts cache the remote files or selected columns under the repository’s ignored `data/cache/roman-cadence` folder. Keep that directory out of version control. No email, API key or mail submission is needed.

## Scope and input versions

The [selection](SELECTION.md), [ground implementation](OPTICAL.md), [validation](VALIDATION.md), [Roman rules](ROMAN.md), [spatial tests](POSITION.md) and later [colour](FOLLOWUP.md), [earlier epochs](OLDER.md) and [post-screen](RESIDUALS.md) records give the chronology. The [attribution audit](CREDIT.md) records a prior multiperiodic flag. Dates and the old reports matter when deciding what is new.

- [MAST Roman](https://archive.stsci.edu/missions-and-data/roman) metadata are cut at the UTC instant in [inventory.json](inventory.json). The exposure and footprint digests cover the sorted filename, polygon, level list and start time with newlines. The live archive may revise metadata in place. The [STScI observing list](https://roman-docs.stsci.edu/files/278176941/278176948/1/1796739031571/visits_M.csv) has SHA256 `9cc6f4b139569d02e466cfaa6900e08e130fa6ecbda2ae22f3300f78fa84f1b7`. Compare [every header](visits.csv) including the extra 69 times. The official list dates to the original release. We do not know why it is shorter.
- [OGLE-IV](https://ogle.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/dsct/) supplies the published catalogue, light curves and cross-identifiers. Check the [bundle](optical_bundle.sha256) and [member hashes](optical_files.csv). The [OGLE-III](https://ogle.astrouw.edu.pl/ogle/ogle3/OIII-CVS/lmc/dsct/) photometry bundle has SHA256 `efc5c29c9db126e2853d0f4db39389fca768e8f702de9b30633d6a31f686d174`. The [earlier check](third_phase.csv) contains hashes of the individual series. The [OGLE-II database](https://ogledb.astrouw.edu.pl/~ogle/photdb/overview.html) generates archives dynamically. Verify member hashes in [historical.csv](historical.csv). The code reads the returned data without extracting user-supplied paths.
- The three files in [Fung’s 18 December deposit](https://doi.org/10.5281/zenodo.25378230) are verified against [the recorded SHA256 digests](fung.py). Verify the quoted periods in the PDF itself. Its published ratio for 08808 is a constraint, not an exact second frequency. The [prior interpretation tests](FUNG.md) fix the two ways of applying it. The [multiple-period credit record](CREDIT.md) explains the three denominators.
- Check the [older catalogue digests](prior_hashes.json), [Roman comparison file hashes](previous_files.json) and Gaia query text in [neighbours.py](neighbours.py). A live VizieR response can include date or server-dependent comments. Compare the parsed associations as well as raw hashes. The [Skowron et al. map](https://ogle.astrouw.edu.pl/cgi-ogle/get_ms_ext.py) returns red-clump reddening statistics for the optical coordinate.
- Roman catalogue names follow `s3://stpubdata/roman/public/1018/L4/{fileSetName}_cat.parquet`. The catalogue digest concatenates the six full columns named in [catalogues.py](catalogues.py) in order as little-endian 64-bit floats before spatial filtering. Retain rows once in the union of 40 arcsec patches, with original row identifiers. The image reader requests HTTP byte ranges from the corresponding L2 calibrated ASDF file. Hash separately the YAML header through its terminator and the contiguous arrays of science intensity, data quality and uncertainty for each 49 × 49 cutout. The image metadata record the version ID, ETag, centre, origin and local sky transformation.

## Commands

In a POSIX shell the variable below is a path from the repository root. In PowerShell set `$d = "investigations/roman-cadence"` instead. Avoid concurrent writers for any given detector and date.

```sh
d=investigations/roman-cadence
python -m pip install -r "$d/requirements.txt"
python "$d/windows.py"
python "$d/prior.py"
python "$d/archive.py"
python "$d/ground.py"
python "$d/season_check.py"
python "$d/neighbours.py"
python "$d/historical.py"
python "$d/visible.py"
python "$d/third.py"
python "$d/previous.py"
python "$d/other.py"
python "$d/physical.py" ground
python "$d/shapes.py" ground
python "$d/cross_terms.py" ground
python "$d/context.py"
python "$d/visit_audit.py"
python "$d/test_audit.py"
```

For a smaller replay use `--sca 11` on each of the three detector commands in a visit. Skip both `--collect` commands and the `family.py` and `sidebands.py` steps. Continue through `short_visit.py`, which generates the WFI11 forecast on its own. Then run `python "$d/check.py" --case` and stop. This checks 08375 alone. The full replay uses all detectors. A fresh download can resume from completed catalogue files. Alignment writes cached time series, zero points, rejection codes and reference rows. The scan stores per-source and per-comparison fits next to them. Collection requires all the detector ledgers.

```sh
python "$d/catalogues.py" late
python "$d/align.py" late
python "$d/scan.py" late
python "$d/scan.py" late --collect
python "$d/family.py"
python "$d/sidebands.py"
python "$d/images.py" late
python "$d/stability.py" late
python "$d/physical.py" late
python "$d/shapes.py" late
python "$d/cross_terms.py" late
python "$d/sky.py" late
python "$d/challenge.py" late
python "$d/sky.py" late --allow-jump
python "$d/challenge.py" late --allow-jump
python "$d/mask_audit.py" late
python "$d/evidence.py"

python "$d/catalogues.py" early
python "$d/align.py" early
python "$d/scan.py" early
python "$d/scan.py" early --collect
python "$d/images.py" early
python "$d/stability.py" early
python "$d/physical.py" early
python "$d/shapes.py" early
python "$d/cross_terms.py" early
python "$d/sky.py" early
python "$d/challenge.py" early
python "$d/sky.py" early --allow-jump
python "$d/challenge.py" early --allow-jump
python "$d/mask_audit.py" early
python "$d/phase.py"
python "$d/short_visit.py"
python "$d/transfer.py"
python "$d/matching.py"
python "$d/reference.py"
python "$d/identity.py"
python "$d/position_stats.py"
python "$d/primary_checks.py"
python "$d/primary_figure.py"
python "$d/astrometry.py"
python "$d/brightness.py"
python "$d/flux_controls.py"
python "$d/brightness_figure.py"
python "$d/counterpart_trials.py"
python "$d/counterpart_phase.py"
python "$d/counterpart_figure.py"
python "$d/radius.py"
python "$d/intensity.py"
python "$d/additional_windows.py"
python "$d/additional_clock.py"
python "$d/additional_catalogues.py"
python "$d/additional_forecast.py"
python "$d/additional_breakdown.py"
python "$d/additional_figure.py"
python "$d/red_catalogues.py"
python "$d/red_amplitudes.py"
python "$d/red_figure.py"
python "$d/counterpart_images.py" late
python "$d/counterpart_images.py" early
python "$d/counterpart_maps.py" late
python "$d/counterpart_maps.py" early
python "$d/counterpart_coverage.py"
python "$d/cross_identifications.py"
python "$d/counterpart_fields.py"
python "$d/which_star.py"
python "$d/edges.py"
python "$d/older_field.py"
python "$d/older_field.py" --extra
python "$d/supermacho.py"
python "$d/images.py" late --target OGLE-LMC-DSCT-08358
python "$d/images.py" early --target OGLE-LMC-DSCT-08358
python "$d/sky.py" late --target OGLE-LMC-DSCT-08358
python "$d/challenge.py" late --target OGLE-LMC-DSCT-08358
python "$d/sky.py" late --target OGLE-LMC-DSCT-08358 --allow-jump
python "$d/challenge.py" late --target OGLE-LMC-DSCT-08358 --allow-jump
python "$d/sky.py" early --target OGLE-LMC-DSCT-08358
python "$d/challenge.py" early --target OGLE-LMC-DSCT-08358
python "$d/sky.py" early --target OGLE-LMC-DSCT-08358 --allow-jump
python "$d/challenge.py" early --target OGLE-LMC-DSCT-08358 --allow-jump
python "$d/other_case.py"
python "$d/other_figure.py"
python "$d/fung.py"
python "$d/images.py" late --target OGLE-LMC-DSCT-08808
python "$d/sky.py" late --target OGLE-LMC-DSCT-08808 --alternative ground
python "$d/sky.py" late --target OGLE-LMC-DSCT-08808 --alternative ratio
python "$d/sky.py" late --target OGLE-LMC-DSCT-08808 --alternative inverse
python "$d/challenge.py" late --target OGLE-LMC-DSCT-08808
python "$d/sky.py" late --target OGLE-LMC-DSCT-08808 --alternative ground --allow-jump
python "$d/sky.py" late --target OGLE-LMC-DSCT-08808 --alternative ratio --allow-jump
python "$d/sky.py" late --target OGLE-LMC-DSCT-08808 --alternative inverse --allow-jump
python "$d/challenge.py" late --target OGLE-LMC-DSCT-08808 --allow-jump
python "$d/images.py" early --target OGLE-LMC-DSCT-08808
python "$d/sky.py" early --target OGLE-LMC-DSCT-08808 --alternative ground
python "$d/sky.py" early --target OGLE-LMC-DSCT-08808 --alternative ratio
python "$d/sky.py" early --target OGLE-LMC-DSCT-08808 --alternative inverse
python "$d/challenge.py" early --target OGLE-LMC-DSCT-08808
python "$d/sky.py" early --target OGLE-LMC-DSCT-08808 --alternative ground --allow-jump
python "$d/sky.py" early --target OGLE-LMC-DSCT-08808 --alternative ratio --allow-jump
python "$d/sky.py" early --target OGLE-LMC-DSCT-08808 --alternative inverse --allow-jump
python "$d/challenge.py" early --target OGLE-LMC-DSCT-08808 --allow-jump
python "$d/fung_transfer.py"
python "$d/images.py" late --target OGLE-LMC-DSCT-08156
python "$d/sky.py" late --target OGLE-LMC-DSCT-08156
python "$d/challenge.py" late --target OGLE-LMC-DSCT-08156
python "$d/sky.py" late --target OGLE-LMC-DSCT-08156 --allow-jump
python "$d/challenge.py" late --target OGLE-LMC-DSCT-08156 --allow-jump
python "$d/images.py" early --target OGLE-LMC-DSCT-08156
python "$d/sky.py" early --target OGLE-LMC-DSCT-08156
python "$d/challenge.py" early --target OGLE-LMC-DSCT-08156
python "$d/sky.py" early --target OGLE-LMC-DSCT-08156 --allow-jump
python "$d/challenge.py" early --target OGLE-LMC-DSCT-08156 --allow-jump
python "$d/images.py" late --target OGLE-LMC-DSCT-08740
python "$d/sky.py" late --target OGLE-LMC-DSCT-08740
python "$d/challenge.py" late --target OGLE-LMC-DSCT-08740
python "$d/sky.py" late --target OGLE-LMC-DSCT-08740 --allow-jump
python "$d/challenge.py" late --target OGLE-LMC-DSCT-08740 --allow-jump
python "$d/images.py" early --target OGLE-LMC-DSCT-08740
python "$d/sky.py" early --target OGLE-LMC-DSCT-08740
python "$d/challenge.py" early --target OGLE-LMC-DSCT-08740
python "$d/sky.py" early --target OGLE-LMC-DSCT-08740 --allow-jump
python "$d/challenge.py" early --target OGLE-LMC-DSCT-08740 --allow-jump
python "$d/missed.py"
python "$d/census.py"
python "$d/sensitivity.py"
python "$d/field_figure.py"
python "$d/reference_figure.py"
python "$d/fung_figure.py"
python "$d/check.py"
```

The [reference experiment](REFERENCE.md) takes all 201 complete long windows and repeats the initial nearest clean match on each frame. [One row per star](reference_stars.csv) contains a 648-character record in frame order and the digest of its rows in the generated cache file `reference_rows.csv`. The letters are U for no distinct long position, M for missing, A for ambiguous, R for outside the optical matching radius, F for failing quality, C for a closer acceptable competitor and S for selected. The alternative choices are diagnostics. The original fits and positive recovery counts never change.

The [primary-position controls](IDENTITY.md) rerun the entire neighbourhood with two other pairs of periods. [Their ledger](mispaired.csv) records the original ID, donor, all rankings and one digest per visit. The per-star results including comparison sources are generated under `mispaired/` in the cache, with filenames containing the final five digits, shift and visit. Compare [all earlier positional matches](position_prior.csv) even when periods disagree. The [six Gaia cones](gaia_eligibility.csv) are for assessing feasibility. They do not supply time fits.

For the two other image cases use [the locked periods](DISAGREEMENTS.md) and the [frequency combinations](COMBINATIONS.md). Each uses its target-specific mid-times for image fits and detailed forecasts. The population forecast uses the WFI11 time series as a common clock. It is differential over 12 days and does not attempt to carry an absolute optical phase across decades. The pointing regressors from the WFI11 headers describe the shared pointing pattern. Repeated-position offsets provide a separate check on detector-dependent errors. Use the [original quality rule](POSITION.md) before interpreting the [jump sensitivity check](MASK.md).

The small software tests check alias rejection, visit IDs, the match and rejection ledger, cycle removal and map orientation. They are not tests on independent stars. Compare the regenerated tables against a clean checkout. Give special attention to any changes in the coverage, source chosen, status, scores near a threshold or location of the peak. Hardware and floating-point libraries can affect the last digits. Do not treat a raw input revision as numerical roundoff.

For a fast offline check from a fresh checkout, run `python investigations/roman-cadence/check.py` with NumPy and pandas installed. This reads only the compact evidence. It checks the detector and exposure counts, the target and comparison families, the original failures, the later [position audit](MATCHING.md), [sensitivity estimates](SENSITIVITY.md) and local report links. Run with assertions enabled. For the case alone use `--case`. The software tests in `test_audit.py` use the inventory cache and are separate from this offline check.

## Reading the follow-up tables

**Which star to use.** Start with [the 117 repeaters](guide.csv). The letters `early` and `late` refer to 17 and 29–30 November UTC. The latter is the long series. Unsuffixed `ra` and `dec` are published OGLE positions. Roman coordinates are from that visit’s reference catalogue in degrees, ICRS. A row number is zero-based and belongs only to that detector and its first in-window file. Use the object ID and coordinates across dates. Offsets and separations are angular distances in arcseconds. The two catalogue values `I` and `V` are OGLE means. Roman `AB` values are from median PSF fluxes in nJy. Fitted amplitudes and errors are in magnitudes. A runner-up missing from the file means no other eligible measurement, never a measured zero.

- [Position decisions](positions.csv) cover 276 targets. Read the [initial fits](stars_late.csv) and [the neighbours](neighbours_late.csv) for every rejected point count and the competing positions. A second score is conditional on the trial frequency. `repeat` is the two-date location rule. `lost_repeat` means the long first choice missed it. [The comparison ledger](position_prior.csv) includes different Roman reductions of these same exposures.
- [The pointing and phase check](primary_checks.csv) records original, pointing-corrected and substituted clocks. `original` stores the original uncertainty. `error` stores the larger scale after the pointing check. `retained` is the remaining amplitude sensitivity in the least favourable direction after projecting out nuisance terms. `weak_score` uses the smaller of the two amplitudes. `max_drift` and `scale` are in cycles. `both` is the conjunction of the two checks. The [reviewed positions](reviewed_positions.csv) include the final [control test](flux_controls.csv) as `robust`. The comparison fits are cached as `flux_controls/<ID>-<visit>.csv`. Verify their digests in the control table. A control can reappear at another date or target.
- [Positional baselines](astrometry.csv) use the same long catalogue row numbers. `first` is the original nearest clean row, `near` uses coverage across the visit, `wide` also extends the radius, and `shift_` applies the median offset from the listed reference IDs. The ten differing pairs among the 109 are a subset of [brightness comparisons](brightness.csv). Positive `delta` means a fainter positional match. `factor` is the illustrative distance ratio. The median and mean comparisons use identical times at each position, so values can differ slightly from the guide.
- [The cross-references](cross_identifications.csv) are recommendations for review. `prior_` gives the Cao positions and their angular distances from each selected position. `east_arcsec` and `north_arcsec` give the long offsets from OGLE. `line` refers to the one-based line in the pinned confirmed delta Scuti CSV. The [chance ledger](counterpart_trials.csv) includes trials with zero matches. The detailed [shifted pairs](counterpart_displaced.csv) and [period swaps within 1%](counterpart_rotations.csv) use the original IDs. The tighter period comparison was added after seeing the pairs. [Phases](counterpart_phases.csv) refer to the maximum of the primary in magnitude, with signed differences wrapped to [−0.5, 0.5) cycles.
- The four new fields use [dedicated downloads](counterpart_images.py) centred on the long pulse coordinates. Every other cutout is centred on OGLE. The two methods share the same [range reader](../../scripts/roman_cutout.py). Avoid interchanging their caches. For every mask the cached `link-<suffix>-<visit>-<0 or 1>.npz` contains the median field, unsummed pixel counts, fitted amplitude and signed maps. Zero means the strict mask. Both missing sky pixels and pixels masked on every frame can produce an all-NaN warning. Leave them blank. A [displacement test](counterpart_displaced_late.csv) is a software diagnostic on existing images.

**Other programmes.** [Additional windows](additional_windows.csv) use half-arcsecond MAST cones around the long positions, followed by polygon and quality tests. The digest covers the sorted file, polygon, level list and time rendered by the script. The [F146 ledger](additional_frames.csv) also lists rejected edges. Each retained file uses its own programme number in the same STScI path. Header and six-column digests are in [the timing table](additional_times.csv) and [catalogue inventory](additional_catalogues.csv). [Forecast measurements](additional_series.csv) have one row per usable neighbourhood measurement. In the cached rejection matrix `additional_codes_<suffix>.npy`, rows follow ascending observation time for that ID, columns follow [the score table](additional_scores.csv) in file order. Codes zero to six follow `REASONS` in [align.py](align.py). [Group omissions](additional_omissions.csv) and [results](additional_results.csv) include the weak or contradictory cases. The [forecast design](FORECAST.md) specifies the direction, amplitude and comparison tests. The [figure](additional-forecast.png) shows individual measurements at the pulse and the long-visit displaced-control position. The programme numbers, detector assignments and UTC dates are in [the timing table](additional_times.csv). Six measurements fall after the main visit, on 8 December. The decision rule uses all dates. In the cross-reference table, `other_passed` tracks the stricter independent forecast, while `other_contradiction` prevents a probable identification. A weak forecasting test cannot promote a failed spatial check.

## Additional evidence and scope

- [Radius inputs](radius_inputs.csv) pair the known names and four proposals with the celestial coordinates used by the published procedure. [Bounds](radius_bounds.csv) have one row per proposal, omitted long detector and grid interval. Detector zero keeps the whole field. The vector `example_x,example_y` is one feasible OGLE-minus-Roman translation in arcseconds. Do not use it to correct a plate solution.
- [The forecast breakdown](additional_programmes.csv) includes every star × programme. The title comes from an archived header. `null` and `prediction` are sums of squares here and mean squares in [the overall summary](additional_results.csv). The [comparison residuals](additional_field_scatter.csv) subtract a separate mean per detector and programme. Empty rms indicates zero residual degrees of freedom. This diagnosis followed the unsuccessful forecast and does not select programmes for the primary test.
- [Intensity fits](intensity.csv) use flux in units of a magnitude 20 source within each band. `base` is the fitted mean, `change` the absolute primary semiamplitude, and `fraction` their ratio. [Reference distributions](intensity_distribution.csv) repeat the comparison after omitting each long detector. The [red-band inventory](red_frames.csv), [midpoints](red_times.csv) and [catalogue hashes](red_catalogues.csv) follow the sparse F146 format. Cache the F087 catalogues under `red_patches`. Their programme and detector mean colours relative to F146 affect the local magnitude zero point. Use only simultaneous contrasts and relative intensities from [the extracted series](red_series.csv). The [score ledger](red_scores.csv), [omitted groups](red_omissions.csv) and [summary](red_results.csv) preserve failed fits and extreme amplitudes. `stable` checks whether the planned error calculation is possible. A finite but enormous error still prevents a conclusion. The matrices `red_codes_<suffix>.npy` use the same column and time ordering convention as the F146 rejection matrices.
- [Coverage of each marked pixel](counterpart_coverage.csv) separates nearest native pixel flags from resampling losses. For each map `central` is the number of usable frames at the closest grid cell. `maximum` gives the best count within 0.10″. `sufficient` counts cells there with at least 60% coverage and `finite_map` counts cells retaining an amplitude after smoothing and the support cut. [The two masks](MASK.md) are sensitivity tests of one data set. `assessment` in [the decision table](cross_identifications.csv) gives the overall catalogue recommendation, distinct from the independent transfer and dilution tests.

## What was reproduced on 19 December 2026

The [release digests](release-digests.txt) cover **270 files** in this directory, comprising 247 CSV tables, 16 PNG figures, six JSON records and the optical bundle checksum. SHA256 uses LF line endings for text and unmodified bytes for images. The digest of the LF manifest itself is `adfc929ecf65cd81bc52d99ed3193ac7862c4288a1dcfbcd80c808b44a857833`. In a checkout with LF line endings, run `sha256sum -c release-digests.txt` from the investigation directory. This checks file integrity only. Use the offline Python check above to test the numerical relationships.

1. From a clean export of `01b66a0`, ran all 142 analysis commands then in the recipe before the final offline check. Supplied the cached public inputs, selected catalogue neighbourhoods, header bytes and image cutouts in a separate directory. Started without the derived tables, time-series fits or figures. The replay produced 266 evidence files. Five changed during later work, and four more were added. The archived OGLE-II query included empty series and some image cells were always masked. The corresponding empty-input and all-missing warnings were retained as missing data.
2. From a clean export of `f2f5404`, reran the sparse F146 forecast, the programme breakdown, both sets of image maps, the mask-coverage and identification tables, all revised plotting scripts and `check.py`. This step used the cached inputs, alignments and control sets. It regenerated all nine new or changed products. **All 270** match the delivered files under the stated normalization. The original M13 `scripts/check_lightcurves.py` also passed.
3. These are computational replays. No fresh copy of the entire archive was downloaded for the replays, and no second instrument is created by running a second algorithm. A new release of a catalogue or the rendering stack can change hashes. Keep the compact results for comparison and report any change in the decisions.
