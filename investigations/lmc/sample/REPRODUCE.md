# Reproduce the LMC comparison-field experiment

Start in the repository root. Use Python 3.12 with assertions enabled. The [environment](../../../requirements.lock), [archive reader](../../../scripts/roman_cutout.py) and [pilot provenance](../REPRODUCE.md) are shared with the earlier single-field work.

## Without downloads

```sh
python investigations/lmc/sample/audit.py
python investigations/lmc/sample/cohort.py --check
```

The first command uses the standard library only. It checks the cohort, angular isolation, ordered detector assignments, stamp ledger and hashes in the plan, both sets of sky windows, the registration floor, paired geometry, percentile calculations and each detector deletion from the saved tables. It cannot verify the pixels underlying a stored hash. The second recreates membership from the [parent coverage](../coverage.json) and [optical evidence](../optical.json).

## Restore the measurements

In a fresh virtual environment, install the pinned dependencies with `python -m pip install -r requirements.lock`. Limit OpenBLAS and OpenMP to one thread each for numerical comparisons. Run the commands in this order. They do not retrieve any new target stamps.

```sh
python investigations/lmc/sample/places.py --check
python investigations/lmc/sample/optical_windows.py --fetch --check
python investigations/lmc/sample/prior_positions.py --check
python investigations/lmc/sample/control_gaia.py --check
python investigations/lmc/sample/pilot_replay.py --fetch --check
python investigations/lmc/sample/control_io.py --fetch --check
python investigations/lmc/sample/control_measure.py
python investigations/lmc/sample/control_decision.py --check
python investigations/lmc/sample/figure.py
```

- [places.py](places.py) reconstructs the offsets and exposure indices from [dataset M](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/high-cadence-time-series-datasets) and the programme 1018 detector footprints. [fields.json](fields.json) fixes the full job list through a digest. [control_inputs.json](control_inputs.json) gives the archive dataset, version, header digest, pixel origin, orientation and per-plane hashes of every off-target cutout.
- The stellar catalogue steps query the OGLE public archive and VizieR when needed. The timing predictions take the older [fits](../timing.json) as fixed inputs and add a phase-binned sensitivity check. The earlier [full replay](../REPRODUCE.md) explains how to regenerate the inputs. Compare hashes before interpreting changes to a live catalogue.
- The pilot command restores only the stamps in the three prior manifests and checks them against the original headers and data. The control command reads compressed row ranges from 352 archive products, reuses verified stamps and resumes missing files. A repeat run can omit both `--fetch` options for images. For an interruption, rerun the same command. Do not accept changed archive versions silently.
- Intermediate images, catalogue responses and [per-field reductions](control_measure.py) live under ignored `data/cache/lmc/`. Use `control_measure.py --check` after a first reduction to compare every intermediate value. The [decision code](control_decision.py) replays 2,000 field resamples as well as the tests checked by the separate audit. Omit its `--check` only in a working copy where regenerating the summary and ledgers is intended. The [plotting code](figure.py) writes the PNG in place. Minor floating point and font differences can occur across platforms.

The definitive scripts use the full set of comparison fields. The optional single-field switches are for diagnosis. They cannot create a full decision on their own. A cached replay checks reproducibility on the same photons and adds no independent astronomical evidence.

## Conditional eclipse recovery and the later stress test

After the control reduction, run these commands from the repository root.

```sh
python investigations/lmc/sample/recovery.py --check
python investigations/lmc/sample/dispositions.py --check
python investigations/lmc/sample/thresholds.py --check
python investigations/lmc/sample/recovery_figure.py
```

[recovery.py](recovery.py) uses the [fixed design](RECOVERY.md), the intermediate comparison reductions and the cached control stamps. It reproduces all 320 planned rows with field and detector omissions. [dispositions.py](dispositions.py) and [thresholds.py](thresholds.py) also work offline from Git alone, with the standard library. The latter independently recomputes the scales, matches the grid to the early control ledger, verifies the two-date decisions and repeats the exploratory amplitude changes. [recovery_figure.py](recovery_figure.py) uses only the derived files plus Matplotlib and NumPy.
