# Reproduce the M13G analysis

Run commands from the root of this repository. The quick check reads only the distributed files. The automated pixel-level run downloads several gigabytes and writes to a new directory under `scratch/`. The manual commands write to the current checkout. Use a fresh working tree for a manual run because extra cached images can change the sample.

## Full October and systematic error audit

The original 90-frame pilot remains frozen. The expanded 719-frame comparison has its own output names. From the repository root with the locked environment, the offline commands are

```sh
python scripts/m13_october.py
python scripts/m13_error_budget.py
```

The first command checks all six method hashes, reconstructs the pilot stride and compares the complete and complementary exposure lists. It refits the raw differential flux and the nuisance columns retained in the two compact October tables. The second recomputes the block and model sensitivity, comparing the one-peak, two-peak and combined fits. It regenerates [the figure](evidence/m13_full_comparison.png). The November basis and signed map allow this step to run without image downloads.

To start from archive pixels, first complete the original `--pixels` run described below, then run

```sh
python scripts/m13_october.py --fetch
python scripts/m13_error_budget.py --export-november scratch/m13g-run
```

The October script caches 97-pixel stamps in the ignored `scratch/m13g-october/data/cache/stamps/` directory. Use `--cached` instead of `--fetch` to repeat both image reductions without network access. The November argument names the earlier run directory. Input rows must match the original ledgers. The [audit table](evidence/m13_october_selection.csv) records the pilot, quality decisions and SHA-256 of the concatenated data, error, DQ and DQ2 plane bytes, in that order. Two boundary rows have only coordinates. For every available stamp the code checks the archive version, ETag, header digest, timing and individual plane hashes. The released tables keep input rows, signed fluxes, exposure lengths and trend columns. Use normal Python with assertions enabled.

Expected results are 719 and 629 fitted frames, with semi-amplitudes of 0.06211 and 0.06160 µJy. The nominal full-sample phase is 0.72977. The [sensitivity estimates](evidence/m13_error_budget.json) are broader than the formal fit errors. Original commands below continue to reproduce the 90-frame pilot.

## 1. Check the released light curves offline

```sh
python scripts/reproduce_m13g.py
```

The runner checks the hashes of the original six method files, then calls [the standard-library light-curve check](scripts/check_lightcurves.py). It recalculates orbital phase from the barycentric times and the [radio ephemeris](seeds/m13.csv). It fits sine and cosine coefficients including exposure integration, checks the spatial ranks against the saved statistics and matches the November exposure IDs, versions and science hashes across the ledgers.

```text
2026-10: 90 exposures, 0.06572 uJy, phase 0.72550, 0/235 controls at least as high
2026-11: 721 exposures, 0.05906 uJy, phase 0.71343, 0/268 controls at least as high
November minus October: -0.01207 cycles. November ledgers agree.
```

In each [October](evidence/m13_G_10_lightcurve.csv) and [November](evidence/m13_G_11_lightcurve.csv) row, `bmjd_tdb` is barycentric modified Julian date on the TDB scale. Phase zero is the pulsar’s ascending node. `flux_uJy` is reference-subtracted flux. `nuisance_corrected_uJy` removes the trends estimated jointly with the orbital terms. This quick check uses those fitted trends. Re-estimating them, the blocked uncertainties and the visit sign test requires the pixel-level procedure.

## 2. Rebuild the main result from Roman exposures

The analysis environment was Python 3.12.14 on Windows. Create and activate a fresh virtual environment, then install the pinned packages. Use Python’s normal mode with assertions enabled.

```sh
python -m venv .venv
```

In PowerShell use `.\.venv\Scripts\Activate.ps1`. In a POSIX shell use `. .venv/bin/activate`. The package versions reflect the Windows environment.

```sh
python -m pip install -r requirements.lock
```

### Automated run

```sh
python scripts/reproduce_m13g.py --pixels
```

Use `--plan` alone to inspect the commands offline. The runner starts with a clean `scratch/m13g-run/` containing scripts, seeds and input ledgers. It downloads public cutouts, runs the twenty steps below and compares the October, November and native-pixel sample sizes, amplitudes, phases and uncertainties with the release. It also checks the November decision. A disagreement or failed command produces a nonzero exit. The original evidence remains untouched.

Use `--pixels --run-name repeat-2` for another run. To resume an interrupted download, change to the existing run folder, repeat the failed command and continue down the manual list. The manual sequence ends with the light-curve check. The automated run also compares freshly generated values with the original release.

### Manual run

The commands below use the supplied [inventory](evidence/m13_inventory.csv), [header ledger](evidence/m13_headers.csv), Gaia calibrations and [Hubble neighbors](evidence/m13_hugs_neighbors.csv). Section 3 explains how to regenerate the auxiliary inputs. Each cutout request checks the public archive version. The November target alone required 6.32 GB of HTTP range reads for 728 products totaling 151 GB. Downloads resume by skipping completed stamps.

```sh
python scripts/m13_stamps.py --month 10 --stride 8
python scripts/m13_stamps.py --month 11 --control-field --stride 8
python scripts/m13_coverage.py
python scripts/m13_reduce.py --field G --month 10
python scripts/m13_validation.py diagnostics --field G --month 10
python scripts/m13_reduce.py --field Gcontrol --month 11
python scripts/m13_validation.py calibrate
python scripts/m13_stamps.py --target G --month 11 --long-visits --workers 8
python scripts/m13_verify_holdout.py
python scripts/m13_reduce.py --field G --month 11
python scripts/m13_validation.py diagnostics --field G --month 11
python scripts/m13_review_products.py
python scripts/m13_native_check.py
python scripts/m13_native_injections.py
python scripts/m13_epoch_prediction.py
python scripts/m13_instrument_checks.py --month 10
python scripts/m13_instrument_checks.py --month 11
python scripts/m13_waveform.py
python scripts/m13_decision.py
python scripts/check_lightcurves.py
```

The November sample covers eight WFI14 visits. Six high-gain antenna moves and one failed registration leave 721 exposures. The [decision file](evidence/m13_nov_decision.json) should show all twelve checks passing. NumPy may warn about all-NaN slices when masked image borders have no samples. Check the reported frame counts and compare against the released numerical values, allowing for small floating-point differences across platforms.

The test definition and five reduction files were fixed in the original local analysis before measuring the November target. The identifier `10f4cac` in the decision file refers to that local version. This standalone snapshot uses [SHA-256 hashes](evidence/m13_method_sha256.json) of those six files with LF line endings. These establish file identity only. The timing of the freeze was not publicly certified. The verification script also compares each November header and all four uncompressed cutout arrays against the published ledgers.

## 3. Audit the auxiliary inputs

The following commands can run after section 2 in the same checkout. To incorporate refreshed calibrations in the downstream outputs, repeat section 2 in that checkout. The same image downloads will be reused. The two full pilot images check the cutout reader against full detector arrays. On platforms without `curl.exe` use `curl` with the same arguments.

```sh
python scripts/m13_sources.py
python scripts/m13_stamps.py --month 10 --limit 1
python scripts/m13_pilot.py
curl.exe --fail --output data/raw/r0105502001001008001_0001_wfi14_f146_cal.asdf https://stpubdata.s3.us-east-1.amazonaws.com/roman/public/1055/L2/r0105502001001008001_0001_wfi14_f146_cal.asdf
python scripts/m13_pilot.py --november
python scripts/m13_radio_check.py
python scripts/m13_timing_check.py
python scripts/m13_hubble.py
python scripts/m13_hst_limits.py
python scripts/m13_stamps.py --month 10 --filter F087 --control-field
python scripts/m13_stamps.py --month 11 --filter F087 --control-field
python scripts/m13_color_screen.py
```

The [input manifest](evidence/m13_inputs.json) pins the visit list, reference package, Gaia rows and October pilot. The radio check used ATNF 2.9.0. New catalog versions, revised archive products or unavailable endpoints may prevent exact replay. The [timing check](evidence/m13_horizons_check.json) compares six epochs with JPL Horizons. The F087 comparison tests whether these data can yield a meaningful color.

## 4. Optionally audit the live MAST inventory

Use a separate fresh checkout for this step. It queries current services and may change the sample. The original visit filter and footprint checks selected 1,700 distinct Level 2 products across the two catalog positions. The header script resumes from its existing ledger. For a fresh header query, move the supplied `evidence/m13_headers.csv` aside in the audit checkout before running the last command.

```sh
python scripts/m13_sources.py
python scripts/m13_inventory.py
python scripts/m13_inventory.py --products
python scripts/m13_headers.py
```

Compare the new inventory and product versions with the [released products](evidence/m13_products.csv) before interpreting differences. The original reduction used romancal 1.2.0 and CRDS `roman_0104.pmap`.
