# Reproduce the eclipse measurement

Use a clean checkout, Python 3.12 (tested with 3.12.14), and a fresh virtual environment. Run from the repository root with that environment active.

```sh
python -m pip install -r investigations/asassn-22gm/requirements.txt
python investigations/asassn-22gm/replay.py --offline
python investigations/asassn-22gm/figure.py  # also redraws directly with zero cache
# Full archive replay, with network access
python investigations/asassn-22gm/replay.py
python investigations/asassn-22gm/replay.py --verify-only
```

The offline command reads only [the reduced evidence](evidence.json) and the installed libraries. It checks the original forecast digest, integrates the eclipse at four exposure lengths, reconstructs the sector stack and deletion error, tests the competing clocks, recomputes the 15 stored geometric costs from the 41 accepted measurements, compares predictions at the other three detectors, profiles a separate blue clock, recomputes both four-line scores and draws [the figure](eclipse.png). It does not re-extract pixels or verify any missing archival coverage. The ASAS-SN dates, ZTF query and ATLAS access limit are recorded in the [journal](JOURNAL.md#retrospective-history-and-priority-check--26-december-2026-utc).

The offline commands only require NumPy, SciPy, pandas, Matplotlib, Astropy and Requests. Beautiful Soup is needed for the archive extraction. Compare the rendered pixels across systems because PNG compression can change the file digest.

No credentials or other project code are needed for the eclipse and spectral replay. The main command fetches public data, prints diagnostics, writes the figure beside the scripts and runs the checks. It caches inputs and intermediate tables only under the ignored `data/cache/wd-fast/j1956/` directory. Allow at least 2 GB of working space. The `--verify-only` command checks a completed cache. Use `--export` to regenerate the reduced evidence and repeat the offline checks from that cache. A failed archive request is a coverage failure. Resume with the same command. Use a fresh checkout to compare against a new archive version. Keep the original cache for comparison.

## What to inspect

| Step | Inputs and products |
|---|---|
| `calibration.py` | The 50 Gaia identifiers and answer key are embedded. Only unlabeled measurement arrays enter the screen. Compare the score digest and injection counts in [the journal](JOURNAL.md). A replay cannot recreate the original blinding. |
| `timing.py` | [ESA Gaia DR4](https://gea.esac.esa.int/archive/) per-detector photometry for the target. Five transit IDs specify the observed edges. Inspect `cycles.csv`, `rivals.csv` and `forecast.json`. Only 51,533 cycles should survive. |
| `cutouts.py`, `optics.py`, `validation.py` | [NASA TESS via MAST](https://mast.stsci.edu/tesscut/) sectors 67, 94, 104, 105, 13 and 27 plus [flight response files](https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/start_s0004/). Check the four 200 s sectors give 36,656 frames. |
| `rivals.py`, `clock_scores.py` | Phase scans, extra dips, alternating cycles, forecast errors, harmonics and χ² gains. See `offsets.csv` and `harmonics.csv`. |
| `location.py`, `neighbour.py` | TESS difference positions, field-star scatter, simultaneous Gaia measurements of 6670750927051623680, image windows and [SkyMapper DR4](https://skymapper.anu.edu.au/). |
| `geometry.py` | `geometric.csv`, `skeptical.csv`, `variable.csv` and `auxiliary.csv`. Visit indices 0–4 follow the order in `timing.py`. Index 4 is the only recovery. The blue discrepancy must remain visible. |
| `spectrum.py` | Two [SDSS DR20](https://www.sdss.org/dr20/data_access/get_data/) BOSS spectra, both full fields and four single-camera products. Rebuild `boss/spectrum.json` after `timing.py`. See the spectral replay below. |
| `physical.py`, `figure.py` | [VizieR](https://vizier.cfa.harvard.edu/), [Montréal tables](https://www.astro.umontreal.ca/~bergeron/CoolingModels/) with pinned checksums, `sizes.csv`, `binned.csv` and `eclipse.png`. |

The Gaia CCD response for this run had uncompressed SHA-256 `f0e3c115a926af1b2e83cab784e8b07f59f535469a1b23fd35b5b935d90685e1`. The journal records the original forecast digest. Floating-point and FITS header differences can change byte hashes. Compare physical values before interpreting a difference. The verification covers signal recovery, integrated light conservation, limiting geometries, recurrence, the held-out prediction, rival periods, neighbour stability and the adverse blue point.

The unit of reproduction is **one object**, including its calibration panel. The target list construction and ranking of the wider search are outside this package. The TESS prediction was fixed before examining those cutouts. The more detailed geometry and auxiliary detector tests came later. Public inputs remain with ESA/Gaia/DPAC, NASA's TESS mission and MAST, SkyMapper, CDS, AAVSO and the original catalogue and model authors.

## Spectral replay

Run `python investigations/asassn-22gm/spectrum.py` after the clock has been built. The full replay already includes this step. The eight files are from BOSS v6_2_1, field 106042, MJD 60558 and 60557, at Las Campanas. The two exposure numbers are 39334 and 39276. SDSS ID 112109926 and catalogue ID 63050396490189932 identify the source. The code checks the SHA-256 of every FITS file and exact agreement of field and single-source arrays. The camera checks add about 366 MB to the two field files of about 62 MB each.

- The star was selected for this project by its Gaia eclipses. A separate wider spectroscopic screen drew attention to the higher-quality spectrum. Here we reproduce the focused **two-night** test. The separate population search and its selection rates are outside the replay.
- `boss/spectrum.json` records each night by MJD. The `nominal` result gives the four-line score and estimates for all eight transitions. Flux units are 10⁻¹⁷ erg s⁻¹ cm⁻², continuum per Å. `line_areas` gives signed equivalent widths with the central deficit included. `controls` gives every field-row test and any synthetic trials. `mask` must be unusable on both nights. `arms` must recover the four lines on unflagged camera pixels.
- For panels E and F, `helium` gives 200 km/s bins. Each line is divided by its linear sideband continuum before averaging the four with equal weight. Error bars use the larger of propagated noise including the fitted continuum and deleting one transition. Adjacent bins share the continuum. In `shapes`, `kms` is the model grid and `mean_percent` is the equally weighted mean contrast from 60558. The fit itself uses unbinned pixels. The two comparison curves on the figure are `ring` and `single_core`.
- Shape parameters in km/s are velocity shift, peak offset or ring speed, Gaussian width, absorption shift and absorption width. Unused entries are placeholders. Each model stores separate fits to the training night, test night and both, plus the improvement per line when forecasting 60557 with the 60558 shape and relative strengths. `models` contains transferred χ² gains and example radii. `balmer` records Hα and Hβ sensitivity and the search across 30 shapes per line.

The 22 December 2026 run used newly downloaded spectra and matched their archive products, then passed the complete replay with cached eclipse data. To verify the repeated measurement, expect four lines on both dates, a reserved score of 9.38 and an independent-camera reduction of the same held-out photons scoring 9.67.
