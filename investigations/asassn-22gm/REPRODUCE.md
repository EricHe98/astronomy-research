# Reproduce the eclipse measurement

Use a clean checkout, Python 3.12 (tested with 3.12.14), internet access and a fresh virtual environment. Run from the repository root with that environment active.

```sh
python -m pip install -r investigations/asassn-22gm/requirements.txt
python investigations/asassn-22gm/replay.py
python investigations/asassn-22gm/replay.py --verify-only
```

No credentials or other project code are needed. The main command fetches public data, prints diagnostics, writes the figure beside the scripts and runs the checks. It caches inputs and intermediate tables only under the ignored `data/cache/wd-fast/j1956/` directory. Allow at least 1 GB of working space. The check-only command needs a completed cache. A failed archive request is a coverage failure. Resume with the same command. Use a fresh checkout to compare against a new archive version. Keep the original cache for comparison.

## What to inspect

| Step | Inputs and products |
|---|---|
| `calibration.py` | The 50 Gaia identifiers and answer key are embedded. Only unlabeled measurement arrays enter the screen. Compare the score digest and injection counts in [the journal](JOURNAL.md). A replay cannot recreate the original blinding. |
| `timing.py` | [ESA Gaia DR4](https://gea.esac.esa.int/archive/) per-detector photometry for the target. Five transit IDs specify the observed edges. Inspect `cycles.csv`, `rivals.csv` and `forecast.json`. Only 51,533 cycles should survive. |
| `cutouts.py`, `optics.py`, `validation.py` | [NASA TESS via MAST](https://mast.stsci.edu/tesscut/) sectors 67, 94, 104, 105, 13 and 27 plus [flight response files](https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/start_s0004/). Check the four 200 s sectors give 36,656 frames. |
| `rivals.py`, `odds.py` | Phase scans, extra dips, alternating cycles, forecast errors, harmonics and prior sensitivity. See `offsets.csv` and `harmonics.csv`. |
| `location.py`, `neighbour.py` | TESS difference positions, field-star scatter, simultaneous Gaia measurements of 6670750927051623680, image windows and [SkyMapper DR4](https://skymapper.anu.edu.au/). |
| `geometry.py` | `geometric.csv`, `skeptical.csv`, `variable.csv` and `auxiliary.csv`. Visit indices 0–4 follow the order in `timing.py`. Index 4 is the only recovery. The blue discrepancy must remain visible. |
| `physical.py`, `figure.py` | [VizieR](https://vizier.cfa.harvard.edu/), [Montréal tables](https://www.astro.umontreal.ca/~bergeron/CoolingModels/) with pinned checksums, `sizes.csv`, `binned.csv` and `eclipse.png`. |

The Gaia CCD response for this run had uncompressed SHA-256 `f0e3c115a926af1b2e83cab784e8b07f59f535469a1b23fd35b5b935d90685e1`. The journal records the original forecast digest. Floating-point and FITS header differences can change byte hashes. Compare physical values before interpreting a difference. The verification covers signal recovery, integrated light conservation, limiting geometries, recurrence, the held-out prediction, rival periods, neighbour stability and the adverse blue point.

The unit of reproduction is **one object**, including its calibration panel. The target list construction and ranking of the wider search are outside this package. The TESS prediction was fixed before examining those cutouts. The more detailed geometry and auxiliary detector tests came later. Public inputs remain with ESA/Gaia/DPAC, NASA's TESS mission and MAST, SkyMapper, CDS, AAVSO and the original catalogue and model authors.
