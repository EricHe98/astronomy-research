# Reproduce the Kepler-451 test

Run at the repository root with Python 3.12. The work used Python 3.12.14 and the [locked dependencies](../../requirements.lock). The executable can be replaced by the Python in an activated environment.

```sh
python -m pip install -r requirements.lock
python investigations/kepler451/check.py
```

The offline check uses NumPy and pandas. It fits the released target measurements independently with a column for each season, checks all signed season counts and control percentiles, reconstructs the aperture excess, tests the geometric inequality on a grid, verifies both failed Roman gates and checks figure and report links. The fitted-flux and absolute contrast tables are small enough to inspect without a network connection. It does not redownload raw photons.

## Full public replay

```sh
python investigations/kepler451/replay.py
```

Use a disposable checkout for a fresh replay. The script updates the evidence files in place. Local cache hits are reused. A cold run uses the public archives below, many small HTTP requests and several GB of cumulative transfer. It needs no private repository or access token. It deliberately stops on a changed control decision. Do not run the F158 target step. If a future catalogue or product version changes the result, compare the manifests and record a new release. The MAST query is live. Compare the footprint hash and identifiers with this snapshot before accepting a later rerun.

The original run retrieved the public products in stages. A complete replay through [replay.py](replay.py) then used that cache, including the same failed Roman gate. It reproduced all 51 CSV, JSON and PNG outputs with identical hashes after text line-ending normalization. The original network requests were not repeated in an empty cache for this check. The three PNGs are rendered by [figures.py](figures.py), with deterministic resampling and local fonts from Matplotlib. Machine-specific rendering can differ.

## What lives where

Full ASDF products remain at STScI. The WFI reader uses byte ranges. Cutouts, WISE source tables and filter response files stay under ignored `data/cache/kepler451/`. The tracked files contain source and exposure identifiers, selection flags, reduced measurements and compact results. Use the full Gaia identifiers as strings when reading the tables. No external store needs a write token.

| Step and code | Inputs, evidence and check |
|---|---|
| [Preflight](preflight.py) and [time audit](infrared_times.py) | [MAST Roman](https://mast.stsci.edu/portal/Mashup/Clients/Mast/Portal.html), program 1043 Level 2 WFI imaging, [Gaia DR3](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=I/355/gaiadr3) and [2MASS](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=II/246/out). [Metadata digests](metadata.json), [timestamps](time_audit.json), [positions](comparisons.csv), [all hits](windows.csv), [prediction grid](predictions.csv) |
| [Prior work query](prior.py) | [Catalogue query results](prior.json). VizieR position in degrees, cone radii in arcseconds. IRSA TAP tables and fields are explicit in code |
| [IRSA fetch](wise_fetch.py) and [fixed-clock fit](wise_test.py) | [IRSA](https://irsa.ipac.caltech.edu/), neowiser_p1bs_psd and allwise_p3as_mep. [Request and content hashes](wise_files.csv) exclude transient header paths. [W1](w1_target.csv) and [W2](w2_target.csv) include rejected measurements. Times are UTC MJD and Earth-based BJD. Flux units in these two tables are relative to magnitude 13. Signed amplitudes in all fit tables are fractions |
| [Roman acquisition](roman_frames.py) and [shared ASDF reader](../../scripts/roman_cutout.py) | Each filter and stage has a manifest, e.g. [F213 target](F213_target_files.json), [F184 comparisons](F184_controls_files.json) and [F158 comparisons](F158_controls_files.json). They record S3 URL, version, ETag, header and pixel hashes, origin, coordinates and source order |
| [Roman calibration](roman_calibrate.py) and [mask transfer](mask_test.py) | Photometry, visits and slopes in three tables per band. The ring key gives the inner radius in pixels. The [advance decision](mask_advance.json) is false. There is deliberately no F158 target extraction |
| [Field image](field.py) and [closer peak](context.py) | [Image origin and hashes](field.json), [additional cutouts](context_files.csv) and [all four peaks](context.csv). Field display uses an inverse hyperbolic sine stretch. The peak audit is in detector units, without a magnitude calibration |
| [Uncertainty budget](budget.py) and [phase check](phase_stability.py) | [Season ledger](seasons.csv), [alternative frequencies](aliases.csv), [split phases](phase_stability.csv) and [full budget](budget.json). Grouping years in pairs of consecutive half-year seasons preserves the original seasonal means |
| [Apertures](aperture_fetch.py) and [spatial test](spatial.py) | [Content hashes](aperture_files.csv), [W1](w1_apertures.csv) and [W2](w2_apertures.csv), [growth fits](growth.csv), [Gaussian examples](aperture_models.csv), [motion tests](centroids.csv). Radius codes 1, 2, 3 denote 5.5, 8.25, 11″. Measurements are mJy before aperture corrections. Position changes are in arcseconds. Delta ratios for flat controls can diverge, so the control test uses a linear difference |
| [Physical calculation](disk.py) | [Filter sources and hashes](disk.json) and [all disk cases](disk_cases.csv). Absolute flux differences are in mJy. Trial temperatures are in kelvin |
| [Plots](figures.py) and [offline checks](check.py) | [Binned values](phase_bins.csv), [orbit](light.png), [mask test](masks.png), [location](location.png). Seeded bootstrap and season rotations |

The source data are credited to the Roman Space Telescope team and STScI/MAST, NASA/JPL-Caltech WISE and NEOWISE via IPAC/IRSA, 2MASS, ESA Gaia and DPAC, CDS/VizieR and the cited catalogue authors. The [report](REPORT.md) identifies the original discoverers, methods and published model inputs.
