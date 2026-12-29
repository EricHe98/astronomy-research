# Reproducing the self-lensing search

From the repository root, run `cd negative-results/self-lensing-sb1`.

## Check the results without a cache

From this investigation directory run `python3 verify.py` with Python 3.12 and its standard library. Run without optimization. The verifier reads the committed files, checks both assignment hashes and both control forecasts, recomputes every inverse-variance stack, reconstructs the fixed validation predictions, checks the discovery-record fingerprints and tabulates the simulations and primary upper bounds. For each repeat, an independent Newton solver checks the companion mass and recomputes the crossing time, lensing height and generous brightness comparison. The verifier also evaluates the five saved fits against the binned discovery and validation data and checks the winning shapes for all 200 repeats. This tests the numbers downstream of extraction. It cannot validate the telescope or re-read an absent light curve.

Run `python3 vet.py --plot` to redraw `pulses.png` offline from those same files with NumPy and Matplotlib (versions below). This path skips archive imports and needs no cache.

The 8.93 MB compressed [decision ledger](evidence.json.gz) is the offline input. It contains per-star orbit and event summaries for both samples, the injections, the two control forecasts and the binned comparisons for repeat triggers. Keeping just the 200 triggers would prevent reconstruction of the denominator, event stacks and sensitivity. The pixel cutouts and full time series stay outside Git.

## Replay from the archives

Use an empty directory outside the repository for `SLB_CACHE`. The full replay is much larger than this report. Allow space for the sector catalogues, thousands of light curves and pixel cutouts. Keep interrupted runs in the same directory. Do not use a cache from a changed query, split, aperture or statistic. Use one invocation per stage and keep the concurrent request counts modest. These are shell commands for a fresh virtual environment.

```sh
export SLB_CACHE="$HOME/astro-cache/self-lensing-sb1"
python3 -m pip install numpy==2.5.5 scipy==1.18.1 pandas==3.1.2 astropy==8.0.3 requests==2.34.2 matplotlib==3.11.2 tess-point==0.9.5.post1
python3 sectors.py
python3 orbits.py
python3 light.py D
python3 calibrate.py D
python3 light.py V
python3 calibrate.py V
python3 inject.py
python3 identify.py
```

The discovery control file and split already exist in Git. Replay checks them rather than replacing them. On the original run these were separate commits. Order matters. Do not run validation if the assignment, control recovery or input arrays differ. The original calculation used CPython 3.12.14 on Windows with one BLAS thread. Platform-dependent last-digit changes to a nonlinear orbit fit can require inspection.

```sh
for group in dwarf other
do
  python3 hunt.py "$group" complete 6
  python3 hunt.py "$group" final 4
  python3 hunt.py "$group" validate 4
  python3 hunt.py "$group" validate_final 3
  python3 population.py "$group"
  python3 vet.py "$group"
done
python3 verify.py --assemble
python3 verify.py
```

Run assembly on a working copy. This step rebuilds the primary ledger and preserves any released secondary results until the secondary replay below. Preserve the released ledger for comparison. Review and retry transient download failures before either finalization step. Never promote a missing or unscorable reserved window by moving the clock. The original search batched complete discovery fits as products became available. The optional `ready`, `rescue` and `fill` modes reuse partial discovery batches. A locked source cannot be optimized again. `cutouts.py dwarf` optionally stages late-sector discovery products only.

## Input trail

- [Gaia DR4 TAP](https://gea.esac.esa.int/tap-server/tap/) runs the named blocks in [sample.adql](sample.adql) asynchronously. The exclusions are in SQL. The mass function, gravity fallback and unit conversions are in [orbits.py](orbits.py). The stellar cross-match uses batches of up to 1,000 Gaia IDs. The epoch-RV product comes from the ESA data server. The radial-velocity model uses positive recession and converts TCB to TDB. TESS times are BJD TDB minus 2,457,000. Exposure lengths and search offsets are in days.
- [Sector assignments](split.csv) use Gaia sky positions and tess-point, with [MIT times](https://tess.mit.edu/observations/) and selected [MAST time inventories](https://archive.stsci.edu/tess/bulk_downloads.html). Script files from the archive are parsed as text. They are never executed. Use the dates and exceptions in [JOURNAL.md](JOURNAL.md). A footprint is an opportunity, not a measurement.
- [TESS-SPOC](https://archive.stsci.edu/hlsp/tess-spoc), [QLP](https://archive.stsci.edu/hlsp/qlp), standard short cadence and [TESSCut](https://mast.stsci.edu/tesscut/) use the product selection and masks documented in the journal. Science hashes cover the selected flux column, times, quality flags, identity and cadence for light curves. Cutout hashes include the image cube, time corrections, quality, sky-to-pixel position, cadence and target identity. Values are little-endian float64 with canonical NaNs or int64 for flags. Container headers, ZIP metadata and download timestamps never set acceptance.
- The compressed JSON is a derived record. The secondary split is stored as CSV text in `secondary.manifest`, and `secondary.stars` follows the primary schema without simulations. `stars` is keyed by decimal Gaia ID. Each row contains the orbit, discovery fit D, optional validation V and input digests. An absent V means no discovery trigger. A null fit means inadequate support. `failed` lists unavailable sectors, including detector-edge failures. Every original joint pass gets an audit. The two controls have a separate ledger. Figure profiles are rows of normalized time, brightness in parts per thousand, approximate error, cadence count and sector count.
- For each sampled star, the three phase trials record scoreable D and V, a discovery flag, original pass and balanced pass. Injection rows at 0.2, 0.4, 0.7, 1.0, 1.5 ppt and the physical prediction contain discovery, original pass, correct timing, and correct timing plus balance. `geometry` weights the last response by the transit probability. A missing upper limit means that the conservative bound reaches or exceeds the entire population.

## Additional checks and secondary run

For three illustrative targets, [vet.py](vet.py) also records aperture light curves, when present, by hashing the unfiltered SAP values separately. It tests the individual Gaia velocities and the G < 20 neighboring field within 108 arcsec, retaining neighbors within 63 arcsec. The center and dip windows are retrospective. The fits in panels A, B, E and F are descriptive. E and F use the same vertical limits. Panel C shows median points with 800 sector resamples. Panel D shows the larger of the one-standard-error target scatter and a jackknife by first discovery sector. That error check does not remove shared calibration across later sectors.

The second run started after establishing the primary record. Rebuilding the secondary sample reads local QLP catalogues again for a separate ID match. Its manifest is recreated outside Git and checked against the digest committed in the journal. The combined TAP clause exceeded the anonymous timeout, so the code evaluates the same cuts in disjoint ranges. The secondary scan does not adjust primary counts or fit a new rate.

```sh
python3 sectors.py --secondary
python3 orbits.py --secondary
python3 identify.py --secondary
for group in fast faint
do
  python3 hunt.py "$group" complete 6
  python3 hunt.py "$group" final 4
  python3 hunt.py "$group" validate 4
  python3 hunt.py "$group" validate_final 3
  python3 vet.py "$group"
done
python3 verify.py --assemble --secondary
python3 vet.py --plot
python3 verify.py
```
