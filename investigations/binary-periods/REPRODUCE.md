# Replay J0852 and the survey

Use Python 3.12, NumPy, SciPy, pandas, Astropy, pypdf and Matplotlib. Use one BLAS thread for speed. Run inside `investigations/binary-periods`.

```sh
python verify.py
python verify.py --figure
python verify.py --full
```

The default needs no cache or network. It checks the sample and case against the survey velocities, recomputes four benchmark period searches, the main low-frequency families (0.03–2 cycles/day), forecasts, mass function and all night deletions. The figure option redraws the chart. Full mode repeats the 85 searches with adequate sampling, the wide correlated search up to 80 cycles/day and the simulations. Full mode may take several minutes. Keep assertions on. Numerical checks allow minor platform differences.

For a complete rebuild, also install requests and pyarrow. Allow several GB for public survey metadata. Use a fresh cache with WD_METADATA, WD_DESI and WD_SLOAN unset. The shared [velocity extractor](../wd-velocity/velocities.py) and [metadata reader](../wd-velocity/metadata.py) come from this repository. Run in order.

```sh
python census.py
python additional.py
python verify.py --write
python light.py
```

The first step parses the arXiv table and VizieR B tables, fetches the published velocity releases and matches DR20 daily metadata by SDSS identifier. The second fetches 352 files and checks the archival BOSS plate. Check for zero missing visits. BOSS spec-7303-57013-0864.fits SHA-256 is `f6ca6440a2f7e400cdbf543e1188917b287ede26493ae510c3650bdd1b94a54e`. The write step replaces derived evidence. The last step downloads supplementary ZTF DR24 light curves. Archive services, evolving light curves, catalogues and extraction failures are outside the offline check.

In sample.csv, sloan19 counts VAC integrations, sloan20 daily files and desi catalogue exposures. n counts accepted velocities, days distinct integer barycentric days, p and p2 are minutes, k km/s, gain the decrease in χ² and gap the separation to the next local minimum. Blank fit fields mean fewer than five points. In velocities.csv.gz and epochs.csv, S is modern Sloan, D DESI, V unmatched DR19 and B old BOSS. Times are barycentric MJD on the TDB scale (approximate for DESI), s seconds and v and err km/s. Original and sigma preserve the published RVs and errors only where matched. In checks.json each coefficient vector lists period in minutes, baseline, sine and cosine coefficients at MJD 59933, then optional DESI and BOSS offsets in that order. B/D list fitted, 16th, 50th, 84th percentiles for velocity differences. Omit rows list deleted day, best period, semi-amplitude, rival period and χ² gap.
