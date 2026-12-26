# Reproduce the LMC localization test

Start in the repository root with Python 3.12. The [locked environment](../../requirements.lock) is shared with the M13 analysis. All commands below assume the virtual environment is active. Run without Python optimization so integrity assertions remain enabled.

```sh
python -m venv .venv
# Activate with .venv\Scripts\Activate.ps1 on Windows or source .venv/bin/activate on Unix.
python -m pip install -r requirements.lock
python negative-results/lmc/check.py
```

The last command only needs NumPy and the files in Git. It checks unique exposures, both failed gates, positions, the aperture sums computed from individual fluxes, controls, recovery trials, optical sensitivity and filter ratios. It cannot check the original pixels without the cache.

## Full replay

```sh
python negative-results/lmc/replay.py
git diff --stat -- negative-results/lmc
```

[The driver](replay.py) runs the scripts in measurement order. It regenerates the derived JSON and plot in place, preserving the committed [follow-up selection](selection.json) as input. Use a clean checkout for comparison. A cold run queries public services. The recorded Roman image requests transferred about 2.41 GB over HTTP including range reads, while the complete local cache occupied about 66 MB. Later runs reuse the cache. With the cache present, check all 167 cutouts and reproduce the detector defect count separately with `python negative-results/lmc/check.py --cache`.

**Storage.** The scripts use the ignored directory `data/cache/lmc/` for catalogs, lookup responses, photometry and compressed image stamps. The observations stay at their source archives. Git contains code, plans, the figure, per-exposure references and compact derived measurements. Keep the original input hashes when comparing later releases. For any future large derived bundle, attach an archive to a tagged release with a checksum and a generation command in Git.

## Where each number comes from

1. [coverage.py](coverage.py) reads the [STScI dataset M list](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/high-cadence-time-series-datasets), MAST Roman WFI program 1018 footprints and the [OGLE LMC tables](https://www.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/ecl/). [coverage.json](coverage.json) records hashes and the selected sample. Exposure start plus 33 seconds and an Earth-based heliocentric correction are used for planning only.
2. [optical.py](optical.py) and [catalog.py](catalog.py) retrieve OGLE light curves, [Gaia DR3](https://cdsarc.cds.unistra.fr/viz-bin/cat/I/355) neighbors and the older OGLE associations via VizieR. [optical.json](optical.json) and [catalog.json](catalog.json) retain the queries and hashes. [timing.py](timing.py) performs the initial [seasonal screen](timing.json).
3. [frames.py](frames.py) uses the repository's [range reader](../../scripts/roman_cutout.py) on public Level 2 ASDF files. The URL pattern is `https://stpubdata.s3.us-east-1.amazonaws.com/roman/public/{program}/L2/{dataset}_cal.asdf`. Manifests for [WFI15](frames_early.json), [WFI14](frames_late.json), [follow-up WFI14](frames_extra.json) and [PID 1006](frames_color.json) include dataset identifiers, versions, ETags, header hashes, stamp origins and SHA-256 digests of the science, quality and error planes. The 201 × 201 stamps are centered between the binaries. For each target we correct the UTC exposure midpoint to heliocentric JD using the header spacecraft position and velocity and the Sun's barycentric position. The current OGLE period and epoch set the phase origin.
4. [field.py](field.py) locates peaks on WFI15 and fits per-frame translations using neighboring stars. [validation.py](validation.py) uses the [fixed early positions](field_early.json) and comparison stars within 8.5″ of the midpoint. Apertures use a 9 × 9 subpixel grid and median sky at 3.5–5.5 pixels. Nonfinite pixels and pixels with either of the two low quality bits set veto a measurement if the aperture covers more than 5% of that pixel. A per-frame median of normalized comparison fluxes corrects common changes. A reported median requires at least three and at least half the window's samples. Unavailable values are null.
5. For missing-light maps, smooth by 0.8 detector pixel, interpolate at 0.04″ spacing and require smoothed valid weight over 0.97. Require at least half the contributing frames in each stack. Fit a circular Gaussian plus constant around the highest residual in the two equal search regions. [reserve.py](reserve.py) verifies the predicted visit indices and roles before fetching the separate set. The [initial results](validation.json) stay distinct from the [follow-up results](extra.json).
6. [multiband.py](multiband.py) checks three independent filter series. [colors.py](colors.py) uses a phase-matched median of I flux within 0.006 cycles of each V observation for the central estimate. With fractional losses dV and dI, the color difference from baseline is −2.5 log10(dV/dI). Conditional mixture diagnostics assume constant, spatially uniform colors of the occulted components. They are illustrative and do not determine the third light.
7. [astrometry.py](astrometry.py) advances Gaia positions with proper motions by 10.9 years and samples six frames per group. [stress.py](stress.py) performs split tests, bootstrap and injection checks with fixed seeds. [figure.py](figure.py) renders the published figure. [check.py](check.py) verifies the results including the failed criteria.

The driver reports the names of changed JSON or PNG files. Compare archive versions and input hashes first. Public services can revise data or row ordering. Floating-point details, fonts and plotting backends can also differ. A successful cached replay verifies consistency with the downloaded inputs. It does not constitute a second implementation or an independent observation.
