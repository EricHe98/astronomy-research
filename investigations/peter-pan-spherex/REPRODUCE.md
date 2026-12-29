# Reproduce the Peter Pan SPHEREx analysis

Run commands from this directory, with assertions enabled and `curl` on the path for the archive stages. The committed tables in [data/](data/) are enough to rerun the analysis and redraw the figure without network access. Rebuilding the sample or the photometry needs public archives, a cache directory, and patience with IRSA.

```sh
python -m pip install numpy==2.5.5 scipy==1.18.1 pandas==3.1.2 astropy==8.0.3 matplotlib==3.11.2 requests==2.34.2
python analysis.py
python figure.py
```

Those versions come from the repository's [requirements.lock](../../requirements.lock). Importing any of the four modules downloads and reads nothing, so the functions can be inspected or tested without side effects.

## Offline replay from the committed tables

Run `python3 verify.py` before writing any tables. It blocks networking and reruns the analysis in a temporary directory, including the original 20,000 permutations and the retrospective checks. The public inputs replay numerical results. The original membership reconstruction, image calibration and flag selection cannot all be recovered from these tables alone.

Run `python3 -m unittest discover -s ../../tests -p test_peter_pan_spherex.py` for the short tests, including the cluster exclusion, pair assignment and mask regressions.


`python analysis.py` reads [sample.csv](data/sample.csv), [spherex.csv.gz](data/spherex.csv.gz), [wise.csv.gz](data/wise.csv.gz), [ben_matches.csv](data/ben_matches.csv) and [confirmed.csv](data/confirmed.csv), [allwise-quality.csv](data/allwise-quality.csv), plus the WISE equal-energy response curves `RSR-W1.EE.txt` and `RSR-W2.EE.txt` in the same directory. The response curves are committed by hand because `archive.py` doesn't fetch them, and the run stops with a clear error when they're missing rather than guessing a band shape. It writes [results.csv](data/results.csv), [spectra.csv](data/spectra.csv), [epochs.csv](data/epochs.csv) and [evidence.json](data/evidence.json) back to `data/`.

The analysis is deterministic. It uses 20,000 permutations per comparison with seed 7, and `--permutations N` changes the count if you want a quicker look. Use `--data-dir DIR` to run against a copy of the tables, which is the safer way to experiment, since the default run overwrites the committed outputs in place. Expect the injections and permutation tests to dominate the runtime. `python figure.py` then redraws [peter-pan-spherex.png](peter-pan-spherex.png) from the four output tables alone, with deterministic jitter, so a redraw doesn't move the stars. It accepts the same `--data-dir` and an `--output PATH`.

A successful replay should land on 462 stars, headline groups of 70 young, 15 old at 10–25 Myr and 39 past 25 Myr, and a conservative Test A tier of Probable. The program prints those counts and tiers when it finishes. Compare `evidence.json` before comparing prose, because every number in the [report](README.md) comes from it or from `results.csv`.

## Verify offline

The offline verification stage is meant to check the committed evidence without an archive cache or network access, in the same spirit as the rest of this repository: recompute what can be recomputed from the released tables, and fail loudly where the stored numbers don't follow. Run it from this directory once the analysis outputs are in place.

```sh
python verify.py
```

Treat a verification failure as a real discrepancy rather than a formatting problem. Check first whether `data/` holds the committed tables or the output of a partial rerun, since `analysis.py` overwrites its four outputs together and a stopped run can leave them from different sittings.

## Rebuild the sample

```sh
python sample.py /path/to/cache
```

This writes [data/sample.csv](data/sample.csv). Two inputs stay committed, because no archive can supply them: [ben_matches.csv](data/ben_matches.csv), the 121 stars recovered from Ben et al.'s figure with their match status, and [confirmed.csv](data/confirmed.csv), the 21 Silverberg/Wang objects in 19 systems. Everything else is fetched and cached.

- Cantat-Gaudin members come from VizieR's Harvard mirror as `cg2020_nodup.vot`, around 180 MB, because CDS Strasbourg was down when the data were first fetched. The explicit probability cut at 0.7 removes nothing today, since the table already starts there, but membership still isn't unique across clusters and catalogue row order matters to later first-row choices.
- 2MASS and AllWISE neighbours come from IRSA TAP uploads, cached under names carrying a digest of the uploaded positions. Changing the member list therefore fetches fresh neighbours instead of silently reusing old ones.
- PARSEC isochrones come from the CMD service as `parsec.dat`, with the intermediate page kept beside it.

Allow a few hundred megabytes for this cache. Masses use each star's own parallax rather than its cluster distance, no colour-magnitude distance cut follows, and the photospheric K−W3 colours are fixed hand-set values from the exploratory work. Those choices are documented in `sample.py` rather than hidden, and changing any of them builds a different reconstruction. Young disks, greedy same-cluster controls and the confirmed systems complete the sample, so a cluster that runs out of diskless members simply leaves some stars without a dedicated control.

## Rebuild the photometry

```sh
python archive.py /path/to/cache
python archive.py /path/to/cache --only spherex
python archive.py /path/to/cache --only wise --workers 16
```

The first command runs the SPHEREx, WISE and AllWISE quality stages, in that order. Everything downloaded stays in the cache, so an interrupted run resumes where it stopped. Allow roughly a gigabyte and an archive-paced sitting rather than a coffee break: the committed SPHEREx table spans 33,058 unique Level 2 files and 199,709 target exposures, even though byte-range reads fetch only small stamps from files of about 68 MB each.

The cache holds Gaia DR4 cones in `gaia/`, IRSA SIA inventories for DR1 and QR3 in `sia/`, per-detector EPSF and WCS-WAVE calibration in `calib/`, one JSON extraction per Level 2 file in `files/`, and WISE TAP replies in `wise/`. Cache names match the exploratory cache, so an existing directory can be passed straight in. That compatibility has a consequence worth knowing. An extraction is keyed by file URL and target ids, and a cone by target id, so changed sample positions or scenes need a fresh cache. Cached extractions containing an `error:` status aren't trusted, whether this program wrote them or the exploratory scripts did.

IRSA throttles hard once a client opens many connections at once, with steady 503s above roughly 16 in flight during the exploratory runs. A semaphore therefore caps Level 2 connections at 12, which `SPX_CONN` can override, while `--workers` only controls fitting threads queuing behind it. Raising `--workers` won't make IRSA answer faster. Files that still fail after four attempts produce `error:` rows in the table and nothing in the cache, so a rerun retries them instead of preserving a gap as missing photometry. A partial download or a failed file is a gap, never a nondetection.

Only IRSA serves the Level 2 files here. The NASA S3 mirror doesn't answer multi-range requests, so each stamp became whole detector rows fetched one request at a time, and that fallback isn't carried. The WISE stage is deliberately raw: AllWISE multi-epoch and NEOWISE-R single-exposure rows arrive in chunks of 25 targets, every row within the query circle stays, and quality cuts belong to the analysis. AllWISE never reported `ph_qual` or `qual_frame`, so the table doesn't invent them.

## Full sequence and what still needs archives

```sh
python sample.py /path/to/cache
python archive.py /path/to/cache
python analysis.py
python figure.py
python verify.py
```

Sample and archive stages need VizieR, IRSA, Gaia and the PARSEC service, and live catalogues can change under them. Compare a rebuilt `sample.csv` and the exposure counts in `evidence.json` before trusting small differences downstream. Analysis, figure and verification need only this directory. The recovered Ben et al. rows and the confirmed-system table are committed inputs, not products of any command here, and the [journal](JOURNAL.md) explains how they were obtained and where they remain uncertain.

Please retain the survey acknowledgments and check the original data-use terms for reuse. The repository license covers the software, while SPHEREx, WISE, Gaia, 2MASS and the other archives keep their own terms.

## Reconstructing the retrospective checks

`python3 archive.py /path/to/cache --only quality` uploads the 119 exact and secure figure matches to the IRSA TAP service and writes every AllWISE source within 0.0014 degrees. The 121 rows represent 119 target cones. The analysis takes the nearest entry to each sample position, requires all matches within one arcsecond and rejects reused designations. A usable band needs photometric quality A or B, contamination flag 0, profile reduced χ² below 2 and an unextended source. Requiring both W3 and W4 is a sensitivity check. This uses the same WISE observations that informed candidate selection.

For the paired test, join each original candidate ID to its comparison star’s `matched_to`, require the same cluster and exclude a pair if either member fails the crowding rule. Compare the difference in `f46` within each pair. Delete one cluster at a time, recompute the median difference and multiply the population standard deviation of those values by √(number of clusters − 1). This describes cluster leverage conditional on the fitted templates. With just seven clusters and non-Gaussian differences it is an approximate uncertainty. To challenge template overlap, `transfer_templates()` rebuilds each reference from other clusters and recalibrates the threshold on all comparison stars. It keeps the observed spectra, the assignment of pairs and the original quality cuts.

The committed SPHEREx extract records rounded times (0.1 d precision) and approximate core flag words. For example, 153,538 fitted rows carry 2,097,150 where the SOURCE bit alone would be 2,097,152. Never decode the rounded numbers as precise bit masks. The original extraction allowed FULLSAMPLE. [IRSA’s Explanatory Supplement](https://irsa.ipac.caltech.edu/data/SPHEREx/docs/SPHEREx_Expsupp.pdf#page=34) excludes such pixels from science. New reductions mask bit 12, version the fit cache by the mask and preserve integer flag words and subday times. The revised pixel mask has **not** been applied to the historical inputs. Rebuild in a separate checkout to compare with those results. The simultaneous detector comparison still uses the shared observation ID, independent of time rounding. A synthetic W1 or W2 value combines many exposures over a visit. Neither its date nor its colour represents one simultaneous pair.
