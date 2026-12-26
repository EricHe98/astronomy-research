# Reproduce

`candidates.csv`, `lightcurves.csv`, `decam.csv`, `triage.csv`, and `followup.json` hold every number behind the figure and tables, including rejected DECam frames, every triaged lead, and the per-visit, per-channel, and per-frame results of the follow-up checks. Three of those files are committed inputs rather than script output: `candidates.csv`, `lightcurves.csv`, and `triage.csv` record the search and manual triage, the CatWISE and XP summary values in the journal were checked by hand, and neither `figure.py` nor `search.py` regenerates them. The scripts regenerate the search candidates, injections, `followup.json`, the DECam mask columns, and the figure. Bulk downloads stay outside Git.

```sh
pip install pandas numpy pyarrow matplotlib requests astropy scipy astropy-healpix gaiaxpy asassnV3
python search.py sample
python search.py skymapper
python search.py gaia        # maps EDR3 IDs through dr3_neighbourhood first
python search.py visits
python search.py injections
python figure.py             # committed tables only, no cache needed
python -m unittest test_followup
```

`search.py` validates TAP responses by their expected column names, so it refuses SkyMapper's HTTP-200 XML error pages without rejecting Gaia's valid one-column `SELECT source_id` response. Query cache files carry a hash of the full query where there's a query string, or of the defining parameter tuple for NOIRLab inventory searches, rather than a bare name or batch offset, and downloads have to look like the format they promise before they enter the cache. Expect 69,496 sample stars, 35,080 south of −30°, 63,153 SkyMapper matches, 15,911 screened southern stars, 74 SkyMapper candidates, and 8,234 Gaia variables with 76 candidates at the headline cuts. That Gaia count includes recovered identifiers — 7,805 variables and 56 candidates keep their EDR3 IDs, while 429 and 20 come through `dr3_neighbourhood` — and all 76 candidates appear in `triage.csv`. My clean replay on 26 December ran every stage from empty caches. It reproduced the sample, SkyMapper (63,153 matches, 1,573,395 photometry rows, 74 candidates), Gaia, visits (150 candidate/neighbour IDs and 120 controls), and injections, with every headline candidate already in `triage.csv`. Injection checks at 0.6 mag: SkyMapper 6/18/38% among screened stars at 30/100/300 days, and Gaia cadence-proxy pass rates of 54/90/96% conditional on entering `vari_summary`, with no control passing on its own. DECam forced photometry lives in `decam.py`; its frame list is `decam.csv`, and frames come from the NOIRLab Astro Data Archive by EXPNUM and MD5.

The follow-up checks are one resumable program, because together they pull several gigabytes and archives drop transfers often enough that restarting from zero isn't a plan:

```sh
python followup.py cache/followup
```

It fetches Gaia per-detector epoch photometry and DPAC's added errors, HEASARC eRASS1 upper-limit tables, images, and exposure maps for three tiles (358144, 147135, and 104162), 2,083 SPHEREx DR1 and QR3 cutouts across the three stars from IRSA, and NOIRLab's InstCal inventory, detector footprints, data-quality masks, and single-detector images. Expect 536 usable SPHEREx images for J2352−5459, clean apertures under all 17 passing DECam fade frames, 31 on-chip exposures for J2352−5459 from 2022 onward and none for J0954−4540, no soft eROSITA counts for either main star, and `1eRASS J064618.3−710638` at 107.5″ from J0646−7107 in the clean 2′ cone. The same program then goes wider: Chandra event files as qualitative corroboration only, ASAS-SN V3 with a cross-field bright-night check, Mosaic-2 frames from 2006–2010, Gaia XP synthetic photometry and astrometry, and an archive inventory that records TAP parse errors instead of turning them into zeroes.

A few details are worth knowing before you change anything. Gaia flag bit 7 marks readings rejected as outliers from the mean, so a real fade sets it and the code keeps it, while missing detectors stay missing in contiguous-detector tests. SPHEREx point-spread functions are normalised by their full extent, pixels carrying near-zero variance get masked, and anchor scatter enters the channel errors. NOIRLab numbers science detectors from zero in its footprint table while FITS extensions start at one, footprint margins apply `cos(dec)` to right ascension, and new DECam frames need at least 20 reference stars. The empty-cache follow-up replay downloaded about 12 GB and reproduced `decam.csv` byte for byte. Its `followup.json` matched every measurement within floating-point noise, apart from three new ASAS-SN epochs and a Gaia TAP scene ordering that the code now sorts explicitly; the replay also caught NOIRLab serving some Mosaic-2 frames as gzip under a `.fits` name. The figure omits Gaia BP entirely because fourteen wild readings would set the axes; it redraws from committed tables, in J2352, J0954, J0646 order, with an eROSITA limits panel.

Sources are Devine (2026, `doi:10.5281/zenodo.24904919`) for J2352−5459's prior report, van Roestel and colleagues (2026, arXiv:2609.08923) for the ZTF rate and southern gap, Gentile Fusillo and colleagues (2021), SkyMapper DR4, Gaia DR4, Vincent and colleagues (2024), NOIRLab, HEASARC's eRASS1 release with Tubín-Arenas and colleagues' limits, Rodriguez and colleagues' Table 2, IRSA's SPHEREx archive, DES DR2, and VizieR. Repeat the literature checks separately, since a numerical replay can't certify novelty — that's how Devine's report should have been caught earlier.
