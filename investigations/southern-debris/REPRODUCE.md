# Reproduce

`candidates.csv`, `lightcurves.csv`, `decam.csv`, `triage.csv`, and `followup.json` hold every number behind the figure and tables, including rejected DECam frames, every triaged lead, and the per-visit, per-channel, and per-frame results of the four follow-up checks. Bulk downloads stay outside Git.

```sh
pip install pandas numpy pyarrow matplotlib requests astropy scipy astropy-healpix gaiaxpy asassnV3
python search.py sample
python search.py skymapper
python search.py gaia        # maps EDR3 IDs through dr3_neighbourhood first
python search.py visits      # missing DataLink products become empty files
python search.py injections
CACHE=cache python figure.py
```

`search.py` validates TAP responses and refuses XML error pages, which SkyMapper returns with HTTP 200. Expect 69,496 sample stars, 35,080 south of −30°, 63,153 SkyMapper matches, 15,911 screened southern stars, 74 SkyMapper candidates, and 56 Gaia candidates at the headline cuts. Injection checks at 0.6 mag: SkyMapper 6/18/38% among screened stars at 30/100/300 days, Gaia 54/90/97% conditional on entering `vari_summary`, with no control passing on its own. DECam forced photometry lives in `decam.py`; its frame list is `decam.csv`, and frames come from the NOIRLab Astro Data Archive by EXPNUM and MD5.

The follow-up checks are one resumable program, because together they pull several gigabytes and archives drop transfers often enough that restarting from zero isn't a plan:

```sh
python followup.py cache/followup
```

It fetches Gaia per-detector epoch photometry and DPAC's added errors, the eRASS1 upper-limit tables, images, and exposure maps for tiles 358144 and 147135 from HEASARC, 585 SPHEREx DR1 and QR3 cutouts from IRSA, and NOIRLab's InstCal inventory, detector footprints, data-quality masks, and single-detector images for newer frames. Expect 536 usable SPHEREx images for J2352−5459, clean apertures under all 18 DECam fade frames, 31 on-chip exposures for J2352−5459 from 2022 onward and none for J0954−4540, and no soft X-ray counts for either main star. The same program then goes wider: Chandra event files, ASAS-SN V3, Mosaic-2 frames from 2006-2010, Gaia XP synthetic photometry and astrometry, SPHEREx and per-detector Gaia fits for all three stars, and an inventory of the archives that don't cover them. Three details are worth knowing before you change anything. Gaia flag bit 7 marks readings rejected as outliers from the mean, so a real fade sets it and the code keeps it. SPHEREx point-spread functions are normalised by their full extent, since truncated cutouts would otherwise poison a joint fit, and pixels carrying near-zero variance get masked. NOIRLab numbers science detectors from zero in its footprint table while FITS extensions start at one.

Sources are Gentile Fusillo et al. (2021), SkyMapper DR4, Gaia DR4, Vincent et al. (2024), NOIRLab, HEASARC's eRASS1 release with Tubín-Arenas et al.'s limits, IRSA's SPHEREx archive, DES DR2, and VizieR. Repeat the literature checks separately, since a numerical replay can't certify novelty.
