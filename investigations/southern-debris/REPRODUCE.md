# Reproduce

`candidates.csv`, `lightcurves.csv`, `decam.csv`, and `triage.csv` hold every number behind the figure and tables, including rejected DECam frames and every triaged lead. Bulk downloads stay outside Git.

```sh
pip install pandas numpy pyarrow matplotlib requests astropy
python search.py sample
python search.py skymapper
python search.py gaia        # maps EDR3 IDs through dr3_neighbourhood first
python search.py visits      # missing DataLink products become empty files
python search.py injections
CACHE=cache python figure.py
```

`search.py` validates TAP responses and refuses XML error pages, which SkyMapper returns with HTTP 200. Expect 69,496 sample stars, 35,080 south of −30°, 63,153 SkyMapper matches, 15,911 screened southern stars, 74 SkyMapper candidates, and 56 Gaia candidates at the headline cuts. Injection checks at 0.6 mag: SkyMapper 6/18/38% among screened stars at 30/100/300 days, Gaia 54/90/97% conditional on entering `vari_summary`, with no control passing on its own. DECam forced photometry lives in `decam.py`; its frame list is `decam.csv`, and frames come from the NOIRLab Astro Data Archive by EXPNUM and MD5.

Sources are Gentile Fusillo et al. (2021), SkyMapper DR4, Gaia DR4, Vincent et al. (2024), NOIRLab, and VizieR. Repeat the literature checks separately, since a numerical replay can't certify novelty.
