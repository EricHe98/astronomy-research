# Reproduce

`lightcurves.csv` holds every point behind the figure's Gaia G and SkyMapper series, and `candidates.csv` holds the three candidates with their identifiers and event summaries. Bulk downloads stay outside Git.

## Rebuild the search

```sh
pip install pandas numpy pyarrow matplotlib requests
python search.py sample      # Gentile Fusillo catalogue -> southern sample
python search.py skymapper   # DR4 master + photometry + images, then the screen
python search.py gaia        # vari_summary for the southern sample, then candidates
python search.py visits      # DR4 visit photometry for candidates and controls
python search.py injections  # SkyMapper and Gaia recovery experiments
```

The SkyMapper download is about 1.55 million photometry rows in batches of 300 object IDs and resumes by file, so an interrupted run can simply be restarted. Gaia's TAP service needed batches of 1,000 source IDs for `vari_summary`; a single joined query over the southern sky timed out. Visit photometry comes from ESA DataLink one source at a time and takes roughly half a minute per star, so the candidate and control sets together run to about an hour even in parallel.

Expect 69,496 sample stars (35,080 south of −30°), 62,052 SkyMapper matches, 15,707 southern stars screened, 7,806 southern Gaia variables, and candidate lists of 73 and 56. The injection experiments use fixed seeds; the SkyMapper figures to check are 10/24/55% recovery for a 0.6 mag event at 30/100/300 days, and the Gaia control set should return no candidate among 117.

## Sources

[Gentile Fusillo et al. (2021)](https://doi.org/10.1093/mnras/stab2672) for the sample, [SkyMapper DR4](https://skymapper.anu.edu.au/) and [ESA Gaia DR4](https://gea.esac.esa.int/archive/) for photometry, [Vincent et al. (2024)](https://doi.org/10.1051/0004-6361/202347694) via VizieR for spectral types, and SIMBAD, VSX, ASAS-SN Sky Patrol V3, and NEOWISE for the checks that mostly failed. Repeat the literature checks separately; a numerical replay can't certify that a result is new.
