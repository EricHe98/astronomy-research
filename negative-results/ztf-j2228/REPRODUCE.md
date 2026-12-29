# Reproducing the probable change in J2228's light cycle

From the repository root, run `cd negative-results/ztf-j2228`.

Run from this directory with Python 3.12 and a fresh environment. Run `python replay.py --offline` after installing the requirements for a cache-free check. It validates the sealed forecast digest, the pass and failure decisions, refits the eight plotted seasonal offsets with three rival clocks, reconstructs the physical scales and times of minimum from the stored fits, and redraws the figure from [binned data and timing offsets](timing.json). It cannot repeat the extraction. The full commands below require public archives. The main replay uses only this binary and its immediate field. No tokens or accounts are needed.

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python replay.py --offline
python figure.py  # standalone offline redraw of timing.png
# Full archive replay follows
python calibration.py
python replay.py
```

In PowerShell replace the second line with `& .\.venv\Scripts\Activate.ps1`. The environment pins match the analysis. The main replay takes longer than the optional small control run because it simulates the earlier epochs and scans the residuals repeatedly. Avoid `python -O`, which disables integrity checks. A slow archive can take several minutes. Rerun to reuse completed files.

## What the programs do

- [calibration.py](calibration.py) is a separate, compact repeat of the discovery filter on seven named controls and J2228. It also scrambles nights and injects independent, numerically integrated tidal models. It uses [SNAD's public ZTF DR24 service](https://db.ztf.snad.space/) and takes no periods into the search. This step is optional for reproducing the timing measurement.
- [archive.py](archive.py) reads eight ZTF object IDs from [IRSA](https://irsa.ipac.caltech.edu/Missions/ztf.html), Gaia DR4 1988156068027106304 from [DataLink](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry_ccd.html), [the ESA correction table](https://www.cosmos.esa.int/web/gaia/dr4-coefficients-for-photometric-error-renormalization), the Gaia field within 15″ and [Pan-STARRS DR2](https://outerspace.stsci.edu/spaces/PANSTARRS/pages/298812394/PS1%2BDatabase%2Bobject%2Band%2Bdetection%2Btables) object 167783371127866174 from MAST.
- [replay.py](replay.py) independently locates the 14.27987-minute peak in a sweep of 24–180 cycles/day. [clock.py](clock.py) rebuilds all ten ZTF fits and their year omissions. It checks the frozen file's SHA-256 and compares coefficients with a tolerance of 0.00003 for differences in nonlinear optimization. A rerun never overwrites the sealed predictions.
- [predict.py](predict.py) reproduces the two earlier-epoch experiments, including sign and phase controls. The output [prediction.csv](prediction.csv) includes the strict, inclusive, equal-weight and ESA-corrected tests. Rows overlap. The three Gaia time intervals and the different weighting choices must not be combined as if independent.
- [profiles.py](profiles.py) refits periods and waveforms after the predictions. [compare.py](compare.py) compares conditional predictions on earlier data only. [physical.py](physical.py) tests image motion, residual peaks and physical scales. [figure.py](figure.py) alone redraws the [evidence figure](timing.png) offline. The full replay calls `python figure.py --archive` to rebuild the bins and timing offsets from survey rows, writing the outputs under the cache. PNG encoding can vary even with identical pixels.
- `python replay.py check` compares the four generated tables and [physical.json](physical.json) with the checked-in summaries and checks that a PNG was generated. `python replay.py peak` only repeats the initial frequency search. A complete replay runs both checks. A successful replay must reproduce the **failed** strict Pan-STARRS test. The extra rows pass the same thresholds only in the inclusive check.

The code writes to the ignored `data/cache/ztf-j2228/` under the repository root. To repeat a download, move that cache aside. If a survey changes contents, investigate a mismatch before using regenerated scores. The public raw files are not needed in Git. No part of the replay contacts a person or submits a result.

## Time and flux conventions

ZTF `mjd` marks exposure start. Add half `exptime`. PS1 `obsTime` is already the midpoint in [TAI](https://outerspace.stsci.edu/spaces/PANSTARRS/pages/298812205/PS1%2BFAQ%2B-%2BFrequently%2Basked%2Bquestions). Convert it with Astropy to UTC. Check that the difference is 34 s before July 2012 and 35 s for the rest of these visits. Convert UTC to TDB, apply geocentric light travel using the target direction and check the ZTF daily interpolation against a direct calculation to 2 ms. Omitting the observatory's displacement from the geocenter costs at most 22 ms. Gaia `af_obs_time` is already barycentric. Add 2455197.5 and transform TCB to TDB. All internal dates subtract BJD 2459000.5.

For the ZTF quadratic model define d as days since BJD 2459593.879681941 and x = d / 2751.777109537. In [forecasts.json](forecasts.json) use `clean_quadratic`. The phase in cycles is f d + df x + q x². The first four coefficients multiply cosines of one through four times that phase, the last four multiply sines. For exposure length E seconds multiply harmonic h by sinc(h f E / 86400), with sinc(u) = sin(πu)/(πu). The phase origin is arbitrary. The modeled deep minimum near phase 0.730 is a light minimum, not an assigned conjunction. Use the spread of the omitted years, colors and models in the report before extrapolating.

## Credit

The discovery team is [Burdge et al.](https://doi.org/10.3847/1538-4357/abc261). This work uses observations from the Samuel Oschin Telescope at Palomar as part of the Zwicky Transient Facility, IPAC/IRSA and SNAD, ESA's [Gaia mission and DPAC](https://www.cosmos.esa.int/gaia), and the [Pan-STARRS1 Surveys](https://doi.org/10.48550/arXiv.1612.05560) served by STScI/MAST. The DR4 error coefficients are public data from ESA/Gaia/DPAC/CU5 prepared by Saad Ahmed and Dafydd Wyn Evans. See Evans et al., *Gaia Data Release 4, Photometric calibrations and catalogue*, linked through the ESA documentation.
