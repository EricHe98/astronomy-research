# Replay the eruption test

Run from `investigations/helium-eruptions` with Python 3.12, NumPy, SciPy, pandas, Astropy, requests and Matplotlib. For efficient linear algebra use one BLAS thread. From a fresh clone with no archive cache run

```sh
python verify.py --figure
```

This refits all stored event windows, checks the ledger, alternate bands and injection counts, tests the projected image alignment and ground photometry, and redraws the figure. Omit the option to leave the figure untouched. An offline replay starts at the stored flux series and images. Rebuilding the event selection, performing the astrometry and making pixel maps require the public archives.

```sh
python fetch.py
python verify.py --rebuild
```

The network rebuild writes new derived products. Use a separate clone for it. The reference sample used the [MAST sector service](https://mast.stsci.edu/tesscut/), 7 × 7 TESSCut FITS, two-minute SPOC SAP where available from the public STScI bucket, and [ZTF DR24](https://irsa.ipac.caltech.edu/Missions/ztf.html) within 2″. Capture all 30 KL target sectors at 600 or 200 s and all 18 comparison target sectors at 200 s. No 30-minute frames enter the timing search. The 120 s integrations sample each cycle about 13 times. Additional 20 s streams use the same photons and would mainly help with pulse shape. Preserve the original coverage ledger for comparison. A missing or changed data product requires reconciliation before interpreting differences.

- coverage.csv gives each source and sector, accepted samples, times and a digest of TESSCut TIME, QUALITY and FLUX in big-endian f8, i8 and f4 order. The raw FITS header and file creation date are irrelevant to that check. The WCS must still put the same source on the stamp. Only zero QUALITY and complete finite frames enter. We subtract the per-pixel median, subtract the frame median beyond √5 pixels and project onto a 0.7-pixel Gaussian.
- rises.csv lists all contrasts above seven electrons/s retained after the five-day spacing rule. Times are TESS BJD TDB minus 2457000. Zero uses the last upward half crossing around the grid time, with a 0.05 d bracket in all the usable cases. The 60 rows include low-leverage and contaminated rises, not 60 eruptions.
- events.csv.gz gives actual accepted cadences around timed events, including a summed core and an off-source series. The alternative SAP series uses its own aperture, pipeline background and corrected-flux columns. images.csv and wave.csv retain row-major maps of the brightness difference and the 18–36 h modulation in electrons/s. The latter project each pixel's sine and cosine onto the phase at the target. ground.csv.gz stores the good ZTF measurements in magnitudes with HJD minus 2457000. The heliocentric versus barycentric difference is negligible for the multi-hour ground check.
- measurements.csv gives wave scores from −36 through +72 h in six non-overlapping windows, the best late period in minutes, absolute semi-amplitude, other aperture and offset-band scores, time shifts and 256-phase injection counts. p, a and b give band-center amplitudes before, during and after the rise. se columns use deletion of one of eight time blocks. The pct and max columns compare the fractional fits. p36 and p36err give the exploratory 36 h period and within-event uncertainty in minutes. Blanks denote insufficient coverage or an inapplicable test. A 600 s integration attenuates a 25.5 min sinusoid by about 23%, a 200 s integration by about 3%. Absolute scores use the observed wave, injections its observed amplitude and fractional models the sinc correction.
