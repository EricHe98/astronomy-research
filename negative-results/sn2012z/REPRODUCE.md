# Reproduce the SN 2012Z measurement

## Offline, from the repository root

Tested with Linux Python 3.12, NumPy 2.5.5, SciPy 1.18.1, Astropy 8.0.3, pandas 3.1.2 and Matplotlib 3.11.2. The archive path also uses requests 2.34.2. Install the dependencies ahead of time. No archive cache or credentials are needed for the following commands.

```sh
cd negative-results/sn2012z
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
python3 verify.py
python3 figure.py
git diff --check
```

The verifier refits the central scene in 188 frames, reconstructs both green tests, visits, position profiles, band covariance, blackbody comparisons and perturbations. It recomputes the required S1 alternative using the Schwab Table 1 ratios, tests a full model point source against the truncated observed cores, injects the latter at the SN position in both reductions, fits a fading 2019 source with and without added hot light, and tests the 8,000 K green excess. It checks exposure counts, the registration of the additional bright epoch, injection performance, signed contrasts and reported fluxes. The figure redraws from the same files. Re-estimating registration or measuring off-site controls from their pixels requires the online path.

## What the files contain

* `exposures.csv` has one row per registered exposure. Use the root `f` with the suffix `_flc.fits`. Times are UTC exposure starts in MJD, durations in seconds. Label 2013a denotes January, 2013 denotes June. The edge distance is geometric, not a valid-pixel count. The SHA-256 covers the Astropy-serialized SCI extension header, row-major big-endian float32 SCI and int16 DQ cutouts, in that order. A new HST calibration can change it.
* `scene.npz` holds a compact detector-level measurement at the explosion position. Slice `data` from offset through offset + count (exclusive) for x and y offsets in native pixels and counts in electrons. These are finite zero-DQ samples in a 25 × 25 box, with no interpolation over missing pixels. Multiply row vectors of east and north displacement in 50 mas units by the 2 × 2 matrix with rows (a,b) and (c,d) to get detector offsets. Array `k` holds local oversampled spline coefficients in units of 0.00001. Multiply the interpolated profile by `e_njy` for electrons per nJy. The aligned `donor` array gives electrons per nJy for the nearest pixel-phase empirical core at each unmasked sample in the 2005, 2006, 2019 and 2025 exposures. Other epochs contain zeros. The historical control table uses a separate green-only set. The three- to ten-pixel energy ratios for these additions use ACS ISR 2020-08 Table 3 (blue 0.793/0.907, green 0.796/0.914, red 0.770/0.914).
* `field.csv.gz` records all 204 positions in each of 15 epoch/band combinations, including unused brighter stars and offsets. Missing means unmeasured. The aperture column covers ACS. The native fits include 2020 but skip 2006. The control fits require at least six usable central samples per included exposure. For this reason id 0 in the control table is a diagnostic, not a replacement for the all-frame source fit. Four ACS green epochs include known additions and the recovered change on the subset with donors. Use the 2016 peaks below 100 nJy to define the 82 controls throughout.
* `response.csv` has normalized F435W, F555W and F814W weights at 3550 through 11050 Å in 100 Å steps. Integrate the [SVO photon responses](https://svo2.cab.inta-csic.es/theory/fps/) with weights proportional to transmission × dλ/λ. Vega conversions in the baseline check are approximate.

## Rebuilding from public exposures

Use a separate disposable clone with an empty cache. Several intermediate files are reused by name. From the study directory with the environment above, run

```sh
epochs="2005 2006 2010 2013 2013a 2014 2016 2018 2019 2020 2025"
python3 obtain.py $epochs
python3 register.py $epochs
python3 scene.py --export --late
python3 aperture.py --late
python3 controls.py --late
python3 physics.py
python3 verify.py
python3 figure.py
```

This replays all dates together. For the historical sequence see the [design](https://github.com/EricHe98/astronomy-research/tree/435bdd1c454527e3c8bee7aba07e5559dceef784/investigations/sn2012z) and [locked predictions](https://github.com/EricHe98/astronomy-research/tree/006dde573e1354245ef976349ad2e2e7f143ed32/investigations/sn2012z). The January 2013, September 2020 and 2010 checks came later.

1. `GROUPS` in `obtain.py` is the explicit exposure list from the [ESA Hubble archive](https://hst.esac.esa.int/). Match observations and associations for NGC 1309, N1309 and SN2012Z to footprints at 50.522485°, −15.387483° in the three ACS filters and their WFC3 optical comparisons. The journal lists omissions. The code reads calibrated FLC sections from STScI's public S3 mirror or MAST by HTTP byte range. The local region extends up to 300 pixels either side in x and 211 in y. Downloads and registration products stay under the ignored repository `data/cache/`.
2. Start from SIP, omitting detector lookup-table corrections, and refine locally with a six-parameter transformation using the 2016 reference outside 0.8″. Select the local [Anderson HST1PASS](https://www.stsci.edu/~jayander/HST1PASS/LIB/PSFs/) profile using the field stars. ACS includes focus variation, UVIS uses the standard library. Use PHOTFLAM and PHOTPLAM, local pixel area and the 10-pixel normalization. The ACS encircled fractions are 0.907, 0.914, 0.914 ([ACS ISR 2020-08](https://www.stsci.edu/files/live/sites/www/files/home/hst/instrumentation/acs/documentation/instrument-science-reports-isrs/_documents/isr2008.pdf), Table 3). UVIS green and red use approximate 0.91 and 0.89.
3. Fit the sources within 0.5″ of the pin with a separate background per exposure. The variance model in electrons squared uses the larger of the expected counts and 10, plus 25 and the square of 3.5% of the stellar signal. Reject outliers iteratively. The aperture reduction deposits pixels on a grid three times finer, smooths at 0.53 of a 50 mas unit and rejects cosmic rays. Average inside radius 1.65 units after subtracting the mean at 3–5 units. Recover stellar additions with `controls.py` before running the verifier.
