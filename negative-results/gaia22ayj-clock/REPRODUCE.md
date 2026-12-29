# Reproduce the Gaia22ayj pulse comparison

## Offline, from a clean public checkout

Run from the repository root in an environment with Python 3.12.14. The offline path needs only NumPy, pandas, SciPy and Matplotlib. Keep Python assertions enabled.

~~~sh
cd negative-results/gaia22ayj-clock
python3 -m pip install numpy==2.5.5 pandas==3.1.2 scipy==1.18.1 matplotlib==3.11.2
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 verify.py --extended --figure /tmp/gaia22ayj.png
~~~

After installation there are no network calls. The normal check (`python3 verify.py`) tests the fixed clock costs, Gaia forecast, blind peak in CC Com images, footprint accounting, WISE prediction and PSF response, SPHEREx pair identities and time differences, identical-pulse cancellation, contrasts, error budgets and tail counts. The extended check also searches the ZTF period grid and daily aliases, runs the two-survey injections and repeats the WISE control and injection tests. It can take several minutes. Use the numbers and axes to compare figures across font stacks.

### Inputs to the offline calculation

[forecast.json](forecast.json) is the unchanged ZTF timing prediction from [the original freeze](https://github.com/EricHe98/astronomy-research/commit/f9b83775cd1baabe7175e19f2696b7117f2f039c). [gaia.csv](gaia.csv) contains the derived 95-visit series. In the [portable ZIP](evidence.zip), all tables are UTF-8 CSV. Blank cells are unavailable quantities. Use strings for archive IDs.

| Table | Contents |
|---|---|
| ztf | Good epochs before the eruption cut. t is barycentric MJD TDB, exptime seconds, mag and magerr in AB magnitudes. |
| w1, w2 | Every footprint. part 0 is training, 1 reserved, 2 original mission. A blank part failed frame quality. status gives the first exclusion. ayj, bright, the ring positions and J-named comparison stars are forced µJy. fixed omits bright-star gradients. transfer is the measured response to a synthetic point source. saa is the signed separation in degrees. |
| benchmark | CC Com W1 forced fluxes and reference diagnostics. |
| spx | All 391 SPHEREx exposure IDs, times, channel centers in µm, quality dispositions and derived fluxes in µJy. mjd is UTC, t is barycentric TDB and dt is XPOSURE = 113.5826 s from first to last sample-up-the-ramp read. wide, raw, flex and mobile vary PSF width, registration, neighbor shape and centroid freedom. ctrl2/3 are the two faint Gaia neighbors. |
| map_reserve, map_all | East and north in arcseconds, median field, optical-shaped residual, visit uncertainty and number of contributing frames per pixel. |
| inputs | SHA-256 digests for the frozen input tables. The WISE digests cover little-endian float32 cutout science arrays. SPHEREx digests cover the extracted FITS subimages including the calibration digest. Different archive cutout padding, headers or table order can change bytes. Compare the fitted measurements before interpreting a digest mismatch. |

The offline test begins at extracted epochs and archived map values. It cannot validate an archive timestamp, refit a raw pixel, or establish priority without the underlying sources. The optical reference phase is zero at MJD 59000 TDB. For elapsed seconds divided by fitted period, u, the phase in cycles is u − ½ Ṗu², modulo one. Coefficients multiply cos, sin, cos twice and sin twice. The natural unit for a projection is the varying r-band flux at matched phase.

## Online reconstruction

Use a separate checkout. Installation for the acquisition path also needs Astropy 8.0.3 and requests 2.34.2. Public IRSA, Gaia and ZTF products are cached under the ignored repository data/cache directory. The scripts stop on incomplete downloads. Retry transient service errors. Preserve the committed prediction, which is read even when refitting. Fetching Gaia again replaces the derived local gaia.csv. The measurement ZIP is built in the ignored cache for comparison.

~~~sh
python3 -m pip install astropy==8.0.3 requests==2.34.2
python3 obtain.py
python3 calibrate.py
python3 obtain.py --train
python3 inject.py
python3 train.py --wide
python3 obtain.py --gaia
python3 reserve.py
python3 infrared.py --bench
python3 forced.py
python3 infrared.py
python3 infrared.py --w2
python3 infrared.py --reserve
python3 infrared.py --reserve --w2
python3 infrared.py --2010
python3 -c "from forced import reduce; [reduce('ayj', part, band, stage) for part in (0,1,2) for band in (1,2) for stage in ('control','signal')]"
python3 pulses.py
python3 transfer.py --reserve --w2
python3 position.py
python3 spx.py
python3 spx_measure.py
python3 spectral.py
python3 bundle.py
~~~

The command list rebuilds an already unblinded study. The actual forecast sequence is in [JOURNAL.md](JOURNAL.md). The [SPHEREx range reader](../../negative-results/spherex-wd-disks/cloud.py) uses public object-store byte ranges. Keep that directory in the checkout. Only the acquisition path loads the reader. The scene uses Gaia DR3 within 110″ and CatWISE within 0.15°. Missing proper motion components default to zero. WISE downloads prefer IBE with original-image fallback. Frame arithmetic uses a 7.7 s effective integration, the documented WISE time offset and a geocentric light-time approximation (satellite term below 0.024 s). SPHEREx uses MJD-AVG directly, without the WISE offset. The [instrument supplement](https://irsa.ipac.caltech.edu/data/SPHEREx/docs/SPHEREx_Expsupp.pdf) describes on-board slope fits. All 391 headers give SURDLY=3 through SURLIM=77 inclusive, 75 reads at TSAMP=1.5349 s. XPOSURE covers 74 intervals. Uniform least squares on cumulative charge implies interval weights j(75−j) with finite-interval sinc. At 561.52 s the two harmonic transmissions are 0.959 and 0.844. This models a complete ramp, without telemetry for pixel-specific departures. Columns field_4 through field_19 give additional scene amplitudes.

Credit the [ZTF public survey](https://irsa.ipac.caltech.edu/Missions/ztf.html), [ESA Gaia and DPAC](https://www.cosmos.esa.int/web/gaia/dr4), [WISE and NEOWISE](https://irsa.ipac.caltech.edu/Missions/wise.html), [CatWISE](https://catwise.github.io/), [NASA SPHEREx](https://irsa.ipac.caltech.edu/Missions/spherex.html) and NASA/IPAC IRSA. The repository license covers our code. Archive data retain their source terms.

The default replay also runs `spectral.equal_power` on D1 and D4 at matched epochs. For four pre-integration sine/cosine coefficients, rms² is half their squared norm. To fit identical rms with arbitrary phase and harmonic mixture we add +λI and −λI to the two normal matrices and solve for equal norms in their common positive-definite interval. The verifier checks the extra χ², both free amplitudes, the common amplitude and the weakest single-window deletion for both position models. See the [phase-shift test](JOURNAL.md#could-a-phase-shift-alone-produce-the-colour-difference).
