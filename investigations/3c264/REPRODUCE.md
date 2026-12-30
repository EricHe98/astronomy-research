# Replay the 3C 264 measurements

The default run reads only [jet.npz](jet.npz), versioned beside the code. Python 3.12.14, NumPy 2.5.5, SciPy 1.18.1, Astropy 8.0.3 and Matplotlib 3.11.2 are the reference environment. Set OpenBLAS and OpenMP thread counts to one for speed. From a clone of this branch, use the following commands.

```sh
cd investigations/3c264
python -m pip install numpy==2.5.5 scipy==1.18.1 astropy==8.0.3 matplotlib==3.11.2
python verify.py --calibrate
python figure.py
```

After installing dependencies, both scripts work offline from any directory. Omit `--calibrate` to skip the 192 slow paired simulations. The extra-light simulations, aperture measurements, roll transfer, control stars and Pictor A still run. The Gaussian decomposition can differ slightly across optimizers. The blended measurements drive the conclusions. Run with assertions enabled.

## What the replay covers

* [verify.py](verify.py) checks the bundle hash, measured positions and fluxes, field scatter, growth bounds, polarimetry and failed tests. [figure.py](figure.py) recomputes the panels and writes `jet.png`. [measure.py](measure.py) operates on the native grids before projecting to 5 mas samples. These are quadrature samples, never independent pixels. [knots.py](knots.py) and [calibrate.py](calibrate.py) use 25 mas sampling for the decomposition.
* `manifest` is UTF-8 JSON as bytes. Decode with `json.loads(np.load("jet.npz")["manifest"].tobytes())`. Target entries list MAST URI, starting pixel or null, local east/north arcsec matrix, and metadata including MJD start. Names begin with the two-digit year. u/b/i/v are F225W/F475W/F814W/F606W in the modern series. p0/p60/p120 are separate F606W polarizers. Older WFPC2 r denotes F702W or F791W, v is F547M. Webb r/l are F070W and F444W. The 32 mosaic arrays contain about 4.2″ on a side. Prefix w identifies central Hubble weight arrays for the coverage check. They are not inverse variances for independent-pixel fitting.
* Keys ending in underscore and an integer are separate detector SCI cutouts, with dq-prefixed masks. [detector.py](detector.py) reads local TAN-SIP derivatives without the fine distortion lookup arrays. Both halves of a polarizer visit use the same observing geometry and calibration. Replacing flagged pixels by a local median is a stress check only. The individual exposures contribute to the mosaics.
* [apertures.py](apertures.py) measures comparison objects. The comp arrays hold east, north, early fluxes within 162.5 and 245 mas and the two later fluxes. [field.py](field.py) produces the 89 matched POL0 offsets xy, three analyzer measurements at three radii per visit in out, and the two brightest matched templates ps. [polar.py](polar.py) derives the polarization. [spread.py](spread.py) passes the earlier scene through the 2026 analyzer orientations and blurs. The control entry identifies three independent Pictor A images. The small picture stack, offsets and matched coordinates support a check of analyzer modulation in that separate field.
* The expected SHA-256 of the supplied file is `55b4d69c5adcb172ee2455af490775fc21e8bcb3bb93b32b364be4af812362e9`. It protects the snapshot. The exposures, field selections, and WCS metadata can be checked against the public products separately.

## Optional archive replay

Run from this folder with network access, enough disk space for the surrounding fields, and Requests (tested with 2.34.2).

```sh
python -m pip install requests
python obtain.py
```

[obtain.py](obtain.py) requests exact FITS byte ranges through MAST, validates the returned ranges and caches them under the repository's ignored `data/cache/3c264/`. It re-extracts the nucleus stamps, 58 flat-fielded frames, weights, two independent fields of view and comparison-source photometry. It compares every array against the existing snapshot without replacing it. With no snapshot present it creates one. A newly compressed file can differ in bytes even if the arrays match. Use an empty cache to check for new archive revisions. A changed product, metadata or comparison list requires inspection.

Credit NASA, ESA, CSA, STScI and the original Hubble and Webb observers. These are public [MAST](https://mast.stsci.edu/) products. The team led by Eileen Meyer developed the collision experiment. The 2026 Pictor A observation is from HST GO 17783. No new observations were obtained.
