# Replay the T Pyxidis comparison

## Offline

From a clean clone with no archive cache, run the following from the repository root. The scripts resolve data relative to their own location.

```sh
python investigations/tpyx-echo/verify.py
python investigations/tpyx-echo/figure.py
```

The working environment was Python 3.12.14, NumPy 2.5.5, SciPy 1.18.1, Matplotlib 3.11.2, Astropy 8.0.3 and requests 2.34.2. Astropy and requests are imported by the archive modules even for offline use. The two commands need no network. The second redraws [echo.png](echo.png). Font and rasterizer differences may affect its bytes.

[verify.py](verify.py) checks the SHA-256 of [extracted.npz](extracted.npz) before replay. It remeasures the centres from the residual maps, checks all rotation counts, reruns the blind spectral injections, scores the nights and reference sectors, checks the failed gates and solves the angular optimization in two ways. It includes a synthetic 38° tilted ring, an explicit delay inversion and checks on the angle bounds. It prints the scores for all distance and systemic-velocity choices. The last line should report a pass with no distance selected.

The bundle is the boundary of the offline replay. Use `numpy.load(path, allow_pickle=False)`. All position arrays are west then north unless a pixel row is specified. Regions follow N1, S1, N2, S2, NW, W. Spectral suffixes 0, 1, 2 indicate 1 and 9 January 2022 and 15 November 2021 respectively.

| Arrays | Contents |
|---|---|
| Gaia column names | One source, identifier retained as a string. Parallaxes in milliarcseconds. |
| `name, mjd, sha256` | Product, EXPSTART and hash of downloaded science image rows for each of 19 HST images. The rows come from drizzled visit products. |
| `echo, phot, implants, association, flash` | Two 501×501 F547M epoch differences in electrons/s/pixel, centre at index 250 and 0.03962″/pixel. Rotation ledger every 5° with centroid x/y, radius, angle west of north, excess and usable fraction. Implant recoveries with residual, error in arcseconds and change. F658N means. F656N median profiles by template, radius, azimuth counterclockwise from west, then July/September/November. |
| `hash*, v*, target*, cover*` | SHA-256 per wavelength slab, barycentric km/s and aperture spectra for Hβ, oxygen 5007, oxygen 4959. NaN outside coverage. Coverage is pixel area divided by circle area and can slightly exceed one. |
| `star*, wings*, offset*, across*, ridges*` | Central spectra, full polygon spectra with uniform and positive residual weights, shifted Hβ apertures, every spaxel-centred N1 aperture and the three flash-axis checks. |
| `ref*, blank*, ring*` | E/W calibrators, 96 spectra each at 9″ and 20″, and 72 orientations of the six-patch pattern including zero. Raw spectral units cancel in the local noise and peak normalization. |

## Archive rebuild

Use a new checkout or a separate empty cache. Run from the investigation directory. These steps **use the network** and write large intermediate arrays to the ignored repository data/cache directory. The bundle step writes a new comparison file there and leaves the tracked reference intact.

```sh
cd investigations/tpyx-echo
python hubble.py
python muse.py
python bundle.py
python verify.py --compare
```

- [hubble.py](hubble.py) uses MAST visit-level WFC3/UVIS DRC files. GO 12448 supplies ten F547M visits and one F658N comparison. GO 13400 supplies the second F658N image. GO 12446 supplies seven F656N visits. Only the 2013 F658N frame enters the rotation ranking. [patches.py](patches.py) uses the digitized polygons from [Sokoloski et al. Fig. 3](https://arxiv.org/pdf/1305.5245#page=14), radial subtraction, registered pupil references and masking. [flash.py](flash.py) separately aligns the spikes in F656N.
- [muse.py](muse.py) reads ESO Phase 3 observations 3113046, 3113700 and 3118292, program 108.22A4. The combined wide-field product repeats the same photons and is excluded. Check the HTTP byte ranges and FITS BARYCENT / AWAV metadata. The 80-channel air-wavelength intervals use 4861.333, 5006.843 and 4958.911 Å. The cubes are registered to the central continuum peak. The original two lines alone define that centre even in the three-line rebuild.
- [bundle.py](bundle.py) includes the Gaia DR4 TAP query. The live extraction used the same SELECT through asynchronous TAP. If the synchronous service times out, use that SELECT at the [Gaia Archive](https://gea.esac.esa.int/archive/) and save a CSV with the column names as queried to `data/cache/gaiadr4z.csv` at the repository root. It must return only source 5628258258606112768.
- [score.py](score.py) is the original staged raw-profile diagnostic. Use no argument for N/S and `--west` for the western pair. No new blind test is implied by running it again. [geometry.py](geometry.py) and [forecast.py](forecast.py) implement the retrospective test and the original forecasts respectively.

The Hubble alignment, PSF fits, implant creation, data retrieval and literature transcription cannot be reconstructed from the compact profiles alone. The optional comparison checks numerical arrays with relative tolerance 0.00002 and absolute tolerance 0.0000001, and exact product names and hashes. Inspect any difference before using a revised archive product. The original authors’ aperture files, light-curve covariance and unbinned echo photometry were unavailable, so this is a test of their tabulated delays.

Based on observations made with the NASA/ESA Hubble Space Telescope obtained from MAST at STScI, ESO VLT/MUSE observations from the ESO Science Archive Facility, and data from [ESA’s Gaia mission](https://www.cosmos.esa.int/gaia) processed by [DPAC](https://www.cosmos.esa.int/web/gaia/dpac/consortium). The 2011 echo identification and lags belong to Sokoloski, Crotts, Uthas and Lawrence.
