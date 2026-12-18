# Repeating the Orion test

Start at the public repository root with Python 3.12 and assertions enabled. Use this branch's [locked dependencies](../../requirements.lock). There is no need for credentials or paid services.

```sh
python -m venv .venv
# Activate with .venv\Scripts\Activate.ps1 on Windows or source .venv/bin/activate on Unix.
python -m pip install -r requirements.lock
python investigations/orion/check.py
python investigations/orion/replay.py
git diff --stat -- investigations/orion
```

The offline [check](check.py) requires only NumPy and Git files. The full [driver](replay.py) writes the analysis and figure in place, using archived observations on a cold run. Use a clean checkout. The first run transferred approximately 575 MB of image ranges, and the local cache of inputs used about 107 MB. Raw arrays remain in the ignored `data/cache/orion/` directory. Only compact measurements, manifests, protocols, code and a figure are in Git. The driver compares normalized JSON and figure hashes before and after rebuilding. If they change, check upstream file versions and hashes before comparing the measurements. Archive reprocessing, row order and platform-dependent rendering can change exact files.

## Data sources and geometry

[The inventory](inventory.py) uses the STScI [dataset C](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/image-mosaics-datasets) visit list and MAST detector records for Roman program 1083. The unrelated ecliptic visits sharing that ID are excluded. [The field inventory](inventory.json) records the visit-list hash, footprint digest and image identifiers. Only public NIRCam data from program 1256 enter the reduction. Its mosaic headers span several dates. The local exposures are on 1 October 2022, and Roman observed on 8 October 2026. Use 4.02 Julian years for the rates.

[Image retrieval](images.py) requests the Webb Level 3 SCI array by verified HTTP byte ranges. It reads contiguous row blocks and retains a 3,491-pixel square per image. The [Roman range reader](../../scripts/roman_cutout.py) extracts 801-pixel squares of Level 2 science data, quality and error arrays. Version, ETag, header digest, stamp origin, band, source URL and plane digests are recorded for [Webb](webb.json), [WFI18](wfi18.json), [WFI16](wfi16.json) and the [separate F146 test](wide.json). Reused planes are checked against their SHA-256 digests.

Use local east and north offsets in arcseconds relative to 05h35m12.58s, −05°20′52.6″. Fit a cubic from those offsets to native detector coordinates. Test the cubic on an interleaved grid and require errors under 0.005 pixel. This is an interpolation check, separate from absolute WCS accuracy. [Registration](registration.py) matches compact peaks in both 2022 bands and fits stellar cores plus a tilted background in each Roman cutout. Filter-specific translations are medians after rejecting outlying matches. See [WFI18](registration_WFI18.json) and [WFI16](registration_WFI16.json).

## Displacements and controls

1. [prior.py](prior.py) uses [Bally et al. (2015), Tables 1 and 2](https://arxiv.org/pdf/1502.04711#page=25). The initial coordinates are an approximate guide to identification. Their absolute epoch tie is uncertain. Figures 8 and 9 help distinguish the molecular and iron structures next to the bright star. The angular-rate extrapolation uses the published displacements over 2,125 days. [regions.py](regions.py) evaluates all 17 iron-feature neighborhoods. The brightest compact peak within 1.32″ of each propagated position is the search anchor. [WFI18](regions_WFI18.json) and [WFI16](regions_WFI16.json) include rejected regions.
2. [motion.py](motion.py) works on native Roman pixels with nonfinite samples and pixels flagged in either of the two lowest DQ bits excluded. For a trial displacement, interpolate the smoothed Webb template at the corresponding backward-shifted sky coordinates. Exclude template points with smoothed valid weight under 0.97. Project a plane or quadratic out of the two intensity vectors and compute their normalized dot product. Refine the five highest grid maxima with bounded Nelder–Mead and sort again. [The detector protocol](VALIDATION.md) fixes window sizes and rejection criteria. Keep [the first](motion_WFI18.json) and [second](motion_WFI16.json) detector fits for the original pair even when thresholds fail.
3. [controls.py](controls.py) tests the actual masks and observed residuals. The mock shifts scatter by up to ±0.08″ per coordinate around the observed best fit. Random signs are shared inside 0.22″ spatial blocks. The displaced controls substitute patches 1.8″ and 3.0″ away at 16 position angles. [score.py](score.py) applies the tests. The median angular differences use the mean vector from each detector pair. Positive projection means motion away from the historical center. Any timescale in [the table](result.json) is projected radius divided by the measured radial pattern rate. It has no age interpretation without assumptions about identity, constant velocity and direction.
4. [wide.py](wide.py) applies the [additional protocol](BAND_TEST.md). The absence of usable alignment stars is a measured failure in [WFI16](wide_WFI16.json) and [WFI18](wide_WFI18.json). Only F158 supports the zero-shift-window comparison. [stationary.py](stationary.py) plants zero displacement using the original masks, residuals and window geometry. [robustness.py](robustness.py) measures sensitivity to fitting window, reference list and affine correction. Seeds and trial counts are set in the scripts.
5. [figure.py](figure.py) renders the image comparison from the observations and the projections from the fitted vectors. The full cached replay reproduced 21 products unchanged.

## Credits

The observations come from NASA's Nancy Grace Roman Space Telescope and the NASA, ESA and CSA James Webb Space Telescope, retrieved through STScI's [Mikulski Archive for Space Telescopes](https://mast.stsci.edu/). Credit the [Webb Orion survey](https://www.stsci.edu/jwst-program-info/program/?program=1256), the Roman commissioning team and the cited Gemini study for the original measurements. See the repository's [credits](../../CREDITS.md) for the Roman reader's provenance. OpenAI Codex performed this automated reanalysis under human direction. The archive and original research teams have not reviewed or endorsed it.
