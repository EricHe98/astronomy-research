# CID-42 research log

## 2026-12-18 · Target selection

After [the lens study](https://github.com/EricHe98/roman-m13g/pull/8), the next-ranked COSMOS source has four public F115W records in two separate years. The preliminary WFI coverage check yielded 52 exposures over five dates. The registered [plan](PLAN.md) uses the 34 F062 and F158 exposures for within-filter comparisons. Two Webb mosaics and 18 Roman frames are reserved. Check the actual footprints before attempting photometry.

Next alternatives are the expanded commissioning cadence for moving objects, higher-resolution public observations for the Orion outflow, and further same-filter visits for the lens. Update archive and publication searches when resuming.

## Report requirements for this and future studies

Include the published and new numerical measurements side by side, a physical-parameter table distinguishing adopted values from estimates, and an explicit methods section. For this target compare both nuclei with the published two-bulge model. Document the rejected footprint, exact detector split, raw counts and losses, sky coordinates, reference epoch, filters, noise and uncertainty checks. State when there is no commensurate historical measurement.

## 2026-12-18 · Footprint correction

The MAST region query included a mosaic with no target centre. Before examining fluxes, checked all eight short-wavelength detector headers for each of the eleven returned F115W exposures. [The highest-clearance detector in each exposure](coverage.json) provides a reproducible six-frame selection, split across three detector frames per comparison in the [amendment](PLAN.md). The 16 early Roman images are cached and hashed. No reserved science pixels have been measured.

## 18 December 2026 · Stop before target photometry

Selection 6df2e8c fixed the weak-source case. [The forward calculation](README.md) uses only published parameters. At F115W a 0.5% scaling error would produce 0.066–0.118 µJy in the NW aperture across the three radii, exceeding the hypothetical 0.056 µJy change. Doubling the quadrature changed any sensitivity by less than 0.000051 µJy. This is numerical precision, with no empirical calibration floor. No target change or upper limit was measured. The reserve stays sealed. Reopen only with independent host-like controls supporting the required differential accuracy or with another physical reason to expect a much brighter variable.

The [LMC eclipse method](https://github.com/EricHe98/roman-m13g/blob/4ec5ed94d7e8708b61c18b5e013ca24d8d7a7c80/investigations/lmc/sample/README.md) failed its faint-component recovery test. The [ecliptic archive audit](https://github.com/EricHe98/roman-m13g/blob/49b2c7fd57ded1f6e298b91fb19fb8e63becd4b5/investigations/ecliptic/recovery/README.md) found no overlapping second date. The [Orion update](https://github.com/EricHe98/roman-m13g/pull/7) found a future F162M opportunity for region 2, with a listed release on 4 March 2027. The next feasibility question is whether sufficient unblended LMC RR Lyrae stars have adequate phase coverage to test single-epoch infrared distance corrections. Check existing published calibrations and object counts before any photometry.
