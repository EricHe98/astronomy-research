# CID-42 research log

## 2026-12-18 · Target selection

After [the lens study](https://github.com/EricHe98/roman-m13g/pull/8), the next-ranked COSMOS source has four public F115W records in two separate years. The preliminary WFI coverage check yielded 52 exposures over five dates. The registered [plan](PLAN.md) uses the 34 F062 and F158 exposures for within-filter comparisons. Two Webb mosaics and 18 Roman frames are reserved. Check the actual footprints before attempting photometry.

Next alternatives are the expanded commissioning cadence for moving objects, higher-resolution public observations for the Orion outflow, and further same-filter visits for the lens. Update archive and publication searches when resuming.

## Report requirements for this and future studies

Include the published and new numerical measurements side by side, a physical-parameter table distinguishing adopted values from estimates, and an explicit methods section. For this target compare both nuclei with the published two-bulge model. Document the rejected footprint, exact detector split, raw counts and losses, sky coordinates, reference epoch, filters, noise and uncertainty checks. State when there is no commensurate historical measurement.

## 2026-12-18 · Footprint correction

The MAST region query included a mosaic with no target centre. Before examining fluxes, checked all eight short-wavelength detector headers for each of the eleven returned F115W exposures. [The highest-clearance detector in each exposure](coverage.json) provides a reproducible six-frame selection, split across three detector frames per comparison in the [amendment](PLAN.md). The 16 early Roman images are cached and hashed. No reserved science pixels have been measured.
