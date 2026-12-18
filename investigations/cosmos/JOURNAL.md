# COSMOS research log

## 2026-12-18 · Selection

After the Orion motion study, checked public commissioning footprints against established targets before opening science pixels. The MAST WFI query returned 2,310 records. The geometric counts above a 6 arcsec edge margin were 30 for the quad, 52 for CID-42 and 48 for AT 2026anlz. The last is [already reported](https://www.wis-tns.org/object/2026anlz). A same-filter, three-year Webb comparison at four known positions and five Roman dates make the quad the first test. See [the plan](PLAN.md) and [inventory](inventory.json).

## 2026-12-18 · Discovery split

Downloaded 14 early products. Rechecked each Webb science-plane digest after adding its ERR extension. Initial plots showed four compact maxima on a ring in Webb and a dominant foreground galaxy in WFI F158. A simple circular annulus gave unstable F158 fluxes at the faintest two positions. Adopted a simultaneous smooth foreground and four-template fit for Roman. In Webb a quadratic background reverses the sign of the small two-date difference. No initial temporal detection. See [pre-validation decisions](VALIDATION.md) and the [compact measurements](early.json). Keep the full fit arrays in the ignored cache.

## Ranked follow-up

1. Test the quad. A failure to resolve the source or to separate the galaxy and arc is informative about this experiment only.
2. Test differential nuclear variability in CID-42 against the second optical component, conditional on a new literature and coverage check.
3. Revisit moving objects using the expanded commissioning cadence. Require consistency with exposure timing and external orbit checks.
4. Revisit Orion when matched public high-resolution imaging improves the baseline. Refresh the survey inventory and literature before returning to rejected candidates.
