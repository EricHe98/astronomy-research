# Which short eclipse predictions are reliable enough to follow?

## 19 December 2026 · Feasibility only

[The Roman-field audit](https://github.com/EricHe98/roman-m13g/pull/15) found that an old prediction can weaken when the same visits are reprocessed. All the stars in that study share the original selection and only 12 measurable short-period controls have independent period support. It cannot tell an observer whether the release comparison is useful alongside Gaia's existing ranking.

This is the one active investigation. Determine whether independent catalogues can answer that question. First count the available short-period eclipsing binaries, other well-characterised variable stars, likely training overlap and period information using catalogues alone. Preserve the old region as seen data. A match with the wrong star or a half-period relation can look like a bad prediction. Missing catalogue entries provide no labels. No new epoch photometry, unpublished outcomes or target images will be used to choose a sample. Commit a scored design before comparing a reserved outcome or opening a time series.

## 19 December 2026 · Decision before new observations

The [scored selection and all rules](SELECTION.md) are committed at [040d928](https://github.com/EricHe98/roman-m13g/commit/040d9285e3b3389c59cd27ed0cf7c28d2d10aad6). The [pilot](pilot.csv) uses the 14 previously studied stars only. It showed a useful failure mode. Eight of eleven incompatible periods still gave nearly the same pattern on reprocessing. The proposal now compares stability, later visits and the published ranking at the same follow-up cost.

The smaller area has only two pulsator matches. A replicated binary-versus-pulsator claim would be untenable. The stronger question has 1,645 and 699 eclipse counterparts that can be traced to a pre-DR3 catalogue. The modern OGLE search inspected Gaia positions. Do not treat the added systems as blind validation. The older list can also overlap with Gaia's classifier references. The ground comparison tests periods among selected eclipsing stars.

The original broad Gaia synchronous query timed out. [The position census](census.py) instead uses VizieR I/358/veb covering the full OGLE range, then exact Gaia identifiers for precision fields. It recovers all 604 earlier entries, which are excluded. At 24 displaced positions per line of sight the maximum old-match counts are two and one. Position shifts with a 16-year motion baseline preserve every nearest name, although five fail our old-match cuts. The [nominal model](sizes.csv) differs from the primary depth by more than 0.001 mag in 22 cases. Of those eight still differ on a 65,536-point grid. A full span need not equal a derived primary depth. Evaluate the analytical model at each visit and report this sensitivity.

The 5,547 positions include 5,534 unique links with epochs. Next retrieve all original series and all available newer series, preserving identifiers and rejection flags. Keep the older and current ground periods and the new Gaia solutions closed until both regions’ transit scores are recorded.
