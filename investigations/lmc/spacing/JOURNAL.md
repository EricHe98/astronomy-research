# Timing investigation journal

## 18 December 2026 · Why follow this binary?

[The localization analysis](../README.md) suggested a late secondary eclipse. The [first plan](PLAN.md) distinguishes this from a failed attempt to test period curvature with a common shift. Four time intervals had already been explored. A local fit to the two eclipses separately gave a first-to-last change of +0.02152 cycles. The optical selection criterion passed. The [detector test](PREDICTION.md) was fixed in [81a4fa7](https://github.com/EricHe98/astronomy-research/commit/81a4fa7) before the 136 new visits. The prediction used the other 123 images of the same events.

### Prior work and archival checks

- Searched the OGLE name, both OGLE-IV IDs, LMC103.3.66656, LMC_SC7_256734, the current period and Gaia DR3 4658142553665810816 for published eclipse timing, apsidal motion and eccentricity. The [2016 survey](https://arxiv.org/abs/1612.06394) and [updated catalog](https://arxiv.org/abs/2503.15596) establish prior identification. The current [OGLE remarks](https://www.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/ecl/remarks.txt) contain no entry for this source. The number 31706 did not appear in a text search of [the 162-binary LMC analysis](https://arxiv.org/pdf/2008.08362) or the [sub-day study](https://arxiv.org/pdf/2609.26036). An object could appear under another identifier or in a table that was not indexed.
- Searched VizieR around 79.82066667°, −69.71405556°. The [EROS-2 static catalog](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=II%2F390%2Fxcat&-c=79.82066667%20-69.71405556&-c.rs=40&-out.add=_r&-sort=_r&-out.max=10) has no counterpart within 8″. The closest entry in the 40″ query was 29.47″ away. [Gaia DR3](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=I%2F355%2Fgaiadr3&-c=79.82066667%20-69.71405556&-c.rs=4&-out=Source,VarFlag,EpochPh) lists no public epoch photometry for the source at A. The light-curve host linked from the [MACHO portal](https://wwwmacho.anu.edu.au/Data/MachoData.html) did not resolve during this search. None provides an independent early timing measurement here.
- In the optical tests the apparent change persisted at equal weight, under the neighboring binary mask and with nearby observations of the other eclipse. The flexible wing fit shifted the first interval appreciably. The timing instability of the earliest epoch is important. Compare the middle interval with both dense late seasons as well. Omitting the first dense season changed the sinusoidal extrapolation to November 2026 from about +28 to +7 minutes. A unique precession cycle is not established.

### Detector test and post-test audit

The [fixed timing test](roman.json) passed all six checks. The nominal offset is +29.83 minutes. The first 123 exposures and the 136 held-out exposures share the two events. Keep their roles separate. There are no new dates here. A gap just before primary minimum and uneven coverage at the larger radius motivated a post-test [asymmetry and gap audit](gaps.json). The most flexible fit to the larger aperture gave +22.3 minutes. The sign survived. Pooling all available data gives +29 to +32 minutes. The cached timing replay reproduced all 11 JSON and figure products unchanged.

The [report](README.md) treats the changing light minima as the result. Apsidal motion is a hypothesis. Exactly which part of the stellar surface is eclipsed, the amount of remaining light within A and the true orbital velocities are unknown.

### Next checks

Use new resolved eclipses to test for a turnover. Preserve all observations in this study as seen. A third epoch of sufficient phase coverage would distinguish several of the optical extrapolations. Prioritize the Orion motion search in the [ranked backlog](https://github.com/EricHe98/astronomy-research/blob/codex/roman-microlensing/ALTERNATIVES.md) while waiting for independent evidence.
