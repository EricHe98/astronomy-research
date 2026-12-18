# Independent fields and nearby stars · 18 December 2026

This is an archive and literature screen. No target photometry was read for this screen. It follows the [RR Lyrae clock study](https://github.com/EricHe98/roman-m13g/pull/9). The November result needs a second field with a full reference cycle.

## Window audit

Use the [Roman commissioning index](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets) as a guide, then check the public archive itself, including more recent exposures. [Stored times and fingerprints](windows.json) count exposures once via WFI01. A gap of more than six hours starts a new block. Spans run from first to last start and are upper bounds on any one star's sampling.

| F146 program | Archived files / exposures | What it can decide |
|---|---|---|
| 1054, Galactic bulge | 5,076 / 282, two blocks, longest 6.03 h | Neither spans the 13.6 h median fundamental period of the LMC sample. The two short windows in [the prior 139-object search](https://skydex.org/roman-program-1054-bulge-rr-lyrae-search) can test changes but cannot independently supply the same full-cycle mean. |
| 1042, near Euclid Deep Field North | 864 / 48, twelve blocks through 17 December, longest 7.2 min | Useful for sparse repeat screening. None of the six planet hosts below lies inside a 5″-margin detector footprint. |
| 1087, Kepler mosaic | 17,784 / 988, two long scans | An 18.4 h scan is not an 18.4 h light curve. Each of the six host positions has only two 5″-margin exposures. Check edges separately. |

**Correction after checking the individual pointings.** The earlier version attached the Kepler field name to 1042. [STScI’s detailed Dataset N description](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/deep-imaging-and-spectroscopy-datasets) places 1042 at 268°, +64.7° and **1043** near NGC 6811 at 294.3°, +46.4°. The twelve blocks above belong to the former. The host study uses program 1087 and is unchanged.

For 1043 the public [eight-filter inventory](1043_inventory.json) has 14,130 detector files, 785 exposures on 19 UTC dates and [21 blocks](1043_blocks.csv) separated by gaps over six hours. There are 113 F062 exposures and 96 per other filter, including F146. Of 2,876 [Kirk et al. catalogue](https://arxiv.org/abs/1512.08830) entries on 2,863 KICs, 29 enter a 10″ buffer and 27 have at least two blocks more than 5″ inside. [Coverage per source](1043_binaries.csv) counts detector hits. A block is a visit opportunity, not a full orbit or an independent calibration. The two buffer-only targets stay listed. Run `python investigations/window-screen/ngc6811.py` to rebuild from MAST and VizieR. No images were used.

These programs do not exhaust Roman. They provide no straightforward second long reference window for the original test. Reopen when an independent field has enough coverage for a measured mean and a disjoint single-exposure evaluation.

## Completed host feasibility screen

Could some planets appear much smaller than they are because the wrong star was assumed to dim? [Fung's 17 December analysis](https://skydex.org/roman-1087-kepler-companions) reports six uncatalogued point sources around hosts of eight confirmed Kepler signals. It quotes primary dilution under 1% in Kepler light and radius multipliers of 4.5–12.7 under secondary-host assumptions. The [author's summary](https://github.com/macrogrants/skydex/blob/48e8060/findings/code/roman-1087-kepler-companions/summary.json) gives population metrics only. It cannot substitute for image validation of each position. A nearby light source need not be physically bound.

The [catalogue ledger](kepler_priors.csv) records both DR25 reference frames and their full two-dimensional positions, optical depths, epoch-motion scale and the threshold optical contrast for a complete eclipse, 2.5 log₁₀(1/depth − 1) in magnitudes for a two-source aperture with equal throughput. A Roman contrast cannot be put directly into this optical formula.

| Planet(s) | Fung separation and ΔF146 | DR25 difference-image distance from out-of-transit photocentre | Distance from catalogue position |
|---|---:|---:|---:|
| Kepler-827 b | 1.225″, 3.14 mag | 0.085 ± 0.077″ | 0.118 ± 0.079″ |
| Kepler-1906 b | 1.726″, 5.13 mag | 0.18 ± 0.31″ | 0.24 ± 0.27″ |
| Kepler-1752 b | 2.191″, 5.56 mag | 0.27 ± 0.11″ | 0.17 ± 0.10″ |
| Kepler-1134 b | 2.250″, 6.75 mag | 0.36 ± 0.15″ | 0.51 ± 0.21″ |
| Kepler-1254 b, c, d | 2.280″, 4.42 mag | 0.50 ± 1.20″, 0.56 ± 0.23″, 0.72 ± 0.42″ | 0.70 ± 1.20″, 0.52 ± 0.24″, 0.67 ± 0.54″ |
| Kepler-620 b | 2.382″, 5.77 mag | 0.12 ± 0.19″ | 0.10 ± 0.19″ |

These are priors, **not host assignments**. The [NASA definitions](https://exoplanetarchive.ipac.caltech.edu/docs/API_kepcandidate_columns.html) distinguish difference minus out-of-transit and difference minus KIC positions. They share the same transits. [Bryson et al.](https://arxiv.org/abs/1303.0052) describe the localization method. [Furlan et al.](https://arxiv.org/abs/1612.02392) give a larger comparison population and published primary/secondary radius corrections. Query by all six names and corresponding Kepler identifiers before deciding on pixels. The nominal 15-year proper-motion displacement reaches 0.684″ for Kepler-1134. A 3.79″-inside edge case explains why a conservative five-arcsecond census could miss its reported third frame. [Other edge cases](edge_cases.csv) include a nominal position just 0.55″ outside a Kepler-620 detector.

**Outcome.** [The host study](https://github.com/EricHe98/roman-m13g/pull/10) remained inconclusive. The full study checked all the edge cases, the previous assignments and independent UKIRT images. No host change followed.

Run `python investigations/window-screen/windows.py` and then `python investigations/window-screen/kepler_priors.py` from the project root. The programs cache MAST metadata and NASA Exoplanet Archive TAP responses under ignored data/cache/window-screen. The table is a dated snapshot. The live archive may grow.
