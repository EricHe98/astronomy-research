# Data sources and credits

## Prior measurements

- **Stefano Ivan Stinga** reported the October Roman modulation and discussed the inconclusive November coadds in [AstroNote 2026-373](https://www.wis-tns.org/astronotes/astronote/2026-373). His [Zenodo data and code](https://doi.org/10.5281/zenodo.25110624) informed the use of HTTP range reads for Roman ASDF data and the cluster proper motion from Vasiliev & Baumgardt. The [original MIT notice](third_party/stinga-LICENSE.txt) applies to Stinga’s software. His coadd light curves are not used as measurements in these fits.
- **Yin et al. (2025)** discovered M13G with FAST and measured the [radio position and timing solution in Table 1](https://arxiv.org/abs/2508.05998). The [seed table](seeds/m13.csv) also includes the M13E timing solution from [Wang et al. (2020), Table 2](https://doi.org/10.3847/1538-4357/ab76cc) for the joint footprint inventory. This release makes no counterpart claim for M13E.

## Observations and auxiliary data

- NASA’s Nancy Grace Roman Space Telescope provided the Wide Field Instrument commissioning observations for [program 1055, dataset L](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets). NASA’s Science Mission Directorate funds Roman. The data came from the Mikulski Archive for Space Telescopes (MAST) at the Space Telescope Science Institute. AURA operates STScI under NASA contract NAS5-26555 for Roman. [Roman acknowledgements](https://roman-docs.stsci.edu/roman-acknowledgements-and-citation-guidelines) · [Commissioning caveats](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/commissioning-data-considerations)
- The [Hubble Space Telescope UV Globular Cluster Survey](https://archive.stsci.edu/prepds/hugs/) supplied the comparison-star catalog and optical stacks through MAST. See Piotto et al. (2015, AJ 149, 91) and [Nardiello et al. (2018, MNRAS 481, 3382)](https://doi.org/10.1093/mnras/sty2515). The local fit to Gaia is part of this analysis.
- [ESA’s Gaia mission](https://www.cosmos.esa.int/web/gaia/dr3) and its Data Processing and Analysis Consortium (DPAC) provided Gaia DR3, queried through [CDS VizieR](https://vizier.cds.unistra.fr/). National institutions participating in the Gaia Multilateral Agreement fund DPAC.
- [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/) supplied spacecraft vectors. The [ATNF Pulsar Catalogue](https://www.atnf.csiro.au/research/pulsar/psrcat/) supplied an independent check of the tabulated radio parameters.

The software and findings here were produced with OpenAI Codex under human direction. These credits acknowledge the sources of the observations and methods. They imply no endorsement of this reanalysis.
