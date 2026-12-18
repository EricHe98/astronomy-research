# Established coverage limit · Only Kepler-451 has repeated Roman visits in this sample

## Maintainer’s brief

Can we repeat the heated-star experiment on dozens of similar pairs? **The existing Roman visits rule that out for this list.** We looked up 152 distinct positions where one star is thought to illuminate its companion. Four land on Roman images. Three have just one observing block. The fourth is [Kepler-451](https://github.com/EricHe98/roman-m13g/pull/11), where missing pixels already defeated the planned check. This is a finding about which observations exist. We did not measure another star’s brightness.

A second problem was hidden in the lists. Six objects have two rows in the first table. One member of a later six-object discovery list also appears in the earlier literature under the very same identifier and period. Counting rows as distinct discoveries would inflate the sample.

![Only Kepler-451 has multiple Roman blocks. The one strong alternative clock with many WISE seasons, EVR-CB-0003, has no Roman visit.](coverage.png)

The most important limitation is completeness. New releases or a different set of stars could change this result. Next comes timing. Improved clocks could unlock more WISE data even with today’s visits. The apparent lack of usable timings for Kepler-451 in the figure illustrates the limitation of a single catalogue. Its separate optical solution is much more precise.

## Specialist assessment

**Established** for the named catalogue rows, archive queries and snapshot of 18 December 2026. This is a feasibility record. No population inference, incidence correction, new astrophysical object or independent variability detection follows.

### Prior work and new measurements

| Source | Published measurement or selection | Result of this screen |
|---|---|---|
| [Schaffenroth et al. 2022, Table A.4](https://arxiv.org/pdf/2207.02001#page=16) | Reflection and HW Vir sections, 101 and 52 extracted entries | 96 and 51 unique positions. Six duplicated TICs, including the two listings of Kepler-451. [Every input](source_rows.csv) and [merged records](sample.csv) |
| [He, Meng & Lei 2025, Table 1](https://arxiv.org/pdf/2509.17056#page=5) | Six reported new reflection systems including one eclipsing system. The [2026 correction](https://doi.org/10.1093/mnras/stag689) concerns affiliation | [Six checked](recent.csv), five additions to the earlier sample, none in the Roman search. The full supplementary list of 82 was unavailable through the article endpoint. No claim of a complete modern census |
| [Baran et al. 2021](https://doi.org/10.1093/mnras/stab668) and [published 2022 table](https://wrap.warwick.ac.uk/id/eprint/171894/1/WRAP-hot-subdwarfs-close-binaries-observed-from-space-2022.pdf#page=17) | TIC 4161582, Gaia DR2 880252005422941440, 0.2574 d in 2021 and 6.18 h in the 2022 reflection group | The 2025 entry has the same TIC, 6.18 h and a 1.88″ separation from the rounded 2022 position. Treat as one object. The arithmetic 0.2574 × 24 = 6.1776 h agrees at table precision |
| [Prša et al. 2022, TESS sectors 1–26](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/ApJS/258/16/tess-ebs) | Published periods, minimum times and formal errors | 18 direct TIC matches. Five meet the propagated uncertainty cut. Of those five, TIC 322390461 disagrees by about a factor of two and TIC 441613385 by about 1.7%. Three pass both screens |
| [MAST Roman](https://mast.stsci.edu/portal/Mashup/Clients/Mast/Portal.html) and [NEOWISE](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/) | Public observation windows | Four positions in the Roman search. Among the three clock passes, only EVR-CB-0003 has at least ten position-matched NEOWISE seasons. It lacks a Roman visit |

### Physical parameters and available observations

The following periods in hours and Gaia G magnitudes come from the published binary list. They are screening values, rounded here. The original table does not supply period uncertainties for these entries. Only the independent catalogue clocks in [the merged table](sample.csv) have formal errors in this test.

| System | Period (h) | G (mag) | Roman products inside / returned within 10″ | Blocks | Matched WISE frames / seasons |
|---|---:|---:|---:|---:|---:|
| Kepler-451 | 3.02 | 12.11 | 290 / 291 | 10 | 591 / 21 |
| J194649.77+395937.3 | 10.83 | 14.38 | 4 / 5 | 1 | 465 / 21 |
| KBS 13 | 7.02 | 13.59 | 2 / 2 | 1 | 483 / 21 |
| EC 11575−1845 | 7.87 | 13.09 | 4 / 4 | 1 | 297 / 22 |
| EVR-CB-0003 | 3.16 | 13.51 | 0 / 0 | 0 | 441 / 21 |
| EC 02406−6908 | 11.04 | 14.65 | 0 / 0 | 0 | 2 / 2 |
| AA Dor | 6.27 | 11.10 | 0 / 0 | 0 | 3 / 3 |

Kepler-451 has 289 images in program 1043 plus two F146 search returns in 1087 on 10 October. WFI17 misses the position by about 7″ and WFI08 puts it 126″ inside the polygon. A single extra 28.46 s F146 image cannot restore an F213 or F184 comparison. The five returns for J194649 include one 8.34″ outside. Each of EC 11575’s four images has a different filter. [Detector-by-detector ledger](roman.csv).

### Methods and error budget

1. Read both specified groups of Table A.4 and all six applicable Table 1 rows. The first list contains 139 distinct TICs plus three K2 EPIC entries, one K2 campaign identifier and four full-frame identifiers without a listed TIC. Deduplicate on identifier after retaining alternate positions for the footprint queries. All six within-list pairs are closer than 4″, none of the other pairs is within 35″. Test each recent row by identity and position. The duplicate with two period entries of 9.54 and 9.55 hours remains visible. A malformed reduced-proper-motion token for TIC 317804295 is ignored. This screen does not use it.
2. Query all WFI imaging programmes in batches of 15 with 10″ radius, including both coordinates of duplicated objects. Recalculate signed distances to the four detector edges in a local tangent plane, positive inside. For the main list keep the better edge distance on repeated product IDs. Treat a time gap over six hours as a separate observing block, as for the earlier field study. A block does not guarantee an independent detector or calibration. [Repeating the search](wider.py) after shuffling all 159 input positions, reducing batches to eight and doubling the radius to 20″ returned [the same 302 products](wide.json). This checks batch handling and edge sensitivity against the same archive. The three one-block cases cannot deliver a multi-visit stability check even if every exposure were flawless.
3. Use the published TESS eclipse-clock release as a uniform cross-check. Require the same TIC, agreement within 10″ and 1% in period, positive errors and predicted phase error below 0.04 cycle near each end of NEOWISE. Add the epoch uncertainty divided by period and the period uncertainty times elapsed days divided by period squared in quadrature. This ignores covariance, aliases and real changes. The cut is a screening choice after archive inspection. Thirteen of the 18 entries miss the uncertainty cut. The remaining two losses are period mismatches. For Kepler-451 the TESS-only formal uncertainty reaches 0.057 cycle early, whereas the published long-baseline clock used in the [actual experiment](https://github.com/EricHe98/roman-m13g/pull/11) works much better.
4. Retrieve only epochs and positions from IRSA within 7″ for the union of Roman matches and clock passes. The other 145 fail both routes into this test. WISE-only coverage for those positions is unknown here. Use a unique Gaia DR3 star within 10″ and 0.12 mag in G, propagate its proper motion to exposure times and keep the closest record per scan and frame within 1.5″. A gap over 30 days starts a new season. The [initial cones](wise_windows.csv) can be misleading. EC 02406 has 689 frames nearby but only two match precisely. [Refined counts](matches.csv) precede any flux, blending or quality check. They measure the opportunity to fit a signal. They cannot set a brightness limit.

### Adversarial review and decision

**Strongest objection.** A limited eclipse catalogue misses published clocks and most non-eclipsing binaries. That is true and it explains why the timing-screen fraction is not a property of the stars. Even granting perfect clocks to every object, only Kepler-451 has repeated Roman coverage here. Its previous [control failure](https://github.com/EricHe98/roman-m13g/blob/7391e808e2796167646cf2496720aa9c20616194/investigations/kepler451/REPORT.md) still stands.

No new light curves were opened. The proposed population comparison cannot meet the original multi-visit requirement. At the decision point, science **2/5** and story **3/5** for a new measurement with these data. This score follows the metadata audit and precedes any target fluxes. The appropriate venue is this repository’s selection log. Reopen the two-instrument study with repeat observations of additional objects or a substantially broader independently validated parent catalogue. A separate WISE-only investigation would require precise long-baseline clocks and matched blending controls. The next Roman screen is the remaining 26 Kepler eclipsing-binary positions in program 1043.

### Reproduce

Run from the repository root with Python 3.12. The offline check reads only committed evidence. For a new download run the other scripts in order. Raw source tables and query products stay under ignored `data/cache/irradiated/`. The 2025 PDF contains many plot objects. pypdf warns about form complexity, and the six selected text rows were checked against the table. [Input hashes](sources.json) and [recent table hashes](recent_sources.json) identify the versions. The code and assessment were produced with OpenAI Codex and require independent review before reuse as a population sample.

```sh
python -m pip install -r investigations/irradiated/requirements.txt
python investigations/irradiated/check.py
python investigations/irradiated/preflight.py
python investigations/irradiated/recent.py
python investigations/irradiated/timing.py
python investigations/irradiated/refine.py
python investigations/irradiated/wider.py
python investigations/irradiated/figure.py
python investigations/irradiated/check.py
```
