# Research log

Use one row per sweep, including searches with no survivors. Record withdrawn leads and rejected triggers against their parent sample. Count that sample once, even when several rows describe it.

| Date (UTC) | Quest or object | Archive and sample size | Decisive test and reason for rejection |
| --- | --- | --- | --- |
| 2026-12-18 | Kepler-132 host assignment | Kepler, 133 b, 129 c and 49 d transits | Archived as suggestive. The north–south ordering disagrees with DR25. [Comparison](negative-results/kepler/README.md) |
| 2026-12-18 | OGLE-LMC-ECL-31706 | Roman, two eclipses | The [position](negative-results/lmc/README.md) was repeatable but both depth tests failed. Surface structure remains an alternative to [orbital change](negative-results/lmc/spacing/README.md). |
| 2026-12-19 | Eclipse colours | Kepler selection, 91 binaries, 86 usable Gaia fits | The [simultaneous-colour test](negative-results/kepler-eclipses/GAIA.md) missed its threshold. The earlier [infrared result](negative-results/kepler-eclipses/REPORT.md) stands for 14 pairs. |
| 2026-12-21 | Rapid eclipses in southern white dwarfs | Gaia DR4, 3,179 candidates | Only [J0952−3827](investigations/gaia-j0952/README.md) cleared the eight-event threshold, with 14 image-supported dips. La Silla recovered the timing independently. |
| 2026-12-21 | ZTF J2228+4949, smooth timing history withdrawn | Pan-STARRS, 28 nights | Correcting the timestamps to atomic time left a 2.60σ signal below the 3σ threshold. The Gaia test passed, but orbital evolution remains ambiguous. [Timing analysis](negative-results/ztf-j2228/README.md) |
| 2026-12-23 | Southern debris sweep | 35,080 southern white dwarfs, including 15,911 eligible for SkyMapper screening | Gaia flagged 76 (56 + 20 recovered) and SkyMapper 74 before further checks. Three candidates warranted follow-up. The rows below belong to this [one search](investigations/southern-debris/README.md), with every lead in [triage.csv](investigations/southern-debris/triage.csv). |
| 2026-12-23 | Gaia 6505553879119892352 | Southern debris sweep, Gaia DR4 | Likely instrumental. The broad band faded while blue light stayed flat seconds apart, inconsistent with obscuration. |
| 2026-12-23 | Gaia 4658683444691395328 | Southern debris sweep, Gaia DR4 | Likely instrumental. The broad band faded while blue light stayed flat seconds apart, inconsistent with obscuration. |
| 2026-12-23 | Gaia 5635270286631842560 | Southern debris sweep, Gaia DR4 | Likely instrumental. The broad band faded while blue light stayed flat seconds apart, inconsistent with obscuration. |
| 2026-12-23 | Gaia 5421775884784078976 | SkyMapper and Gaia, 15,911 screened | Absolute G = 7.4 placed the star outside the white dwarf selection on review. |
| 2026-12-23 | Gaia 6067949385138664832 | Gaia DR4, 35,080 southern white dwarfs | Crowding and a cataclysmic-variable classification score of 0.91 prevented a clean debris interpretation. |
| 2026-12-23 | Gaia 4624391493762056448 | SkyMapper and Gaia, 15,911 screened | One 2.27 mag loss with normal nights on either side. An eclipse remained possible. |
| 2026-12-23 | Withdrawn Hα absorption claim | Gaia XP, three southern debris candidates | The apparent line vanished when all spectral coefficients were retained. [Correction](https://github.com/EricHe98/astronomy-research/blob/af1140c3664d76b96646c3fa5bfdfabd40af1cc5/investigations/southern-debris/JOURNAL.md) |
| 2026-12-24 | Calcium emission around white dwarfs | SDSS-V, 16,754 selected, 16,666 usable spectra | 17 triggers in one sweep. [J2307−0002, rank 6](https://github.com/EricHe98/astronomy-research/pull/22) repeats across epochs. [J0413+0721, rank 13](leads/j0413-debris/README.md) needs another night. [Selection and controls](leads/j0413-debris/JOURNAL.md) |
| 2026-12-25 | Rapid velocity changes | Sloan, 1,144 targets, 923 with a testable sequence | Four triggers. No secure sub-hour orbit. [J0831+0013](investigations/wd-velocity/README.md) favors 85.68 minutes. [J0657−0504](leads/j0657-reflection/README.md) needs spectra on consecutive cycles. [All four decisions](investigations/wd-velocity/JOURNAL.md) |
| 2026-12-26 | White dwarf self-lensing | Gaia DR4 and TESS, 21,237 selected, 12,486 with two opportunities or more | No convincing lens among 200 repeat triggers. 199 exceeded the generous brightness estimate and the other favored a dip. [Search and decisions](negative-results/self-lensing-sb1/README.md) |
| 2026-12-26 | TIC 264171075 | Same self-lensing search, 32 usable aperture comparisons | All 32 showed a dip ending near the supposed pulse. |
| 2026-12-26 | TIC 70301206 | Same self-lensing search, two cycles in TESS sector 91 | The sole brightness exception. Both cycles showed a displaced dip and failed the two-sided pulse check. [Profiles](negative-results/self-lensing-sb1/README.md) |
| 2026-12-26 | DESI serendipitous tidal disruptions | DESI DR1, 49,794 screened of 6,435,196; 1,049 ZTF light curves | Known 2022emf ranked third of 4,025 profile-fitted survivors, retrospectively. Nine manually examined leads and 21 automated no-strong-flare checks established no defensible new TDE, but 94 of 124 ledger rows remain untested, including 53 green thirty-day flares outside the top forty. [Negative result](negative-results/desi-tde/README.md) · [Decision ledger](negative-results/desi-tde/dispositions.csv) |

## Catalogue and pipeline notes

2026-12-23 · Three SkyMapper batches returned XML errors with HTTP status 200. Rerunning recovered 608 missing southern targets. Only 204 additional stars met the quality and sampling cuts, including three readings per retained filter and five usable nights overall, raising the screened count from 15,707 to 15,911. The extra trigger showed cataclysmic-variable outbursts.

2026-12-23 · Of 35,080 southern white dwarfs, 768 EDR3 identifiers had no exact DR4 match. Cross-matching through `dr3_neighbourhood` recovered 754 probable matches. Of those, 38 passed relaxed cuts and none became a strong lead. Fourteen IDs remained unmatched.

2026-12-26 · FastSpecFit recorded no broad-line fit for the known TDE 2022emf, so a screen that trusts catalogue broad lines misses real events. Balmer emission with absent [O III] retrieved it.

2026-12-26 · A shared eRASS1 cone cache in the southern debris follow-up wrote zero catalogue sources within 2′ of J0646−7107, although `1eRASS J064618.3−710638` sits 107.5″ away. It didn't contaminate the aperture counts, but the clean claim was wrong. Query caches now carry hashes of their queries or parameter tuples, and downloads must match their promised format. The same review found that Philip P. Devine had already reported J2352−5459 on 6 December 2026 (`doi:10.5281/zenodo.24904919`), and his 48-table supplement doesn't contain J0954−4540 or J0646−7107. The investigation therefore presents J2352−5459 as independent characterization and the other two as provisionally novel.
