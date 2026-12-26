# Research log

Use one row per sweep, including searches with no survivors. Record withdrawn leads and rejected triggers against their parent sample. Count that sample once, even when several rows describe it.

| Date (UTC) | Quest or object | Archive and sample size | Decisive test and reason for rejection |
| --- | --- | --- | --- |
| 2026-12-18 | Kepler-132 host assignment | Kepler, 133 b, 129 c and 49 d transits | Archived as suggestive. The north–south ordering disagrees with DR25. [Comparison](negative-results/kepler/README.md) |
| 2026-12-18 | OGLE-LMC-ECL-31706 | Roman, two eclipses | The [position](negative-results/lmc/README.md) was repeatable but both depth tests failed. Surface structure remains an alternative to [orbital change](negative-results/lmc/spacing/README.md). |
| 2026-12-19 | Eclipse colours | Kepler selection, 91 binaries, 86 usable Gaia fits | The [simultaneous-colour test](negative-results/kepler-eclipses/GAIA.md) missed its threshold. The earlier [infrared result](negative-results/kepler-eclipses/REPORT.md) stands for 14 pairs. |
| 2026-12-21 | Rapid eclipses in southern white dwarfs | Gaia DR4, 3,179 candidates | Only [J0952−3827](investigations/gaia-j0952/README.md) cleared the eight-event threshold, with 14 image-supported dips. La Silla recovered the timing independently. |
| 2026-12-21 | ZTF J2228+4949, smooth timing history withdrawn | Pan-STARRS, 28 nights | Correcting the timestamps to atomic time left a 2.60σ signal below the 3σ threshold. The Gaia test passed, but orbital evolution remains ambiguous. [Open PR #19](https://github.com/EricHe98/astronomy-research/pull/19) |
| 2026-12-23 | Gaia 6505553879119892352 | Gaia DR4, 35,080 southern white dwarfs | Rejected as obscuration. The broad band faded repeatedly while blue light stayed flat seconds apart. [Debris search](https://github.com/EricHe98/astronomy-research/pull/24) |
| 2026-12-23 | Gaia 4658683444691395328 | Gaia DR4, same 35,080 | Rejected as obscuration for the same mismatch between near-simultaneous bands. |
| 2026-12-23 | Gaia 5635270286631842560 | Gaia DR4, same 35,080 | Rejected as obscuration for the same mismatch between bands. |
| 2026-12-23 | Gaia 5421775884784078976 | SkyMapper and Gaia, 15,911 screened | Absolute G = 7.4 placed the star outside the white dwarf selection on review. |
| 2026-12-23 | Gaia 6067949385138664832 | Gaia DR4, 35,080 southern white dwarfs | Crowding and a cataclysmic-variable classification score of 0.91 prevented a clean debris interpretation. |
| 2026-12-23 | Gaia 4624391493762056448 | SkyMapper and Gaia, 15,911 screened | One 2.27 mag loss with normal nights on either side. An eclipse remained possible. |
| 2026-12-23 | Withdrawn Hα absorption claim | Gaia XP, three southern debris candidates | The apparent line vanished when all spectral coefficients were retained. [Correction](https://github.com/EricHe98/astronomy-research/blob/af1140c3664d76b96646c3fa5bfdfabd40af1cc5/investigations/southern-debris/JOURNAL.md) |
| 2026-12-25 | Rapid velocity changes | Sloan, 1,144 targets, 923 with a testable sequence | Four triggers. No secure sub-hour orbit. [J0831+0013](investigations/wd-velocity/README.md) favors 85.68 minutes. [J0657−0504](leads/j0657-reflection/README.md) needs spectra on consecutive cycles. [All four decisions](investigations/wd-velocity/JOURNAL.md) |
| 2026-12-26 | White dwarf self-lensing | Gaia DR4 and TESS, 21,237 selected, 12,486 with two opportunities or more | No convincing lens among 200 repeat triggers. 199 exceeded the generous brightness estimate and the other favored a dip. [All decisions](https://github.com/EricHe98/astronomy-research/blob/b7884bc01d83a5958b9894f1c30d16d456025b4a/investigations/self-lensing-sb1/evidence.json.gz) |
| 2026-12-26 | TIC 264171075 | Same self-lensing search, 32 usable aperture comparisons | All 32 showed a dip ending near the supposed pulse. |
| 2026-12-26 | TIC 70301206 | Same self-lensing search, two cycles in TESS sector 91 | The sole brightness exception. Both cycles showed a displaced dip and failed the two-sided pulse check. [Profiles](https://github.com/EricHe98/astronomy-research/blob/b7884bc01d83a5958b9894f1c30d16d456025b4a/investigations/self-lensing-sb1/README.md) |
| 2026-12-26 | Planetary embryo collisions | Gaia DR4 all sky, 12,834 main-sequence dippers, 5,243 epoch curves, 960 sustained dips scored in WISE | The search recovered HD 166191 blind. One dusty lead shows a real coincident dip and brightening that the archives cannot separate from disk variability. [Negative result](negative-results/planetary-collision/README.md) |

## Catalogue and pipeline notes

2026-12-23 · Three SkyMapper queries returned error pages with HTTP status 200, excluding 608 southern white dwarfs. Checking response headers and rerunning raised the screened sample from 15,707 to 15,911. The additional candidate showed cataclysmic-variable outbursts.
