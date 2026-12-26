# Research log

Each row records a failed hunt, withdrawn lead or rejected trigger. Rows from the same search share a denominator. A rejection applies to the stated interpretation.

| Date (UTC) | Quest or object | Archive and sample size | Decisive test and reason for rejection |
| --- | --- | --- | --- |
| 2026-12-23 | Gaia 6505553879119892352 | Gaia DR4, 35,080 southern white dwarfs | Rejected as obscuration. The broad band faded repeatedly while blue light stayed flat seconds apart. [Debris search](https://github.com/EricHe98/astronomy-research/pull/24) |
| 2026-12-23 | Gaia 4658683444691395328 | Gaia DR4, same 35,080 | Rejected as obscuration for the same mismatch between near-simultaneous bands. |
| 2026-12-23 | Gaia 5635270286631842560 | Gaia DR4, same 35,080 | Rejected as obscuration for the same mismatch between bands. |
| 2026-12-23 | Gaia 5421775884784078976 | SkyMapper and Gaia, 15,911 screened | Absolute G = 7.4 placed the star outside the white dwarf selection on review. |
| 2026-12-23 | Gaia 6067949385138664832 | Gaia DR4, 35,080 southern white dwarfs | Crowding and a cataclysmic-variable classification score of 0.91 prevented a clean debris interpretation. |
| 2026-12-23 | Gaia 4624391493762056448 | SkyMapper and Gaia, 15,911 screened | One 2.27 mag loss with normal nights on either side. An eclipse remained possible. |
| 2026-12-23 | Withdrawn Hα absorption claim | Gaia XP, three southern debris candidates | The apparent line vanished when all spectral coefficients were retained. [Correction](https://github.com/EricHe98/astronomy-research/blob/af1140c3664d76b96646c3fa5bfdfabd40af1cc5/investigations/southern-debris/JOURNAL.md) |
| 2026-12-26 | White dwarf self-lensing | Gaia DR4 and TESS, 21,237 selected, 12,486 with two opportunities or more | No convincing lens among 200 repeat triggers. 199 exceeded the generous brightness estimate and the other favored a dip. [All decisions](https://github.com/EricHe98/astronomy-research/blob/b7884bc01d83a5958b9894f1c30d16d456025b4a/investigations/self-lensing-sb1/evidence.json.gz) |
| 2026-12-26 | TIC 264171075 | Same self-lensing search, 32 usable aperture comparisons | All 32 showed a dip ending near the supposed pulse. |
| 2026-12-26 | TIC 70301206 | Same self-lensing search, two cycles in TESS sector 91 | The sole brightness exception. Both cycles showed a displaced dip and failed the two-sided pulse check. [Profiles](https://github.com/EricHe98/astronomy-research/blob/b7884bc01d83a5958b9894f1c30d16d456025b4a/investigations/self-lensing-sb1/README.md) |

## Catalogue and pipeline notes

2026-12-23 · Three SkyMapper queries returned error pages with HTTP status 200, excluding 608 southern white dwarfs. Checking response headers and rerunning raised the screened sample from 15,707 to 15,911. The additional candidate showed cataclysmic-variable outbursts.
