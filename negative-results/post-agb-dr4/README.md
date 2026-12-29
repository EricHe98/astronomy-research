> **Why this stopped** — The matched Gaia comparisons were too small to settle whether disc stars have more companions. The infrared pilot failed our whole-star flag and crowded-field fit requirements.<br>
> **What could reopen it** — A larger sample, repeated velocities and sky motion, plus calibrated infrared fits that can retain usable exposures. The 69-star census and seven main-table period recoveries survive.

# Do dusty discs betray hidden companions? · Inconclusive

A dying star can shed material in a shell, or leave warm dust circling the system. A second star could help trap the dust in a disc. If so, **can we pick out companions from the motion of the star with the disc?**

Gaia reported possible orbital motion more often for stars with discs. But the disc stars were generally brighter, making subtle motion easier to see. After improving the balance of the group means in brightness, distance and optical variability, the difference amounted to **two extra flags in 14 pairs against shells and one in 14 against bare stars**. Those are retrospective comparisons. If Gaia actually flagged 33% of disc stars and 10% of controls, this tighter design would pass both statistical tests only about **8%** of the time. A real excess could easily go undetected.

The biggest limitation comes before the first measurement. The source survey favoured stars whose positions Gaia could already fit well, potentially losing binaries. It also identified 17 of the 18 disc stars as known or possible binaries. All seven disc stars flagged by Gaia, including the supplementary solutions, belonged to the nine disc benchmarks with published orbits. **None of the other nine had a Gaia orbit or acceleration flag.** Seven of those nine had enough velocity dates for the separate search. A missing orbit says little about whether a star is alone.

![Matched comparisons, three giant stars too big for short orbits under the adopted model, the ambiguous velocity drift of V534 Lyr and infrared exclusions for every star](companions.png)

**Reading the figure.** A uses the frozen three-table definition of a Gaia flag. Its intervals resample pairs with the matches held fixed. B compares stellar radii with a generous estimate of the space available to a detached primary. C uses the better of two orbital orientations and only dates spanned by the velocities. D counts stars with at least one overflow or bloom flag within 1.5 pixels of the target. We excluded the entire star after such a flag. A single flag can be transient. An open circle does not guarantee a usable spectrum.

## What survived

| Confidence | Result |
|---|---|
| Established | Gaia main-table periods agree within 10% with seven of ten external benchmarks. The period-blind velocity search recovered five of ten. Three overlap the seven (HP Lyr, PS Gem and V421 CMa). The other two are 89 Her and V340 Ser. The two measurements share a mission. |
| Suggestive | V534 Lyr shows sky motion on a roughly five-year timescale. Its velocities drift, but they do not demonstrate a repeating orbit. HD 93662 has a separate long-period signal in light and velocity that needs another cycle. |
| Inconclusive | A population excess of companions, any previously unknown orbit, a compact companion, or a link between dust temperature and separation. No temperature test was possible. |

## Prior work and benchmarks

[González-Santamaría et al. (2024)](https://arxiv.org/abs/2406.07196) classified 18 disc, 29 shell and 22 stellar sources by their spectral energy distributions. These are infrared classes, not resolved images. [Kluska et al. (2022)](https://arxiv.org/abs/2201.13155) provide the disc cross-identifications. The external clocks below come from [Oomen et al. (2018)](https://arxiv.org/abs/1810.01842) except for the shell source BD+33 2642 from [Van Winckel et al. (2014)](https://arxiv.org/abs/1403.2605). The last column gives the highest velocity peak, including misses. All values are days.

| Star | Published | Gaia DR4 main ± formal error | Free velocity peak |
|---|---:|---:|---:|
| 89 Her | 289.1 | None, supplementary 289.8 ± 1.2 | 285.1 |
| BD+33 2642 | 1,105 | 1,095 ± 19 | No valid velocities |
| V729 Ara | 1,394 | 1,410 ± 64 and a conflicting 4.159 | 62.3, below threshold |
| HD 108015 | 906.3 | 935 ± 34 | 4 dates |
| HP Lyr | 1,818 | 1,692 ± 190 | 1,838 |
| PS Gem | 1,288.6 | 1,292 ± 16 | 1,308 |
| V1333 Sco | 649.8 | None | 8 dates |
| V340 Ser | 363.3 | None | 384.9 |
| V421 CMa | 115.951 | 115.82 ± 0.19 | 115.46 |
| V802 Car | 1,989 | 2,070 ± 182 | No valid velocities |

The analyst knew these stars and periods. The velocity solver received only times, velocities and uncertainties. Including the supplementary solution raises catalogue recovery to 8/10. Neither a period match nor a formal error validates the eccentricity, component masses or the evolutionary classification.

## Methods and error budget

**A · Companion indicators.** The frozen test counts one flag per star across three main DR4 tables covering two-body orbits, accelerations and nonlinear spectroscopy. Of 69, ten have two-body solutions, one has acceleration alone, none has a nonlinear spectroscopic trend. Keep even the questionable short fits. Excluding them after looking at the results would favour the disc group.

| Infrared class | Any flag | Two-body | Includes single-lined velocity fit | Median RUWE | Median excess noise (mas) | Median velocity scatter (km/s) |
|---|---:|---:|---:|---:|---:|---:|
| Disc | 6/18 | 6 | 2 | 1.231 | 0.111 | 4.67 (15) |
| Shell | 2/29 | 1 | 0 | 1.102 | 0.060 | 14.22 (27) |
| Stellar | 3/22 | 3 | 2 | 1.052 | 0.032 | 11.96 (21) |

RUWE measures disagreement with motion of a single star. All 69 use the same single-star pipeline. Scatter counts in parentheses indicate availability. Fainter controls have noisier spectra. A changing spectrum or a shifting centre of light can also come from pulsation, convection, a nearby source or asymmetric dust.

Match without replacement on log published distance, Gaia G and log of the G 95th–5th percentile range plus 0.03 mag. Maximise pair count within factors of two in distance and three in shifted variability and 2.5 mag in G. Then minimise squared scaled differences. One-sided exact sign tests use only pairs where the flags differ. Holm accounts for two comparisons within each analysis.

| Comparison | Disc vs control | Disc-only vs control-only | Difference (percentage points) | Holm p | Largest imbalance¹ |
|---|---:|---:|---:|---:|---:|
| Frozen, shell | 6 vs 2 of 18 | 5 vs 1 | +22 | 0.219 | 0.378 |
| Frozen, stellar | 5 vs 3 of 17 | 5 vs 3 | +12 | 0.363 | 0.431 |
| Tighter, shell | 3 vs 1 of 14 | 3 vs 1 | +14 | 0.625 | 0.094 |
| Tighter, stellar | 4 vs 3 of 14 | 4 vs 3 | +7 | 0.625 | 0.099 |

¹ Absolute mean difference divided by the original pooled standard deviation. Brightness missed the frozen 0.25 limit in both comparisons. The retrospective match caps all three mean imbalances at 0.10. Individual pairs can still differ by 2.28 mag in G or a factor of 1.87 in distance. The tighter shell match drops flagged HD 108015, HP Lyr and V802 Car. The tighter stellar match drops HD 108015 and PS Gem. Neither comparison estimates an intrinsic binary fraction. The pair bootstrap illustrates counting uncertainty alone. The sign tests assume exchangeability within pairs, particularly doubtful for the brighter disc sample.

**What the matching leaves out.** G variability includes eclipses and obscuration, so matching can remove part of a binary signal. We did not match temperature. Of 29 shells, 14 exceed 9,000 K. Only 6 of those 14 have ten usable velocity dates, versus 13 of the other 15. Unequal coverage affects which orbits Gaia can find.

**Retrospective census.** We kept the same pairs throughout. Adding the main multiple-orbit table flags V360 Cyg. Adding the supplementary orbit of 89 Her then adds a matched disc star. Neither extension establishes an excess.

| Tables counted | Disc / shell / stellar flags | Tighter disc vs shell | Tighter disc vs stellar |
|---|---:|---:|---:|
| Frozen three | 6 / 2 / 3 | 3 vs 1 | 4 vs 3 |
| All four main tables | 6 / 2 / 4 | 3 vs 1 | 4 vs 4 |
| Main plus supplementary | 7 / 2 / 4 | 4 vs 1 | 5 vs 4 |

**How much could we detect?** At hypothetical flag rates of 33% versus 10%, two independent comparisons of 14–18 pairs would have roughly 4–9% power to pass both Holm tests. Reusing the actual disc stars gives 8.3% for the tighter design and 15.3% for the original one. Even at 60% versus 10%, these rise only to 64% and 81%. These calculations test the counting rule alone. The original matches already failed mean balance.

**B · The infrared limit.** We found 28,218 star–product pairs across 26,687 distinct SPHEREx DR1 and QR3 products. Our frozen rule excluded an entire star if even one exposure had OVERFLOW or BLOOM within 1.5 pixels. The [SPHEREx photometry guidance](https://irsa.ipac.caltech.edu/data/SPHEREx/docs/SPHEREx_Expsupp.pdf#page=45) masks BLOOM in the fit and does not prescribe this whole-star OVERFLOW veto. A flag need not mean every spectrum is clipped.

The five-star pilot and four additional fields produced no clean calibration star. In crowded fields P024, P113 and P014, respectively 323, 318 and 310 scene fits were singular. Of 5,787 star–product pairs inspected, 1,561 had at least one core flag. Screening stopped early for 58 stars, leaving 22,431 pairs unexamined. All 18 disc targets had repeated flags and 17 showed blooming. Four shell stars and one stellar control had no core flag. We retain a coverage and quality census. The temperature test never ran. The 0.75–5 µm range would also miss the 10 µm silicate feature.

**C · Can the star fit inside the proposed orbit?** A detached giant must fit inside its Roche lobe, the region where gas remains bound to that star. Estimate radius from published luminosity and temperature. Apply [Eggleton’s lobe approximation](https://doi.org/10.1086/160960) over mass ratios 0.001–100,000, allowing a 0.9 solar-mass primary and even a circular orbit. These are model checks, with uncertainty in the stellar properties, not dynamical masses.

| Single-lined fit | Period (days) | Velocity semi-amplitude (km/s) | Formal mass function (solar masses) | Star / largest circular lobe (solar radii) |
|---|---:|---:|---:|---:|
| V729 Ara | 4.159 | 18.00 ± 0.71 | 0.00152 | 106 / 9 |
| HD 53300 | 7.930 | 0.60 ± 0.09 | 0.000000173 | 58 / 13 |
| V760 Sgr | 24.747 | 26.25 ± 2.23 | 0.0407 | 55 / 28 |
| V421 CMa, known | 115.824 | 15.75 ± 0.97 | 0.0382 | 79 / 79 |

For the first three, even the lower luminosity bounds at fixed temperature imply radii of 87, 53 and 52 solar radii. Their short clocks are implausible for detached stars with the published parameters. **Even the secure V421 CMa orbit challenges the adopted stellar sizes.** The table allows an almost massless companion, which cannot cause the measured speed changes. Requiring the mass function as well limits the available radius to about 32 solar radii for Gaia’s eccentric fit at closest approach, or 50 for Oomen’s circular fit. Both are below the catalogue estimate of 79. [Bollen et al. (2022)](https://doi.org/10.1051/0004-6361/202243429) obtained 26.7 solar radii in a jet model that already required the star to fit inside its lobe. Stellar radii, extinction, line formation and the assumption of a detached low-mass giant all warrant scrutiny.

**The extra main-table flag.** V360 Cyg has a 35.191-day pulsation and a proposed 2.984-day spectroscopic orbit. Gaia brightness peaks at 35.27 days. At the published temperature even the lower luminosity bound implies 39 solar radii, against less than 7 available in the short orbit. We keep the flag but reject a detached giant on that clock under these assumptions.

**Two unresolved stars.** HD 93662 has a roughly 1,701-day signal in both velocity and light (velocity Holm p = 0.011). Dust in a disc around both stars could periodically obscure the brighter star, as in [RVb variables](https://arxiv.org/abs/1711.03414). Barely one cycle is covered. The previously reported 572 days is almost exactly a third of that timescale. One non-sinusoidal variation fits as well as two independent clocks. Moreover, if a circular orbit shared the tilt of the [resolved disc](https://doi.org/10.1017/pasa.2025.10079), a companion of at least 0.08 solar masses around a primary of at most 0.9 would produce a velocity semi-amplitude of at least 0.93 km/s. We measure only 0.33–0.36 km/s. Independent spectra over several cycles are needed before assigning that signal to an orbit.

V534 Lyr (HD 172324) has a 1,767 ± 164 day astrometric fit. The published distance is 1,807 pc (about 5,900 light-years). Gaia’s orbital parallax of 0.505 ± 0.018 mas separately implies about 1,980 pc by inversion. At the published distance the 0.620 mas motion is about 14 stellar radii, too large for convection confined to the photosphere. Gaia flags 49, 54 and 55 record a failed joint astrometric and spectroscopic fit with poor goodness of fit. A total mass of 1.5 solar masses would imply a 3.27 AU relative semimajor axis. Over just 1.05 cycles, Gaia velocities have 12.95 km/s residual scatter under the nominal orbit versus 11.49 for a straight drift. Eight [independently published spectra](https://arxiv.org/abs/1802.06615) do not distinguish the orbit from a constant when we vary the period by one formal error. Line splitting and the star’s disputed evolutionary stage make this a poor anchor for a population claim.

See the [decisions, alternatives and source checks](JOURNAL.md), [69-star ledger](ledger.csv) and [offline replay](REPRODUCE.md). Priority remains unresolved. No discovery is claimed.

## External Handoff

- Hans Van Winckel / KU Leuven could compare the velocity residuals with long-baseline HERMES measurements.
- Devika Kamath / Macquarie could reassess the luminosities, extinction and post-AGB classifications.
- Iker González-Santamaría could check the parent selection and counterparts against the original fits.
- For V534 Lyr, follow high-excitation absorption lines through a second velocity reversal and monitor light changes simultaneously.
- For the dust test, obtain unsaturated spectra of the same disc and control stars and calibrate crowded fields first.
