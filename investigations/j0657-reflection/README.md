# MGAB-V1222 · A moving hydrogen line in a probable heated binary

**Every 3 hours and 7 minutes, we see a star brighten and fade. On two nights, a bright stripe in its spectrum moved from red to blue just as the star reached its brightest point.** That is what we would expect if a white dwarf lights up the side of a cooler star facing it. We see that hot face most clearly when the cooler star is passing behind the white dwarf. Its motion then changes from away from us to toward us.

The [AAVSO International Variable Star Index](https://www.aavso.org/vsx/index.php?view=detail.top&oid=1540452) already lists MGAB-V1222 as a reflection variable with this brightness cycle. **The contribution here is a test of that explanation using velocities.** The moving line is the strongest clue. The broad lines attributed to the white dwarf appear to move the other way, but that measurement is less secure. Two nights supply most of the velocity information and both cover the same part of the cycle.

![An illuminated companion, ZTF brightness of both neighbors, all eleven Sloan spectra and the proposed opposing velocities.](binary.png)

**Established** — A 187.25-minute brightness cycle and a shifting narrow hydrogen line. The red light varies much more than the blue. The neighboring variable cannot explain most of this signal.

**Probable** — A close binary with an illuminated companion orbiting once per brightness cycle. The most serious alternative is a longer orbit producing two brightness peaks per turn. A moving region of gas could also mimic a companion's surface.

**Suggestive** — Opposite motion in the broad absorption lines. **Inconclusive** — The masses, the companion’s exact type, the presence of eclipses and whether the stars exchange gas. There is no evidence here for a sub-hour orbit or a pair of white dwarfs.

## What was known

J065759.52−050454.3, Gaia DR3/DR4 `3101596034218137728`, SDSS ID `74637484`. At 104.49798°, −5.08175° the Sloan fiber center agrees within 0.2″. A second variable lies 5.9″ west. Priority for the velocity interpretation remains provisional. See the [search record](JOURNAL.md).

| Source | Previous result | This test |
|---|---|---|
| [MGAB variable-star project](https://sites.google.com/view/mgab-astronomy/variable-stars) and [VSX via VizieR](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=B/vsx/vsx&-c=104.4979811%20-5.08175495&-c.rs=12) | MGAB-V1222, class R, 0.1300346 d (187.249824 min), r ≈ 17.5–17.7 | Independent fits to Gaia and the largest ZTF red series give 187.25154 and 187.25151 min. The difference from the catalogue is about 0.10 s per turn. It does not measure orbital decay. |
| [Chen et al. ZTF catalogue](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/ApJS/249/18/table2&-c=104.4979811%20-5.08175495&-c.rs=12) | Western star ZTF J065759.12−050454.9, BY Dra variable at 5.46744 days | Its red light varies weakly at the target period. Subtracting it leaves most of the wave. |
| [Gentile Fusillo et al.](https://arxiv.org/abs/2106.07669) | White dwarf candidate, probability 0.798. Single hydrogen-atmosphere solution near 10,160 K, 0.124 solar masses | Composite light and strong modulation make a single-star mass unsafe. No component temperature measured here. |
| [Gaia DR4](https://gea.esac.esa.int/archive/) | Best variability class ECL, G = 17.37, BP−RP = 0.13 | Smooth brightness wave in 76 G visits. A classification label alone does not demonstrate eclipses. |
| [Parent velocity search](https://github.com/EricHe98/astronomy-research/pull/25) | One of four rapid alerts among 1,144 Sloan targets. A 34.57-minute fit failed the timing tests. | A longer clock fits the light from three surveys and predicts the direction of the narrow line's motion. |

## What the telescopes saw

We set the period and the time of faintest light from Gaia and four ZTF series [before opening the TESS images](https://github.com/EricHe98/astronomy-research/commit/296a680). In three usable TESS seasons the star field brightens at the predicted times. TESS blends the two stars. The two longest **resolved** red series were recovered separately from the ZTF bulk archive after the initial service timed out.

| Light test | Signed semi-amplitude at the fixed phase |
|---|---:|
| Gaia G, 76 visits | 68.9 ± 1.4 millimagnitudes |
| ZTF, largest blue / red / near-infrared i series | 39.9 ± 2.1 / 90.9 ± 1.5 / 104 ± 9 millimagnitudes |
| Western variable, largest ZTF red series | 9.0 ± 4.4 millimagnitudes |
| Target minus neighbor, 740 simultaneous red pairs | 81.3 ± 4.1 millimagnitudes |
| TESS, 17,199 readings across 63 days | 1.68 ± 0.06 electrons/s in the direction predicted. Sector estimates span 1.43–1.73. |

The uncertainties group measurements by day. The spread between TESS seasons exceeds the combined statistical error. For TESS, none of 32,768 random day-sign trials reached the measured amplitude. That is the experiment's resolution. It does not quantify the odds of a binary. The [full record](evidence.json) includes shorter light curves, rejected sector geometry and alternate periods.

### Spectroscopic methods and errors

We tested all eleven 15-minute Sloan integrations from four nights. At fixed phase φ measured from faintest light, gas on the illuminated face should have velocity γ + K sin(2πφ), with γ the mean offset. The primary should move with the opposite sign. We integrated the motion over each exposure. For the emission line we fit the pixels directly, allowing the line strength to vary and integrating over width and velocity offset. We added 35 km/s of scatter per exposure. The six clearest peaks appear in panel D. The fits include all eleven, including the weak first two nights.

| Challenge | Emission semi-amplitude in km/s, median and central 68% |
|---|---:|
| Hα, all nights | 236 (209–264), central 95% 182–291 |
| Only MJD 59275 / only 59293 | 231 (189–274) / 223 (168–277) |
| Exclude the suspect pixel’s entire exposure and the poorest spectrum | 241 (210–271) |
| Fit the measured sky spectrum too and enlarge pixel errors by 50% | 235 (201–268) |
| Hβ instead of Hα | 247 (217–278) |

The second line shares the spectrograph, nights and calibration. The Hα line moves by over 200 km/s during each of the two informative sequences. The measured terrestrial oxygen reference varies by under 15 km/s within either sequence. Only the observed ordering ranked first among 576 possible within-night orders. Several were nearly tied. This is a retrospective check.

**The weaker measurement matters.** Emission filling the centers of absorption lines could create apparent opposite motion. We discarded Hα and masked the inner 650 km/s on either side of Hβ, Hγ and Hδ. Ten spectra passed the original quality cuts. Fitting the remaining wings with a 35 km/s floor plus a shared 25 km/s per night gives 98 ± 34 km/s opposite to the emission. Different masks give 76–122. Removing either strong night gives 65 ± 44 or 128 ± 49. This is too fragile for a precise mass ratio.

### Could two brightness peaks be hiding a longer orbit?

We freed the emission phase and allowed each clock its own speed. The known brightness period wins, but only a fraction of the orbit was observed spectroscopically. We tested the same three periods again with wider speed bounds and an alternative line shape. The table shows the spread in conditional weights. These probabilities compare three circular line-motion models only.

| Prior weights for 3.12 / 6.24 / 1.56 hours | 3.12 h | 6.24 h | 1.56 h |
|---|---:|---:|---:|
| Equal | 97.0–97.3% | 2.4–2.8% | 0.27% |
| Stress test, 1 / 89 / 10% | 28–31% | 68–71% | 0.8–0.9% |

The longer orbit needs an emission speed near 425–431 km/s. If that speed traced the companion’s center, the minimum mass implied for the other body would be about **2.1 solar masses**, too high for an ordinary white dwarf. The lower tail allows less, and flowing gas need not trace either star. This is a reason to test the longer orbit with spectra around the other half of the cycle. It is not evidence for a massive dark companion.

## Why the measurement is useful

| Physical quantity | Constraint |
|---|---|
| Distance and brightness | Parallax 2.767 ± 0.061 mas, about 1,180 light-years (1,153–1,205 by direct inversion), absolute G ≈ 9.58 before extinction. No parallax zero-point correction. |
| Brightness period | About 187.2515 min. Removing whole seasons in Gaia G and the largest ZTF g and r series spans 187.2514–187.2517. This is a sensitivity range. |
| Projected separation | About 601,000 km for illustrative speeds of 100 and 236 km/s. Roughly 1.6 times the Earth–Moon distance. |
| Rotation alone | At 3.12 h the emitting point needs a spin radius of at least 0.61 solar radii to reach 236 km/s. A spot on a compact white dwarf cannot do this. Extended gas could. |

An illuminated star can show a smaller velocity than its center of mass, because most photons come from the side closer to the other star. This is the [center-of-light problem studied in NN Ser](https://arxiv.org/abs/0909.4307). At a primary speed of 100 km/s, the two projected masses M sin³ i would be 0.36 and 0.15 Suns if the emission traced the center. If it traces 85% of the true speed, they become **0.53 and 0.19**. At 70% they become 0.87 and 0.26. These are scenarios, not measurements of either mass.

**The deciding observation** would be a full orbit of short spectra repeated on another night, especially phases 0.75–1.0 where the two kinematic models are least constrained. Absorption from the cool star would test the center-of-light correction. A line that drifts away from the brightness phase, a second cycle with different velocities, or evidence of a gas stream would overturn the simple heated-face interpretation. [Reproduction and error model](REPRODUCE.md) · [Adversarial checks](JOURNAL.md)

## External Handoff

- The maintainer could share this with [Steven Parsons in the Sheffield astronomy group](https://sheffield.ac.uk/mps/people/all-academic-staff/steven-parsons) for a center-of-light assessment.
- Include VSX 1540452, Gaia 3101596034218137728 and all eleven line profiles with their timestamps.
- Credit the MGAB/VSX reflection classification and flag the separate western BY Dra star.
- Ask for full-phase Hα and infrared absorption velocities to distinguish 3.12 from 6.24 hours.
- No contact or submission has been made.
