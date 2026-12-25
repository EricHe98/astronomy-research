# MGAB-V1222 · A moving hydrogen line in a probable heated binary

**The light repeats every 3 hours and 7 minutes. Does that mark one orbit or half of one?** On two nights, a bright hydrogen line moved from red to blue near maximum light. That is the moment when a star showing us its heated face should change from moving away to moving toward us. A star brightening twice per orbit because tides stretch it should be moving fastest along our line of sight then.

**The catch is that both good nights sampled the same half of a possible 6.24-hour orbit.** Just two noisy spectra near minimum light sample the other half. Allow the line to disappear when the heated face turns away and the two periods fit nearly equally well. The timing argues strongly against the simplest tidal explanation. **We cannot rule out a 6.24-hour orbit.**

**What might be new?** [MGAB/VSX](https://www.aavso.org/vsx/index.php?view=detail.top&oid=1540452) already identified the brightness cycle and reflection effect. Sloan already classified a white dwarf plus a main-sequence star and published nightly velocities. We found no earlier report tracing the **narrow Hα line through the brightness maximum on two nights**. Priority for that specific measurement remains provisional.

![The heated-face hypothesis, resolved light curves, eleven Sloan spectra, velocities, predictions for consecutive cycles and the leverage of the first night.](binary.png)

- **Established** — A 187.25-minute brightness cycle and a moving narrow hydrogen line. The western variable accounts for little of the resolved signal.
- **Probable** — A heated companion. One orbit per brightness cycle is the leading interpretation, conditional on where the light and the line originate.
- **Suggestive** — The white dwarf’s broad lines move the other way. **Inconclusive** — Unique orbital period, masses, eclipses, mass transfer and whether gas follows a stellar surface. There is no evidence here for a sub-hour orbit or two white dwarfs.

## What was known

J065759.52−050454.3, Gaia DR3/DR4 `3101596034218137728`, SDSS ID `74637484`. At 104.49798°, −5.08175° the Sloan fiber center agrees within 0.2″. A second variable lies 5.9″ west. The [search record](JOURNAL.md) separates previous observations from line measurements.

| Source | Previous result | This test |
|---|---|---|
| [MGAB variable-star project](https://sites.google.com/view/mgab-astronomy/variable-stars) and [VSX via VizieR](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=B/vsx/vsx&-c=104.4979811%20-5.08175495&-c.rs=12) | MGAB-V1222, class R, 0.1300346 d (187.249824 min), r ≈ 17.5–17.7 | Independent fits to Gaia and the largest ZTF red series give 187.25154 and 187.25151 min. The difference from the catalogue is about 0.10 s per turn. It does not measure orbital decay. |
| [Chen et al. ZTF catalogue](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/ApJS/249/18/table2&-c=104.4979811%20-5.08175495&-c.rs=12) | Western star ZTF J065759.12−050454.9, BY Dra variable at 5.46744 days | Its red light varies weakly at the target period. Subtracting it leaves most of the wave. |
| [Gentile Fusillo et al.](https://arxiv.org/abs/2106.07669) | White dwarf candidate, probability 0.798. Single hydrogen-atmosphere solution near 10,160 K, 0.124 solar masses | Composite light and strong modulation make a single-star mass unsafe. No component temperature measured here. |
| [Gaia DR4](https://gea.esac.esa.int/archive/) | ECL score 0.832, no row in the dedicated eclipsing-binary table, G = 17.37, BP−RP = 0.13 | Smooth brightness wave in 76 G visits. A classification label alone does not demonstrate eclipses. |
| [SIMBAD bibliography](https://simbad.cfa.harvard.edu/simbad/sim-id?Ident=Gaia%20DR3%203101596034218137728) and [Vincent et al.](https://arxiv.org/abs/2308.05572) | Three references, DA classification from Gaia spectrophotometry, no radial velocity listed in SIMBAD | The classification is compatible with a hydrogen-atmosphere white dwarf. |
| [Sloan DR19 SnowWhite visits](https://data.sdss.org/sas/dr19/spectro/astra/0.6.0/summary/astraAllVisitSnowWhite-0.6.0.fits.gz) | DA_MS on **4/4** nights. Whole-spectrum velocities −472 ± 81, −301 ± 22, +566 ± 58, +540 ± 92 km/s in time order | In the two best sequences the narrow Hα peak goes from +68 to −165 and +33 to −190 km/s **within** each night. The two estimators disagree. |
| [Sloan DA binary catalogue](https://www.sdss.org/dr19/data_access/value-added-catalogs/?vac_id=10029) and [corresponding analysis](https://arxiv.org/abs/2509.02906) | No matching entry among 5,817 stars and 42,575 velocities. The same search recovers J0831 and all five of its velocities. | This selected DA sample can miss composite spectra. Absence there cannot establish priority. |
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

**Would alternate peaks look different?** We allowed consecutive cycles to differ at the 6.24-hour frequency and its third harmonic. Day-grouped tests gave p = 0.76 for Gaia, 0.42 for resolved ZTF red light and 0.86 for TESS. Approximate 95% upper scales for the 6.24-hour semi-amplitude are 3.4 and 8.5 millimagnitudes and 0.20 electrons/s respectively. Two identical peaks would pass this test. The timing and these retrospective tests use the same light curves.

### Spectroscopic methods and errors

We tested all eleven 15-minute Sloan integrations from four nights. At fixed phase φ measured from faintest light, gas on the illuminated face should have velocity γ + K sin(2πφ), with γ the mean offset. The primary should move with the opposite sign. For this fixed-phase test we averaged velocities over each exposure and approximated broadening at 250 km/s. The direct comparison below recalculates broadening for each orbit. For the emission line we fit the pixels directly, allowing the line strength to vary and integrating over width and velocity offset. We added 35 km/s of scatter per exposure. The six clearest peaks appear in panel D. The fits include all eleven, including the weak first two nights.

| Challenge | Emission semi-amplitude in km/s, median and central 68% |
|---|---:|
| Hα, all nights | 236 (209–264), central 95% 182–291 |
| Only MJD 59275 / only 59293 | 231 (189–274) / 223 (168–277) |
| Exclude the suspect pixel’s entire exposure and the poorest spectrum | 241 (210–271) |
| Fit the measured sky spectrum too and enlarge pixel errors by 50% | 235 (201–268) |
| Hβ instead of Hα | 247 (217–278) |

The second line shares the spectrograph, nights and calibration. The Hα line moves by over 200 km/s during each of the two informative sequences. The measured terrestrial oxygen reference varies by under 15 km/s within either sequence. Only the observed ordering ranked first among 576 possible within-night orders. Several were nearly tied. This is a retrospective check.

**The weaker measurement matters.** Emission filling the centers of absorption lines could create apparent opposite motion. We discarded Hα and masked the inner 650 km/s on either side of Hβ, Hγ and Hδ. Ten spectra passed the original quality cuts. Fitting the remaining wings with a 35 km/s floor plus a shared 25 km/s per night gives 98 ± 34 km/s opposite to the emission. Different masks give 76–122. Removing either strong night gives 65 ± 44 or 128 ± 49. This is too fragile for a precise mass ratio.

### What actually separates the periods?

The six clear peaks are on nights 59275 and 59293, **138 brightness cycles apart**. With two peaks per orbit, the two sequences are separated by about 69 orbits and cover the same part of the motion. Only night 59273 samples the other half. Those two spectra have weak positive bumps at +145 and +198 km/s. Neither provides a secure velocity by itself.

We let each period choose its own speed, mean velocity and phase, with the same prior ranges, exposure broadening model and shared night errors. The entries below are **natural log evidence differences**. Positive favors 3.12 h. A difference of +3.21 means the data are about 25 times as likely under that model after averaging over its allowed parameters. These tests reuse spectra and must not be multiplied together.

| Hα test | Reference | Fit sky and raise pixel errors 50% | Also raise velocity scatter |
|---|---:|---:|---:|
| Free phase, all four nights | +3.21 | +1.54 | +1.36 |
| Only the two strong nights | −0.52 | −0.32 | −0.22 |
| Omit 59273 | −0.57 | −0.34 | −0.23 |
| Allow equal prior odds of **no line** on 59273 | +0.63 | +0.06 | +0.09 |
| Heated face vs ordinary tidal double wave, phase tolerance ±0.05 orbit | +19.85 | +15.85 | +7.77 |

**Why the last row differs.** At maximum light the heated-face model predicts a crossing of the mean velocity. A tidally stretched star seen broadside predicts a velocity extreme for either component. Even the two good nights alone strongly favor a crossing when those phases are fixed. A moving gas stream, a magnetic structure or a different source of the two peaks could break that link. A free-phase 6.24-hour model can then reproduce the observed slope.

In the free-phase fit the Hα speeds are **224 (195–254)** and **424 (367–482) km/s** for the short and long orbits respectively, with central 68% ranges. The latter would imply a mass function of 2.05 solar masses (95% range 0.80–4.32) **if** the line traced a stellar center. The median would require a companion more massive than an ordinary white dwarf. The lower tail, sensitivity to allowed mean velocity and an uncertain emission site prevent a mass-based exclusion.

The reference comparison gives 96% weight to 3.12 h with equal starting odds, 22% with deliberately hostile 1:89 odds. Larger errors plus sky give 80% and 4%. These are conditional on two sinusoidal models with a line present. With intermittent emission and the larger errors, equal starting odds give just 52%. See the [journal](JOURNAL.md) for the boundary tests and earlier three-period fit.

## Why the measurement is useful

| Physical quantity | Constraint |
|---|---|
| Distance and brightness | Parallax 2.767 ± 0.061 mas, about 1,180 light-years (1,153–1,205 by direct inversion), absolute G ≈ 9.58 before extinction. No parallax zero-point correction. |
| Brightness period | About 187.2515 min. Removing whole seasons in Gaia G and the largest ZTF g and r series spans 187.2514–187.2517. This is a sensitivity range. |
| Projected separation | About 601,000 km for illustrative speeds of 100 and 236 km/s. Roughly 1.6 times the Earth–Moon distance. |
| Rotation alone | At 3.12 h the emitting point needs a spin radius of at least 0.61 solar radii to reach 236 km/s. A spot on a compact white dwarf cannot do this. Extended gas could. |

An illuminated star can show a smaller velocity than its center of mass, because most photons come from the side closer to the other star. This is the [center-of-light problem studied in NN Ser](https://arxiv.org/abs/0909.4307). At a primary speed of 100 km/s, the two projected masses M sin³ i would be 0.36 and 0.15 Suns if the emission traced the center. If it traces 85% of the true speed, they become **0.53 and 0.19**. At 70% they become 0.87 and 0.26. These are scenarios, not measurements of either mass.

**The deciding observation** is a run of 3–5 minute spectra spanning at least 6.25 hours, with simultaneous photometry. Sample the rising and falling light around phases 0.25 and 0.75, then again exactly one brightness cycle later. A single orbit per cycle predicts the **same** velocity at matching phases. An orbit lasting two cycles predicts a **reversal about the mean**. The measurements must track the same component. Panel E gives predictions from the other three nights, including uncertainty. If Hα fades, try cool-star absorption. Repeat on another night to test for moving gas. [Reproduction and error model](REPRODUCE.md) · [Adversarial checks](JOURNAL.md)

## External Handoff

- The maintainer could share this with [Steven Parsons in the Sheffield astronomy group](https://sheffield.ac.uk/mps/people/all-academic-staff/steven-parsons) for a center-of-light assessment.
- Include VSX 1540452, Gaia 3101596034218137728 and all eleven line profiles with their timestamps.
- Credit MGAB/VSX and the earlier Sloan classifications and velocities. Flag the western BY Dra star.
- Ask for full-phase Hα and infrared absorption velocities to distinguish 3.12 from 6.24 hours.
- No contact or submission has been made.
