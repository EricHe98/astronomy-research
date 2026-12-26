# MGAB-V1222 · A moving hydrogen line in a probable close binary

**The light repeats every 3 hours and 7 minutes. Does that mark one orbit or half of one?** On two nights, a bright hydrogen line moved from red to blue near maximum light. That is the moment when a star showing us its heated face should change from moving away to moving toward us. A star brightening twice per orbit because tides stretch it should be moving fastest along our line of sight then.

**The catch is that both good nights sampled the same half of a possible 6.24-hour orbit.** Only two noisy spectra sampled the other half. With those two and one unusually bright exposure removed, the longer orbit fits slightly better when we let the velocity peak anywhere. The timing argues strongly against the simplest tidal explanation. **We cannot rule out a 6.24-hour orbit.**

**What might be new?** [MGAB/VSX](https://www.aavso.org/vsx/index.php?view=detail.top&oid=1540452) already identified the brightness cycle and reflection effect. Sloan already classified a white dwarf plus a main-sequence star and published nightly velocities. We found no earlier report tracing the **narrow Hα line through the brightness maximum on two nights**. Priority for that specific measurement remains provisional.

![The heated-face hypothesis, resolved light curves, eleven Sloan spectra, velocities, predictions for consecutive cycles and the leverage of the first night.](binary.png)

- **Established** — A 187.25-minute brightness cycle and a moving narrow hydrogen line. The western variable accounts for little of the resolved signal.
- **Probable** — A close binary. A 3.12-hour orbit leads if the emitting gas moves with the companion.
- **Suggestive** — Companion heating and opposite motion of the white dwarf’s broad lines. A cool single-star fit falls short of the energy needed to explain the red wave. **Inconclusive** — Unique orbital period, masses, eclipses, mass transfer and whether gas follows a stellar surface. There is no evidence here for a sub-hour orbit or two white dwarfs.

## What was known

J065759.52−050454.3, Gaia DR3/DR4 `3101596034218137728`, SDSS ID `74637484`. At 104.49798°, −5.08175° the Sloan fiber center agrees within 0.2″. A second variable lies 5.9″ west. The [search record](JOURNAL.md) separates previous observations from line measurements.

| Source | Previous result | This test |
|---|---|---|
| [MGAB variable-star project](https://sites.google.com/view/mgab-astronomy/variable-stars) and [VSX via VizieR](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=B/vsx/vsx&-c=104.4979811%20-5.08175495&-c.rs=12) | MGAB-V1222, class R, 0.1300346 d (187.249824 min), r ≈ 17.5–17.7 | Independent fits to Gaia and the largest ZTF red series give 187.25154 and 187.25151 min. The difference from the catalogue is about 0.10 s per turn. It does not measure orbital decay. The VSX and [MGAB](https://sites.google.com/view/mgab-astronomy/mgab-v1201-v1250) reference epochs fall at phases 0.495 and 0.510, near maximum at 0.500. |
| [Chen et al. ZTF catalogue](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/ApJS/249/18/table2&-c=104.4979811%20-5.08175495&-c.rs=12) | Western star ZTF J065759.12−050454.9, BY Dra variable at 5.46744 days | Its red light varies weakly at the target period. Subtracting it leaves most of the wave. |
| [Gentile Fusillo et al.](https://arxiv.org/abs/2106.07669) | White dwarf candidate, probability 0.798. Single hydrogen-atmosphere solution near 10,160 K, 0.124 solar masses | Composite light and strong modulation make a single-star mass unsafe. No component temperature measured here. |
| [Gaia DR4](https://gea.esac.esa.int/archive/) | ECL score 0.832, no row in the dedicated eclipsing-binary table, G = 17.37, BP−RP = 0.13 | Smooth brightness wave in 76 G visits. A classification label alone does not demonstrate eclipses. |
| [SIMBAD bibliography](https://simbad.cfa.harvard.edu/simbad/sim-id?Ident=Gaia%20DR3%203101596034218137728) and [Vincent et al. 2024, A&A 682, A5](https://arxiv.org/abs/2308.05572) | Three SIMBAD references, no velocity listed. Gaia XP class DA, P(DA) = 0.99 | Exact Gaia ID match in [the classification table](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/A%2BA/682/A5). Hydrogen absorption is consistent with a DA component. |
| [2MASS 06575948−0504545](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=II/246/out&-c=104.4979811%20-5.08175495&-c.rs=2) | J = 16.27 ± 0.11, J−Kₛ = 0.67 ± 0.25, G−J ≈ 1.10 | A possible infrared excess. M<sub>J</sub> ≈ 8.48 is near [M4–M5](https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt) if the companion dominates J. All three bands have [confusion flags](https://www.ipac.caltech.edu/2mass/releases/allsky/doc/sec2_2a.html). This cannot establish a subtype. |
| [Sloan DR19 SnowWhite visits](https://data.sdss.org/sas/dr19/spectro/astra/0.6.0/summary/astraAllVisitSnowWhite-0.6.0.fits.gz) | DA_MS on **4/4** nights. Whole-spectrum velocities −472 ± 81, −301 ± 22, +566 ± 58, +540 ± 92 km/s in time order | In the two best sequences the narrow Hα peak goes from +165 to −163 and +33 to −188 km/s **within** each night. The two estimators disagree. |
| [Sloan DA binary catalogue](https://www.sdss.org/dr19/data_access/value-added-catalogs/?vac_id=10029) and [corresponding analysis](https://arxiv.org/abs/2509.02906) | No matching entry among 5,817 stars and 42,575 velocities. The same search recovers J0831 and all five of its velocities. | This selected DA sample can miss composite spectra. Absence there cannot establish priority. |
| [Parent velocity search](https://github.com/EricHe98/astronomy-research/pull/25) | One of four rapid alerts among 1,144 Sloan targets. A 34.57-minute fit failed the timing tests. | A longer clock fits the light from three surveys and predicts the direction of the narrow line's motion. |

## What the telescopes saw

We set the period and the time of faintest light from Gaia and four ZTF series [before opening the TESS images](https://github.com/EricHe98/astronomy-research/commit/296a680). In three usable TESS seasons the star field brightens at the predicted times. TESS blends the two stars. The two longest **resolved** red series were recovered separately from the ZTF bulk archive after the initial service timed out.

| Light test | Signed semi-amplitude at the fixed phase |
|---|---:|
| Gaia G, 76 visits | 68.9 ± 1.4 millimagnitudes |
| ZTF, largest blue / red / near-infrared i series | 39.9 ± 2.1 / 90.9 ± 1.5 / 104 ± 9 millimagnitudes |
| Western variable, largest ZTF red series | 8.9 ± 4.4 millimagnitudes |
| Target minus neighbor, 740 simultaneous red pairs | 81.3 ± 4.1 millimagnitudes |
| TESS, 17,199 readings across 63 days | 1.68 ± 0.06 electrons/s in the direction predicted. Sector estimates span 1.43–1.73. |

The uncertainties group measurements by day. Freeing the TESS phase puts minimum light **0.47 ± 0.98 minutes** after the prediction. The three sector amplitudes are consistent with a common value (χ² = 3.39 on 2 degrees of freedom, p = 0.18). For TESS, none of 32,768 random day-sign trials reached the measured amplitude. That is the experiment's resolution. It does not quantify the odds of a binary. The [full record](evidence.json) includes shorter light curves, rejected sector geometry and alternate periods.

**Would alternate peaks look different?** We fitted the 187-minute wave and its second harmonic together with alternating terms at the 6.24-hour frequency and its third harmonic. The second harmonic has fitted semi-amplitudes of 3.5 and 8.1 millimagnitudes in Gaia and ZTF r, and 0.052 electrons/s in TESS. Day-grouped tests gave p = 0.76 for Gaia, 0.42 for resolved ZTF red light and 0.86 for TESS. Approximate 95% upper scales for the 6.24-hour semi-amplitude are 3.4 and 8.5 millimagnitudes and 0.20 electrons/s respectively. Two identical peaks would pass this test. The timing and these retrospective tests use the same light curves.

### Spectroscopic methods and errors

We tested all eleven 15-minute Sloan integrations from four nights. At fixed phase φ measured from faintest light, gas on the illuminated face should have velocity γ + K sin(2πφ), with γ the mean offset. The primary should move with the opposite sign. For this fixed-phase test we averaged velocities over each exposure and approximated broadening at 250 km/s. The direct comparison below recalculates broadening for each orbit. For the emission line we fit the pixels directly, allowing the line strength to vary and integrating over width and velocity offset. We added 35 km/s of scatter per exposure. The seven clearest peaks appear in panel D. The fits include all eleven, including the weak first two nights.

| Challenge | Emission semi-amplitude in km/s, median and central 68% |
|---|---:|
| Hα, all nights | 237 (212–261), central 95% 188–285 |
| Only MJD 59275 / only 59293 | 239 (204–273) / 220 (165–275) |
| Omit bright exposure 326388 alone / also omit low-quality 326347 | 238 (208–269) / 238 (207–269) |
| Fit the measured sky spectrum too and enlarge pixel errors by 50% | 231 (204–259) |
| Hβ instead of Hα | 244 (214–275) |

**The bright exposure deserves scrutiny.** At phase 0.354 the Hα peak in 326388 is near +165 km/s, close to the predicted +174. Hβ on the blue detector also peaks near +165. The pipeline rejected two adjacent red-side pixels during combination and filled their fluxes by interpolation. We give those pixels zero weight. The remaining bright sample could reflect a flare or a reduction problem affecting a moving line. Its removal barely changes the speed but affects the period comparison below.

Across the other six strong profiles Hα still moves by over 200 km/s on each good night. The terrestrial [O I] 5577 Å reference changes by at most 3.5 km/s within a night. Only the observed ordering ranked first among 576 within-night orders. The runner-up trailed by just 0.61 log units. These are retrospective checks. Hβ shares the nights and calibration.

**The weaker measurement matters.** Emission filling the centers of absorption lines could create apparent opposite motion. We discarded Hα and masked the inner 650 km/s on either side of Hβ, Hγ and Hδ. Ten spectra passed the original quality cuts. Fitting the remaining wings with a 35 km/s floor plus a shared 25 km/s per night gives 98 ± 34 km/s opposite to the emission. Different masks give 76–124. Removing either strong night gives 128 ± 49 or 65 ± 44. This is too fragile for a precise mass ratio.

### What actually separates the periods?

The corresponding Sloan sequences on 59275 and 59293 are **138.02 brightness cycles apart** (326389 to 327571). An even count puts both on the same half of a possible double orbit. Only night 59273 samples the other half. The weak bumps near +145 and +195 km/s there are poor velocity measurements.

**What changed on review?** With equal odds for 3.12, 6.24 and 1.56 h, [the reviewed fit](https://github.com/EricHe98/astronomy-research/tree/516b041/investigations/j0657-reflection) gave 97.3% / 2.4% to the first two periods. Removing 59273 changed that to **42.5% / 49.6%**. After protecting line cores, correcting exposure smearing and padding the velocity grid, those pairs are **97.6% / 1.2%** and **73.9% / 8.5%**. The balance goes to 1.56 h. The Hα phase offset changed from +0.010 to −0.021 cycle, with 86% of the phase weight within ±0.05 in both fits. These are model weights under a uniform Galactic-disk prior of |γ| ≤ 200 km/s. They cannot identify an orbit on their own.

For the direct two-period comparison we allowed speeds up to 700 km/s, refitted exposure broadening at each speed and included a shared 25 km/s offset per night. **Positive log evidence differences favor 3.12 h**. A score of +4.37 means an evidence ratio of about 79 after averaging over the allowed parameters. The rows reuse the spectra.

| Hα test | Reference | Fit sky and raise pixel errors 50% | Also raise velocity scatter |
|---|---:|---:|---:|
| Free phase, all nights | +4.37 | +2.15 | +2.28 |
| Only the two strong nights | +2.05 | +0.73 | +1.02 |
| Omit 59273 | +2.02 | +0.72 | +1.01 |
| Omit 326388 | +3.12 | +1.50 | +1.29 |
| Omit **both** 59273 and 326388 | −0.43 | −0.26 | −0.19 |
| Equal prior odds of no line on 59273 | +2.59 | +1.04 | +1.26 |
| Heated face vs tidal double wave, phase tolerance ±0.05 orbit | +30.88 | +23.29 | +10.61 |

**Why the last row differs.** A tidally stretched star is brightest at quadrature, when its velocity is at an extreme. The observed line crosses the mean velocity instead. With phases locked and a single direction of motion, the 6.24 h model scores **39.92 log units below** the 3.12 h model (long minus short = −39.92). The direct comparison allowing **either** star to emit favors the short period by **+37.74**, or +20.25 without 326388. Including velocity offsets out to eight rather than four standard deviations reduced these margins. Extending to twelve gave the same reference scores. These tests constrain specific geometries. The arbitrary-phase 6.24 h sine is a kinematic fit with no physical link to maximum light. A stream or magnetic structure could break that link.

The free-phase speeds are **255 (226–284)** and **439 (398–479) km/s** for the short and long orbits. The latter implies a mass function of 2.28 Suns (95% range 1.20–3.77) **if** the line follows a stellar center. Its median strains an ordinary white dwarf interpretation. The tail, velocity prior and uncertain emission site prevent an exclusion. Equal starting odds give 98.8% weight to the short orbit, dropping to 47% with skeptical 1:89 odds. With sky projection and larger pixel errors those weights are 90% and 9%. Also increasing the velocity scatter gives 91% and 10%. See the [journal](JOURNAL.md) for the limits of those assumptions.

## Why the measurement is useful

| Physical quantity | Constraint |
|---|---|
| Distance and brightness | Parallax 2.767 ± 0.061 mas, about 1,180 light-years (1,153–1,205 by direct inversion), absolute G ≈ 9.58 before extinction. No parallax zero-point correction. |
| Brightness period | About 187.2515 min. Removing whole seasons in Gaia G and the largest ZTF g and r series spans 187.2514–187.2516. This is a sensitivity range. |
| Projected separation | About 602,000 km for illustrative speeds of 100 and 237 km/s. Roughly 1.6 times the Earth–Moon distance. |
| Mass function | P K³/(2πG) = 0.179 solar masses for the corrected 3.12 h locked fit (0.177 before review). This is a dynamical constraint only if Hα follows the companion's center. |
| Rotation alone | At 3.12 h the emitting point needs a spin radius of at least 0.61 solar radii to reach 237 km/s. A spot on a compact white dwarf cannot do this. Extended gas could. |

An illuminated star can show a smaller velocity than its center of mass, because most photons come from the side closer to the other star. This is the [center-of-light problem studied in NN Ser](https://arxiv.org/abs/0909.4307). At a primary speed of 100 km/s, the two projected masses M sin³ i would be 0.36 and 0.15 Suns if the emission traced the center. If it traces 85% of the true speed, they become **0.54 and 0.19**. At 70% they become 0.88 and 0.26. These are scenarios, not measurements of either mass.

**Can the white dwarf supply enough heat?** The 91 millimagnitude red semi-amplitude needs a peak-to-trough change equivalent to about 0.00024 solar luminosities in red light. At 10,160 K an ordinary 0.013-solar-radius white dwarf supplies only about 2% of that change in an optimistic thermal model. Even a 0.040-solar-radius version supplies only 19% and already accounts for roughly all the observed red light. The single-star mass of 0.124 Suns also falls below the nominal emission mass function. The bright absolute G magnitude includes both stars. Reddening near the Galactic plane (b = −0.86°) and composite light could conceal a hotter white dwarf, perhaps 15,000–25,000 K. A hotter model must fit both the total flux and its variation. Until a joint spectrum and energy-distribution fit does so, **heating remains suggestive**.

**The deciding observation** is a run of 3–5 minute spectra spanning at least 6.25 hours, with simultaneous photometry. Sample the rising and falling light around phases 0.25 and 0.75, then again exactly one brightness cycle later. A single orbit per cycle predicts the **same** velocity at matching phases. An orbit lasting two cycles predicts a **reversal about the mean**. The measurements must track the same component. Panel E gives predictions from the other three nights, including uncertainty. If Hα fades, try cool-star absorption. Repeat on another night to test for moving gas. [Reproduction and error model](REPRODUCE.md) · [Adversarial checks](JOURNAL.md)

## External Handoff

- The maintainer could share this with [Steven Parsons in the Sheffield astronomy group](https://sheffield.ac.uk/mps/people/all-academic-staff/steven-parsons) for a center-of-light assessment.
- Include VSX 1540452, Gaia 3101596034218137728 and all eleven line profiles with their timestamps.
- Credit MGAB/VSX and the earlier Sloan classifications and velocities. Flag the western BY Dra star.
- Request Hα and infrared absorption spectra across **two consecutive brightness maxima, 187 minutes apart**, including both flanks of each maximum.
- No contact or submission has been made.
