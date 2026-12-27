# KH 15D · Two Doppler shifts in the light of a hidden binary

A tilted ring of dust hides two young stars for part of each 48-day orbit. During two deep eclipses, the faint light that reached Earth carried **two copies of the pattern of dark lines in a stellar spectrum**. The copies were separated by **77 ± 4 km/s** at the VLT in 2001 and **105 ± 10 km/s** at Keck in 2004. A third night is inconclusive.

**Established** for the two resolved profiles. **Inconclusive** for whose light we see. If it comes straight from both stars, the 2008 orbit of Silvia & Agol comes close to both measurements. The 2021 orbit of Poon et al. predicts the wider split on the wrong night. But moving dust can act as a mirror, giving the light a different Doppler shift. With reflection, the 2021 orbit can also work.

**Why it matters.** These spectra sample the fast part of the orbit, where good direct velocities could weigh the stars and test how young stars contract. On the 2021 orbit, interpreting the two splits literally would give the same binary total masses of **0.39 and 3.67 Suns**. At least one assumption fails. An observer can distinguish the proposed orbits with a new velocity sequence while the stars are more exposed.

[Herbst et al. (2008)](https://arxiv.org/abs/0803.1782) already showed split profiles and discussed reflection from both stars. This archival note measures the separation across many other lines, tests published predictions at the actual observing times and quantifies a way the two explanations can mimic each other. **Priority unresolved.** The [journal](JOURNAL.md) records the literature gaps and the failed original search.

![Two peaks separated by a deep trough at the VLT and on March 12 at Keck, a weaker shoulder on March 10, the lithium region, and predicted splits for three orbits and a dust model.](kh15d.png)

*Higher curves in the top row mean a better match to stellar lines at that velocity. The gray dashed line is the best single Gaussian. Orange dotted lines mark the Poon direct-light predictions. In the middle row, gray is the measured lithium region and navy a smoothed guide. The bottom panel compares the same nights, with an open circle for the conditional fit to the weak shoulder. The sketch illustrates light paths, without modeling opacity.*

## Measurements

Velocities are in km/s, positive away from us. The blue and red labels describe wavelength order only. The ± values include a wavelength jackknife and a profile sensitivity allowance. They are **uncertainty scales**, without a calibrated confidence level.

| Night (UTC) · telescope | Mean JD − 2450000 | Integrations | Bluer peak | Redder peak | Separation | Trough score / control 99th percentile |
|---|---:|---:|---:|---:|---:|---:|
| 2001 Dec 14 · VLT/UVES | 2257.80508 | 2 × 3600 s | −16.1 ± 3.1 | +61.1 ± 3.4 | **77.1 ± 4.4** | 15.36 / 2.62 |
| 2004 Mar 10 · Keck/HIRES | 3074.83092 | 8 × 1800 s | (+6.5 ± 3.2) | (+46.1 ± 3.9) | (39.6 ± 5.0) | 1.79 / 3.34 |
| 2004 Mar 12 · Keck/HIRES | 3076.82742 | 7 × 1800 s | −29.2 ± 5.0 | +75.3 ± 5.1 | **104.5 ± 9.8** | 8.30 / 3.01 |

The March 10 errors assume two components exist. We exclude that night from the orbital comparison. The difference between the two resolved separations is only about 2.6 combined uncertainty scales. Two observations years apart cannot measure an acceleration curve.

### What was known

| Earlier work | Prior measurement or interpretation | This test |
|---|---|---|
| [Hamilton et al. 2003](https://arxiv.org/abs/astro-ph/0305477), [Johnson et al. 2004](https://arxiv.org/abs/astro-ph/0403099) | +9.0 and +12.3 km/s outside mid-eclipse, then a single-lined orbit | +10 and +12 on a 2 km/s grid. The December egress date differs by a day in the archive. |
| [Herbst et al. 2008, Fig. 3 and supplement](https://arxiv.org/abs/0803.1782) | Doubling in the 6440–6450 Å interval, including a weak mid-eclipse spectrum | Removing the **entire** containing block leaves 76.6 and 104.6 km/s. The March 10 shoulder remains weak. |
| [Hamilton et al. 2012, Table 2](https://arxiv.org/abs/1204.1334) | Relative fluxes 3.6%, 4.0%, 5.0%. Tabulated model velocities differ by 87.1, 33.8, 62.2 km/s | Our numbers come from absorption lines. The earlier velocities were plotting inputs for Hα. We separately propagate the published orbital elements below. |
| [Capelo et al. 2012](https://arxiv.org/abs/1208.5497) | Star B at +39.9 km/s in March 2012 | Same spectrum +37.5 ± 3.0. Separate 2014 and 2020 Keck nights give +32.0 ± 3.0 and +35.5 ± 3.6, favoring B over direct A. |
| [Hamilton et al. 2026](https://arxiv.org/abs/2608.10142) | Photometric period 48.365 ± 0.005 d. Transmission of B could explain the earlier velocity reversal. The orbit still lacks secure double-lined coverage at closest approach. | A single reversal cannot identify the light path. Even four peak positions admit direct and scattered solutions. |

### Physical scale

| Quantity | Value and provenance |
|---|---|
| System | KH 15D = V582 Mon, NGC 2264, about 780 pc (2,540 light-years) and 2 million years old [in the 2026 study](https://arxiv.org/abs/2608.10142) |
| A and B | [Aronow et al. 2018, Table 5](https://arxiv.org/abs/1711.11434) give color temperatures 3970 / 4140 K, radii 1.41 / 1.52 solar and track masses 0.715 / 0.74 solar, adopting 800 pc. These depend on stellar models. |
| Common comparison | 0.60 + 0.72 solar masses, systemic velocity +18.6 km/s, nearly edge-on. Relative semimajor axis 0.285 AU and closest separation 0.120 AU for Poon's elements. |

### Which orbit predicts the spectra?

Predictions average the exposure midpoints in each stack. We use the same masses and line of sight for each orbit. The last two columns score the **two strong nights only**. Smaller means closer. A retrospective dust example appears beside the fixed direct-light predictions.

| Model · period in days | Dec 14 | Mar 10 | Mar 12 | Two separations | Four peak positions |
|---|---:|---:|---:|---:|---:|
| [Winn et al. 2006, Table 3 model 3](https://arxiv.org/abs/astro-ph/0602352) · 48.381 | 50.0 | 81.0 | 120.1 | 21.98 | 22.64 |
| [Silvia & Agol 2008, Table 1](https://arxiv.org/abs/0803.4275) · 48.359 | 85.9 | 67.0 | 103.8 | 2.06 | 1.98 |
| [Poon et al. 2021, Table 2](https://arxiv.org/abs/2009.14204) · 48.3777 | 115.9 | 39.9 | 74.3 | 48.35 | 51.80 |
| Poon + both stars reflected at 30°, 5 AU | 79.3 | 69.1 | 96.1 | 0.75 | 1.21 |

For each score sum squared residuals divided by the squared uncertainty scales, adding another 3 km/s per component in quadrature for partial occultation or line shifts (twice that **variance** for a separation). The columns reuse the data. Their values cannot be added or interpreted as odds. At 7 km/s extra per component the first three separation scores become 7.55, 0.65 and 17.49. **The historical bright measurements pull the other way.** Twelve A velocities and three later B estimates give costs 48.6, 14.5 and 5.3 respectively. Some of those A data informed the published models. We do not declare a winning orbit.

## Methods and error budget

1. Subtract a local continuum, remove emission, telluric and strong non-photospheric regions, and correlate with a cool-star template over Doppler shifts of −250 to +250 km/s. UVES uses a 4500 K PHOENIX model. Keck uses HD 36003 observed on each night with an independent wavelength reconstruction. Lithium is masked in the final fits. [Reproduction and data dictionary](REPRODUCE.md).
2. Combine 24 wavelength blocks per night, with repeat exposures sharing blocks. Fit positive Gaussian peaks and a constant baseline. For detection, find the deepest trough with a peak at least 20 km/s away on **each** side inside ±120 km/s. Score the weaker peak's height above the higher of the trough and the baseline. Apply the same search to single-star controls with real block residuals. Neither strong score was reached in 8,192 draws at any of three broadenings. This is a conditional simulation floor. The UVES discovery and choices of nights were retrospective.
3. Jackknife whole blocks. Add in quadrature the largest change across templates, exposure halves, wavelength halves and peak grid versus fit, with minimum allowances of 3 km/s per peak and 4 per split. The last night is most sensitive to shape, with a grid separation of 114 versus the Gaussian 104.5. The Keck wavelength solution scatters by 1.0–1.1 km/s. A shared zero point cancels in a separation.
4. Solve Kepler's equation at each time. For direct light the separation is `(2πGM/P)^(1/3) × sin i × |cos(ν+ω) + e cos ω| / √(1−e²)` for total mass M, true anomaly ν and periastron angle ω. Thus at fixed geometry the inferred mass scales as the cube of the observed split. The [journal](JOURNAL.md) gives the orbital elements, sensitivity to changing them and the scattering calculation.

## What could overturn this?

* **A false second spectrum.** Each strong peak pair recurs in disjoint wavelength halves. Both Keck components peak at the same slit position. A spatially unresolved contaminant, line-dependent asymmetry or an unmodeled instrumental echo would require a new extraction. The lithium line alone fits a single broad feature at least as well as the predicted pair.
* **Changing visibility.** March 10 matters. Two equally strong, narrow profiles at the Silvia & Agol velocities would almost always split clearly. A secondary a quarter as high often hides. Any successful full model must explain changing line strengths as well as velocities.
* **Moving dust.** A far-side reflecting region can reproduce all four strong peak positions. Its angle and radius were chosen after seeing the spectra. There is no measurement of the dust radius here. Polarized spectra can test whether either component is stronger in reflected light.

**Deciding observation.** Obtain a velocity sequence across closest approach along with simultaneous brightness and polarization. For example, at JD 2461449.19 (2027 Feb 12, about 16:30 UTC), fixed direct-light predictions span **26–121 km/s**. The models place closest approach between Feb 7 and 12. Cover both flanks, roughly Feb 5–16, or repeat about 48 days later. These are illustrative dates with model spread, no guaranteed visibility or precision ephemeris. A repeatable pair in bright, weakly polarized light could anchor the orbit. If the split instead tracks polarized light through eclipse, the stellar velocities require a scattering model.

## External Handoff

1. Catrina Hamilton and the KH 15D monitoring team could align the spectra with the current occultation geometry.
2. William Herbst and the Wesleyan group could check the old slit spectra against their reflected-light interpretation.
3. Joshua Winn and collaborators could compare the published orbital elements with the historical velocity predictions.
4. Michael Poon, J. J. Zanazzi and Wei Zhu could test both light paths against the evolving disk model.
5. For observers, the key data are high-resolution spectra at several phases with simultaneous photometry and spectropolarimetry.
