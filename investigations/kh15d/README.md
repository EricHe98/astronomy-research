# KH 15D · Two peaks in the light of a hidden binary

A tilted ring of dust hides two young stars for part of each 48-day orbit. During two deep eclipses a search for stellar absorption lines found **two strong matches at different velocities**. They were separated by **77 ± 4 km/s** at the VLT in 2001 and **105 ± 10 km/s** at Keck in 2004. On a third night only one peak is secure.

**Established** double peaks in the spectral cross-correlation on two nights. **Probable** distinct sets of stellar lines. **Inconclusive** light paths and orbit. For direct starlight the two separations favor Silvia & Agol over Poon. The single strong March 10 peak favors Poon over Silvia & Agol under the tested profile assumptions. A star and its reflection can mimic two stars.

**Why it matters.** The stars move fastest near closest approach. If both peaks trace the stars directly, they could weigh the binary at an age when stars are still contracting. On the 2021 orbit, December alone would imply **0.39 solar masses** for the pair and March 12 would imply **3.67**. Those cannot both be right. New spectra when the stars are exposed could separate a mistaken orbit from light redirected by the ring.

[Herbst et al. (2008)](https://arxiv.org/abs/0803.1782) reported split profiles and discussed reflections. Our wider velocity search reaches beyond their −20 to +60 km/s display, measures the 77 and 105 km/s splits across other lines, compares orbital predictions at the actual exposures and adds 2014 and 2020 Keck velocity estimates for B. **Priority unresolved.** See the [journal](JOURNAL.md) for the failed initial search and remaining gaps.

![Two peaks separated by a deep trough at the VLT and on March 12 at Keck, a weaker shoulder on March 10, the lithium region, and predicted splits for three orbits and a dust model.](kh15d.png)

*Higher curves in the top row mean a better match to stellar lines at that velocity. The gray dashed line is the best single Gaussian. Orange dotted lines mark the Poon direct-light predictions. In the middle row, gray is the measured lithium region and navy a smoothed guide. The bottom panel compares the same nights, with an open circle for the conditional fit to the weak shoulder. The sketch illustrates light paths, without modeling opacity.*

## Measurements

Velocities are in km/s, positive away from us. The blue and red labels describe wavelength order only. The ± values include a wavelength jackknife and a profile sensitivity allowance. They are **uncertainty scales**, without a calibrated confidence level.

| Night (UTC) · telescope | Mean JD − 2450000 | Integrations | Bluer peak | Redder peak | Separation | Trough score / control 99th percentile |
|---|---:|---:|---:|---:|---:|---:|
| 2001 Dec 14 · VLT/UVES | 2257.80508 | 2 × 3600 s | −16.1 ± 3.1 | +61.1 ± 3.4 | **77.1 ± 4.4** | 15.36 / 2.62 |
| 2004 Mar 10 · Keck/HIRES | 3074.83092 | 8 × 1800 s | (+6.5 ± 3.2) | (+46.1 ± 3.9) | (39.6 ± 5.0) | 1.79 / 3.34 |
| 2004 Mar 12 · Keck/HIRES | 3076.82742 | 7 × 1800 s | −29.2 ± 5.0 | +75.3 ± 5.1 | **104.5 ± 9.8** | 8.30 / 3.01 |

The March 10 errors assume two components exist. We exclude that night from the two-separation fit. The difference between the two resolved separations is only about 2.6 combined uncertainty scales. Two observations years apart cannot measure an acceleration curve.

### What was known

| Earlier work | Prior measurement or interpretation | This test |
|---|---|---|
| [Hamilton et al. 2003](https://arxiv.org/abs/astro-ph/0305477), [Johnson et al. 2004](https://arxiv.org/abs/astro-ph/0403099) | +9.0 and +12.3 km/s outside mid-eclipse, then a single-lined orbit | +10 and +12 on a 2 km/s grid. The December egress date differs by a day in the archive. |
| [Herbst et al. 2008, Fig. 3 and supplement](https://arxiv.org/abs/0803.1782) | Doubling in the 6440–6450 Å interval, including a weak mid-eclipse spectrum | Removing the **entire** containing block leaves 76.6 and 104.6 km/s. The March 10 shoulder remains weak. |
| [Hamilton et al. 2012, Table 2](https://arxiv.org/abs/1204.1334) | Relative fluxes 3.6%, 4.0%, 5.0%. Tabulated model velocities differ by 87.1, 33.8, 62.2 km/s | Our numbers come from absorption lines. The earlier velocities were plotting inputs for Hα. We separately propagate the published orbital elements below. |
| [Capelo et al. 2012](https://arxiv.org/abs/1208.5497) | Star B at +39.9 km/s in March 2012 | Same spectrum +37.5 ± 3.0. Separate 2014 and 2020 Keck nights give +32.0 ± 3.0 and +35.5 ± 3.6, favoring B over direct A. |
| [Hamilton et al. 2026, AJ](https://doi.org/10.3847/1538-3881/ae9874) | Photometric period 48.365 ± 0.005 d. Transmission of B could explain the earlier velocity reversal. The orbit still lacks secure double-lined coverage at closest approach. | A single reversal cannot identify the light path. Even four peak positions admit direct and scattered solutions. |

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
| [Winn et al. 2006, Fig. 11 reconstruction](https://arxiv.org/abs/astro-ph/0602352) · 48.381 | 118.5 | 37.7 | 69.7 | 56.72 | 61.64 |
| [Silvia & Agol 2008, Table 1](https://arxiv.org/abs/0803.4275) · 48.359 | 85.9 | 67.0 | 103.8 | 2.06 | 1.98 |
| [Poon et al. 2021, Table 2](https://arxiv.org/abs/2009.14204) · 48.3777 | 115.9 | 39.9 | 74.3 | 48.35 | 51.80 |
| Poon + both stars reflected at 30°, 5 AU (kinematic example) | 79.3 | 69.1 | 96.1 | 0.75 | 1.21 |

Scores sum squared residuals divided by the squared uncertainty scales, adding 3 km/s per line in quadrature (twice that variance per separation). The columns reuse the data. At 7 km/s extra the three direct separation scores become 20.86, 0.65 and 17.49. **Bright-state data pull the other way.** Twelve A velocities and three later B estimates give costs 4.4, 14.5 and 5.2 respectively. Some A data informed the published fits.

**Which Winn epoch?** Table 3 prints JD 2452351.90. That gives 50.0, 81.0 and 120.1 km/s and a poor fit to the bright A sample. The published Fig. 11 curve is compatible with an epoch near 2452354.44, which restores the ordering in Hamilton et al. (2012). We use this reconstruction for comparison, with the same edge-on approximation as the other models. It is not an author correction. Poon’s Table A1 alternatives span 100–117 and 74–88 km/s on the resolved nights.

**A reflection needs no tuning to fit the separations.** In Herbst’s axial limit a direct line and its reflection have opposite velocities relative to the binary center. Here are the two-separation scores at the same 3 km/s floor.

| Orbit | Both direct | A + reflection | B + reflection |
|---|---:|---:|---:|
| Winn, reconstructed | 56.72 | 80.33 | 40.06 |
| Silvia & Agol | 2.06 | 8.03 | **0.92** |
| Poon | 48.35 | 70.11 | 33.35 |

**Keeping the absolute velocities changes the comparison.** On the four peak positions the Silvia & Agol direct pair scores 1.98 and B plus its stationary reflection scores 4.17. The two-parameter moving-dust example scores 0.99. None of these scores identifies the light path.

There is a check that does not need a calendar. If the blue lines come directly from B and the red ones from A, the lighter star should move faster around their common center. With systemic velocity +18.6 km/s, the two nights separately give apparent mass ratios B/A of **1.22 and 1.18**. An exact stationary reflection would instead give equal speeds on opposite sides of the center. The uncertainty in that center and the line shapes leaves both interpretations viable. In December the red peak is also about 10 km/s broader than the blue one. An exact, unchanged copy would struggle with this, but scattering off moving material could broaden it.

## Methods and error budget

1. Subtract a local continuum, remove emission, telluric and strong non-photospheric regions, and correlate with a cool-star template over Doppler shifts of −250 to +250 km/s. UVES uses a 4500 K PHOENIX model. Keck uses HD 36003 observed on each night with an independent wavelength reconstruction. Lithium is masked in the final fits. [Reproduction and data dictionary](REPRODUCE.md).
2. Combine 24 wavelength blocks per night, with repeat exposures sharing blocks. Fit positive Gaussian peaks and a constant baseline. For detection, find the deepest trough with a peak at least 20 km/s away on **each** side inside ±120 km/s. Score the weaker peak's height above the higher of the trough and the baseline. Apply the same search to single-star controls with real block residuals. Neither strong score was reached in 8,192 draws at any of three broadenings. This is a conditional simulation floor. The UVES discovery and choices of nights were retrospective.
3. Jackknife whole blocks. Add in quadrature the largest change across templates, exposure halves, wavelength halves and peak grid versus fit, with minimum allowances of 3 km/s per peak and 4 per split. The last night is most sensitive to shape, with a grid separation of 114 versus the Gaussian 104.5. The Keck wavelength solution scatters by 1.0–1.1 km/s. A shared zero point cancels in a separation.
4. Solve Kepler's equation at each time. For direct light the separation is `(2πGM/P)^(1/3) × sin i × |cos(ν+ω) + e cos ω| / √(1−e²)` for total mass M, true anomaly ν and periastron angle ω. Thus at fixed geometry the inferred mass scales as the cube of the observed split. The [journal](JOURNAL.md) gives the orbital elements, sensitivity to changing them and the scattering calculation.

## What could overturn this?

* **A false second spectrum.** December’s red peak is 2.3 times as broad as the bright reference (Gaussian σ 25.0 vs 10.9 km/s). Lithium does not confirm the split. March 12’s blue peak at −29.2 km/s lies ~1.5 km/s from Earth's rest frame and the first exposure began in nautical twilight. The last three dark exposures still resolve it near −32 km/s. Both pairs recur in disjoint wavelength halves. The Keck peaks share a slit position even when the displaced extractions use only sky from the opposite side.
* **Changing visibility.** All four March 10 reductions peak at +4 km/s. With a red peak one quarter as high as blue, 8 km/s of added Gaussian smoothing and no velocity shifts, 4,773/8,192 Poon injections reproduce both the weak trough and a dominant peak in 0–8 km/s. Silvia & Agol gives 0, reflected Poon 1, printed Winn 0 and reconstructed Winn 5,619. With equal heights Poon gives 490 trough matches and 117 joint matches, Silvia & Agol zero. Different widths or extinction could change this retrospective check. March 10 stays outside the two-separation fit.
* **Moving dust.** The tuned model is only a kinematic counterexample. For illustrative 150° backscattering, matching 3.6–5% of A requires intercepting 13–18% of the sky as seen from the stars. A 40° sector extending ±0.05 radians from the plane supplies only 0.15% of A’s light. Spreading it out also broadens the lines. Polarized spectra could test the light paths.

### A practical test for observers

The direct-light orbits predict **opposite changes** over five nights. At Maunakea the target is above 70° and the Sun below −41° throughout both illustrative 90-minute windows. These are predictions of line separation in km/s, assuming both stars are directly visible.

| UTC window in 2027 | Poon | Winn reconstruction | Silvia & Agol |
|---|---:|---:|---:|
| Feb 7, 07:15–08:45 | 35.5 (34.2–36.8) | 27.3 (9.6–52.2) | 112.1 (108.4–113.7) |
| Feb 12, 07:15–08:45 | 123.1 (122.8–123.2) | 114.1 (74.8–125.6) | 30.8 (22.7–39.5) |

Parentheses span the sampled time and parameter grid, conditional on the stated masses. They are neither probability intervals nor a guarantee of visibility through the ring. Cover both flanks, roughly Feb 5–16. A repeatable pair in bright, weakly polarized light could anchor the orbit. If the split instead follows the polarized light, the velocities require a scattering model.

## External Handoff

1. Catrina Hamilton and the KH 15D monitoring team could align the spectra with the current occultation geometry.
2. William Herbst and the Wesleyan group could check the old slit spectra against their reflected-light interpretation.
3. Joshua Winn and collaborators could compare the published orbital elements with the historical velocity predictions.
4. Michael Poon, J. J. Zanazzi and Wei Zhu could test both light paths against the evolving disk model.
5. For observers, the key data are high-resolution spectra at several phases with simultaneous photometry and spectropolarimetry.
