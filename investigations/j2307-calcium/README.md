# J2307−0002 · Established recurring emission across 12 years, probable calcium

A white dwarf about 1,100 light-years away shows the same three broad streaks of light in **2010, 2021 and 2022**. The emission is established and the pattern probably comes from calcium. A ring of fast-moving gas could produce it, but a model with three components per line fits just as well. **Rotation is suggestive.**

**What changed.** [Andrew Swan and colleagues](https://arxiv.org/abs/2609.04314) spotted possible gas in one DESI spectrum. An independent search of Sloan spectra picked out the same star. A third observation was hiding in the older Sloan archive, almost eleven years before DESI. Anyone monitoring this star can now compare new spectra with a baseline going back to 2010. The gaps leave open whether one disk survived that long or gas appeared repeatedly.

**The star already had a complicated history.** Kleinman et al. flagged a possible magnetic, metal-bearing atmosphere. Kepler et al. classified the 2010 spectrum as helium-rich with hydrogen, and Swan et al. explicitly marked metals and emission. Sloan’s automated classifier called two spectra cataclysmic variables. These conflicting labels give us good reasons to test both magnetic structure and mass transfer.

**What could fool us.** Hydrogen can shine at almost the same three wavelengths. Look at the shaded row in the figure. The hydrogen explanation also predicts a fourth stripe where the observations show little light above the baseline. The harder question is where the gas came from. A disrupted rocky body is plausible. We have no secure measurement of rock falling onto the star, and a faint companion could also supply gas. The short 2024 spectrum is consistent with the earlier strengths.

![An inclined ring explains red and blue shifts. Six measurements show three clear detections. Twelve panels compare observed spectra with ring, single-peak, three-component and hydrogen models.](calcium.png)

*Read down a column to compare lines on one night. Read across to compare telescopes and years. The 2010 profile is particularly noisy. The purple and green fits often overlap. The gap in the DESI hydrogen profile has no usable pixel in that bin.* [Figure data and all tests](evidence.json) · [Replay](REPRODUCE.md) · [Search record](JOURNAL.md)

## Prior work and physical scale

WD J230752.92−000207.45 · Gaia DR3/DR4 `2651256614304360576` · SDSS `70865248` · DESI `39627790546378313`. Position 346.970576°, −0.035397° near epoch 2016.

| Earlier work | Prior measurement or interpretation | This analysis |
|---|---|---|
| [SDSS DR1](https://ui.adsabs.harvard.edu/abs/2004ApJ...607..426K/abstract), [DR7](https://ui.adsabs.harvard.edu/abs/2013ApJS..204....5K/abstract), [LAMOST](https://ui.adsabs.harvard.edu/abs/2019RAA....19...88K/abstract) | Known white dwarf, also GALEX J230752.9−000206 | Weak constraints in 2000 and 2015. The 2010 BOSS spectrum clearly shows broad emission. |
| [Kleinman et al. 2013](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJS/204/5) | DR7 `0381-51811-0425`, DABZH: (uncertain), also associated in SIMBAD | The 2000 red spectrum is weak. Check blue calcium absorption separately below. |
| [Kepler et al. 2019](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/MNRAS/486/2169) | DBA on BOSS `4209-55478-0518` | The same 2010 spectrum contains the red triplet. |
| Sloan automated subclasses | CV in 2010 and 2024, WDcooler in 2022 | Checked in extension 2 of the three FITS files. A template match cannot establish a donor. |
| [Gentile Fusillo et al. 2021](https://arxiv.org/abs/2106.07669) | White dwarf score 0.99884, parallax 3.08 ± 0.30 mas. Pure-H fit 20,155 K, 0.91 M☉ | Gaia DR4 gives 2.938 ± 0.187 mas. Helium absorption favors the mixed-atmosphere analysis below. |
| [Swan et al., Fig. 35](https://arxiv.org/abs/2609.04314) and [catalogue](https://zenodo.org/records/23453342) | DABZE, tentative triplet, one 964 s exposure, about 15,300 K | Re-extraction gives 28.5 ± 7.7 Å total emission. Separate Sloan nights give 36.6 ± 10.2 and 30.0 ± 7.6 Å. |
| [Manser et al. 2020](https://arxiv.org/abs/2002.01936), [Gentile Fusillo et al., Table 3](https://arxiv.org/abs/2010.13807) | Sloan triplet search. Reported strengths reach 74.22 Å for [J1228+1040](https://arxiv.org/abs/1511.02230), monitored over 12 years | Here the three strong spectra give roughly half that maximum. Too few nights to infer precession. |

| Quantity | Estimate | Qualification |
|---|---|---|
| Distance | 340 pc, about 1,110 light-years (1,044–1,186) | Inverting the DR4 parallax at ±1 catalogue error. Subtracting its tentative −0.044 mas bias gives 335 pc. Swan et al. give 345 ± 19 pc. |
| Brightness | G 19.23, BP−RP −0.12, absolute G 11.57 | Before extinction correction. Swan et al. give E(B−V) 0.041. |
| Temperature, gravity and mass | 15,264 ± 235 K, log g 8.08 ± 0.09 (cgs), 0.632 M☉ | Adopted He+H fit from Swan et al. The older hydrogen-only fit illustrates atmosphere dependence. |
| Projected speed at outer / inner edge | 2010 · 295 / 693, 2021 · 404 / 555, 2022 · 383 / 707 km/s | Ring-model medians. For DESI the central 68% ranges are 348–448 and 504–609 km/s. |
| DESI orbital scales, outer / inner | 0.74 / 0.39 solar radii, 134 / 52 minutes | Edge-on example. Across the three epochs the median outer scale ranges from 0.74 to 1.39 solar radii. No measured period. |

These radii follow from gravity, $r=GM\sin^2 i/v_{\rm los}^2$ and $P=2\pi GM\sin^3 i/v_{\rm los}^3$. Multiply the edge-on numbers by sin² i and sin³ i respectively, and by mass relative to 0.632 M☉. Changing to 0.91 M☉ increases both scales by 44%. The fitted edges describe where the **light** comes from. Their changes need not trace moving material.

## Methods and errors

**Selection.** Match the Gaia EDR3 white dwarf catalogue to [SDSS-V DR20](https://www.sdss.org/dr20/) by source ID. Require white dwarf score ≥0.75, hydrogen-fit temperature 10,000–35,000 K, catalogue signal-to-noise ≥8 and good trace coverage. Score anonymous spectra for emission at three fixed wavelength spacings. Of 16,754 search stars, 16,666 had usable red spectra and 17 triggered. J2307 ranked sixth. The code recovered 5/5 historical benchmark systems but only 3/6 in DR20. Zero of 198 usable comparisons triggered. Displaced searches produced up to 14 alerts, so **17 is neither a disk count nor a rate**. [Calibration, misses and selection effects](JOURNAL.md) are part of the result.

**Independent test.** The 2022 and 2024 visits both contributed to discovery. Count them once. For the measurements below we used the original BOSS nightly spectra. The [wavelength comparison](JOURNAL.md) explains why the processed 2024 visit initially looked faint. DESI used a different telescope at Kitt Peak. Its published interpretation was known before re-extraction. Earlier Sloan spectra used different photons at Apache Point. The tests below are retrospective. No score is a survey-wide false-alarm probability.

| Spectrum | Exposure (s) | Fixed score | Total emission (Å) | Pa14 emission (Å) | Ca K absorption (Å) |
|---|---:|---:|---:|---:|---:|
| Sloan 2000 | 3,600 | 1.68 | 14.1 ± 14.3 | −10.1 ± 5.5 | 0.76 ± 0.47 |
| **BOSS 2010** | 5,405 | 8.15 | 36.6 ± 10.2 | 3.7 ± 3.1 | 0.23 ± 0.32 |
| LAMOST 2015 | 5,400 | 2.62 | 19.8 ± 11.4 | −1.1 ± 4.7 | 1.04 ± 0.88 |
| **DESI 2021** | 964 | 6.10 | 28.5 ± 7.7 | −2.2 ± 2.5 | 0.53 ± 0.34 |
| **SDSS-V 2022** | 3,600 | 7.44 | 30.0 ± 7.6 | 3.0 ± 2.9 | 0.68 ± 0.44 |
| SDSS-V 2024 | 900 | 3.57 | 31.5 ± 13.6 | 0.9 ± 4.7 | −0.28 ± 0.69 |

**Does calcium also stain the star?** In the last column only, positive means absorption. We integrated an 8 Å window at 3934.777 Å in vacuum, with independent blue sidebands. No single epoch reaches 2σ. The conservative 3σ upper bounds in 2010, 2021, 2022 and 2024 are 1.19, 1.56, 1.99 and 2.06 Å. Two 2010 pixels carry mask bits. Neither these data nor the red emission alone establish current accretion. A narrow interstellar line could also contribute.

Equivalent width gives the width of baseline starlight containing the same extra energy as the line. For the red lines positive means emission. Sum the native pixels within ±730 km/s of 8500.36, 8544.44 and 8664.52 Å in vacuum. Use actual pixel widths, including DESI's 0.8 Å sampling. Fit a quadratic baseline in sidebands, masking known lines and atmospheric bands. No clipping within the lines. Propagate the shared baseline covariance, a 2% offset per line and the larger of formal noise and residual scatter on single pixels and 6–20 Å scales. For total widths add the largest continuum-refit change in quadrature. Use displaced-window scatter as an extra noise floor. The total widths are less precise than a test that knows where to look.

The score tests zero emission, where the continuum derivative is −1/C. Widths and nonzero profile fits use −F/C² with a smoothed flux estimate. The score measures excess light in a fixed, positive two-peak template at ±450 km/s, width 155 km/s, selected by the Sloan coadd. Divide the weighted excess by its propagated noise and the displaced-window floor. The three strong nights still score at least 6.2, 5.5 and 6.3 under alternative baselines. A simpler test averages the two shoulders (220–550 km/s) and subtracts the centre (within 120 km/s). The differences are **6 ± 7, 13 ± 8 and 22 ± 7 percentage points**. Broad emission is much clearer than a split in any single line.

**Can we tell that the gas rotates?** Each entry is χ² of the rival minus χ² of the ring, summed over the listed epochs. Positive values favor a ring. We fit each night separately on the same pixels for every family, with a free nonnegative line strength. The numbers describe the best sampled fits. They do not account for unequal model flexibility or for searching many shapes.

| Retrospective subset | Single peak | Narrow pair | Three components | Hydrogen | No emission |
|---|---:|---:|---:|---:|---:|
| Strong · 2010, 2021, 2022 | 61.04 | 48.27 | **−0.29** | 63.89 | 181.49 |
| Strong outside selection · 2010, 2021 | 38.54 | 36.81 | **3.14** | 34.61 | 122.05 |
| Weak · 2000, 2015, 2024 | −0.98 | −3.13 | **−2.34** | 11.54 | 21.99 |

The first two rows overlap. Only the second excludes the Sloan selection nights among the strong spectra. The symmetric three-component model mimics splitting or structured gas. It is no substitute for a magnetic atmosphere calculation. On the strong nights a second numerical run gives −0.24 instead of −0.29. Neither separates the shapes.

The hydrogen model predicts a fourth line near 8601 Å with a ±2 Å allowance for underlying absorption or emission. Dropping that window cuts the hydrogen gap from 63.89 to 2.08 on the strong nights, and from 34.61 to 0.41 on the two strong non-selection nights. Hα and helium 5877 Å show net absorption on all three. [Numerical details](REPRODUCE.md)

**Could a gap in the detector hide the fourth stripe?** We also measured the three neighboring hydrogen lines without fitting any ring. Use only speeds recorded in all three lines, discarding 13% of the DESI velocity range from **each**. The middle line (Pa14) is weaker than the average of its neighbors by **8.6 ± 2.6 Å in 2010, 8.2 ± 2.1 Å in 2021 and 6.1 ± 2.9 Å in 2022**. So the gap alone cannot explain the missing light. This is evidence against a smooth hydrogen series, conditional on the atmosphere. An unusual pattern of absorption or different line opacities could mimic the deficit. [Replay from native pixels](REPRODUCE.md)

## What would overturn the interpretation?

1. **Established · recurring broad emission. Probable · calcium identification.** A common sky residual or a misplaced fibre would undermine the identification. Blank sky peaks at 2.56 in 43 usable BOSS fibres and 1.68 in 18 DESI fibres. Some other objects score much higher than J2307 in a single line. None of 444 BOSS or 427 DESI comparisons reaches the target's weakest member on the same detector. The [journal](JOURNAL.md) includes the failed contrast-only control.
2. **Suggestive · gas orbiting the white dwarf.** A fourth hydrogen peak, coherent stellar velocity shifts or a magnetic splitting pattern would change this reading. The nearest other Gaia source is 28.5″ away, the nearest separate Legacy Surveys source 7.4″. RUWE 0.98 and zero multiple-peak fraction help, but cannot exclude an unresolved companion. Nearby light complicates WISE. We do not use an infrared excess as confirmation.
3. **Inconclusive · origin, accretion and fading.** The 2022–24 difference is 1.5 ± 15.6 Å. The two nights are consistent with unchanged emission. No composition, settling time, accretion rate or disruption date follows from these emission lines. A high-resolution sequence covering calcium, hydrogen and photospheric metals would test orbital motion, magnetic structure and pollution. The main reason to revisit this star is the long comparison baseline already available.

## External Handoff

- The [Warwick White Dwarf Group](https://warwick.ac.uk/fac/sci/physics/research/astro/research/white-dwarfs/) is a suitable specialist audience.
- Credit Andrew Swan and the DESI white dwarf team for the original tentative identification.
- Provide Gaia `2651256614304360576`, the six observing identifiers and [numerical evidence](evidence.json).
- Ask whether repeated velocity-resolved spectra can distinguish a metal disk from stellar or magnetic emission.
- This is a research lead for the maintainer. No outreach or submission has been made.
