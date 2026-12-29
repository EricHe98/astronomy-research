# AE Aquarii · The 33-second pulse probably grows more in ultraviolet light

A white dwarf about 300 light-years away spins almost twice a minute. Two bright regions sweep past us as it turns. Sometimes the whole system brightens dramatically. **Does that extra light flash in time with the star?**

Only a little, and the answer depends on color. In two Hubble campaigns, **for each 100 extra units of ultraviolet light, the 33-second oscillation grew by about 2.4 units**. In a redder band measured at exactly the same times, the best estimate was just 0.08 units, consistent with no change. We measure the height of a rhythmic wave above its middle, not the fraction of gas reaching the star.

**Probable** color difference at 33 s. The gap is **2.31 ± 0.86 percentage points** on our working error scale. Its sign repeats in 1992 and 1993. The strongest objection is how few bright intervals Hubble caught. Give every pointing its own pulse baseline and the gap stays at 2.19 points, but the adjusted test narrowly misses 5%. Both colors came through the same instrument. TESS failed our original red-light test, and two other satellites could not settle this one.

**Why it matters.** The star's rapidly moving magnetic field can fling incoming gas away. A bright flare need not mean that much more gas reached its surface. The color measurement challenges a simple picture in which the same fraction of the flare flashes at every wavelength. A small change in the much bluer pulse on top of a mostly unpulsed flare fits. A change in viewing geometry or light lost at the telescope could imitate part of that pattern. How the poles are heated remains **Inconclusive**.

![The same flares in two colors, spin profiles in low and high light, the two pulse responses and their differences by year.](pulses.png)

*A shows a 1993 exposure with two sharp spikes. B folds the whole 1993 campaign on the known clock. In the brightest intervals the UV level was 2.40 times the lower-half level. Scaling the whole pulse by that factor overshoots both peaks. C uses all brightness levels. The open diamonds mark the redder response predicted by giving both colors the observed UV slope. D pairs the measurements before calculating errors. The final row is a stricter analysis of the same observations.*

## What was known

| Earlier measurement | What this comparison adds |
|---|---|
| [Patterson 1979](https://articles.adsabs.harvard.edu/pdf/1979ApJ...234..978P) discovered the optical oscillations, typically 0.2–0.3%, sometimes over 1% during flares, with nearby wandering signals. [Welsh et al. 1993](https://ntrs.nasa.gov/citations/19930046551) and [Skidmore et al. 2003](https://academic.oup.com/mnras/article/338/4/1057/1142174) found bluer oscillations. | A blue **average** pulse can be perfectly steady. We compare how its **absolute amplitude changes** per increment of light in two simultaneous channels. |
| [Eracleous et al. 1994, §4.1 and Appendix](https://articles.adsabs.harvard.edu/pdf/1994ApJ...433..313E) measured the 1992 UV major-peak response to the trough, +0.09 ± 0.02, no clear minor-peak trend, and a mean broad pulse of 63 ± 2 counts/s RMS during a shorter overlap. | Our full 1992 broad semiamplitudes of 41 and 61 counts/s combine to 52 RMS. Our UV fundamental response is +0.0177 ± 0.0091. A fundamental is the imbalance of two peaks, not a peak-to-trough height. |
| [Eracleous et al. 1995](https://articles.adsabs.harvard.edu/pdf/1995ASPC...85..392E) discussed weak changes in **both** years. [Eracleous & Horne 1996](https://doi.org/10.1086/177979) studied the flaring gas. [Tweddale et al. 2025](https://arxiv.org/abs/2508.00990) reused these spectra to compare another propeller. | We quantify a paired color difference with the same brightness windows and two frequencies. The weak overall response was already known. **Priority unresolved** for this specific comparison. [Search record](JOURNAL.md#priority-and-history). |
| [Choi & Dotani 2006](https://arxiv.org/abs/astro-ph/0604338) saw an X-ray pulse increase during a large flare. | X-rays sample different gas. The simultaneous fast UV field missed the core. We do not count this as a repeat. |

## Measurement and uncertainty

We used [Hubble FOS programs 3600 and 5255](https://doi.org/10.17909/ma0a-qb57). The grating spread some light into a spectrum and sent other photons to separate detector elements without dispersing them. We kept all 13,664 simultaneous G160L readings in 17 sequences over 16 Hubble orbits. One channel averages 198 usable continuum samples between 1250 and 2300 Å. The other spans near-UV and visible wavelengths around 3400 Å, width about 1900 Å at half response. This is neither a pure optical filter nor TESS red light.

For each year we used the [Li et al. timing model](https://arxiv.org/abs/1608.06662) with a 2.04 s binary light delay. Within nearly five-minute intervals, we removed straight lines from both data and templates and fitted sine and cosine at the spin frequency and twice that frequency. We estimated local brightness after subtracting both waves. Then we allowed each coefficient to vary linearly with UV level. We projected the change on the year's mean UV pulse direction, so random phase scatter cannot simply inflate a positive amplitude. For the broad channel we divided by the fitted rise of broad count rate per UV unit. The mean levels track closely (correlations 0.969 and 0.959). A constant multiplicative calibration cancels.

| Signed semiamplitude per 100 extra units | 1992 · 60 intervals | 1993 · 57 intervals | Equal-year mean |
|---|---:|---:|---:|
| 33 s UV | 1.77 ± 0.91 | 3.01 ± 1.06 | 2.39 ± 0.70 |
| 33 s broad | 0.14 ± 0.24 | 0.01 ± 0.44 | 0.08 ± 0.25 |
| **Difference** | **1.63 ± 0.78** | **2.99 ± 0.73** | **2.31 ± 0.86** |
| 16.5 s UV | 1.66 ± 0.81 | 1.74 ± 1.33 | 1.70 ± 0.78 |
| 16.5 s broad | 0.03 ± 0.14 | 0.14 ± 0.21 | 0.09 ± 0.13 |
| **Difference** | **1.64 ± 0.73** | **1.59 ± 1.14** | **1.61 ± 0.73** |

The 33 s term distinguishes alternating peaks. The 16.5 s term measures what repeats twice per turn. Errors delete whole sequences and refit the color scale and direction. For the two combined differences we take the larger of that error (0.53, 0.68) and restricted-null scatter (0.86, 0.73). These are working scales, not 68% coverage guarantees. Detector and model sensitivities are below.

Under equal response, we independently reversed the fitted residual scores of each sequence, preserving the pairing. Of 131,072 combinations, 422 and 1,740 equalled or exceeded the absolute contrasts. Holm-adjusted tails are **0.0064 and 0.0133** for this two-test follow-up. Flips assume independent, sign-symmetric errors and hold fitted directions and conversion fixed. They are not false-alarm probabilities for the whole research program. Simulating equal changes and refitting everything produced at least one passing contrast in 3/256 trials. [Controls, timing and selection](JOURNAL.md#stress-tests).

## Physical scales

| Quantity | Constraint |
|---|---|
| Distance and system | [Gaia DR3 4226332451596335616](https://vizier.cds.unistra.fr/viz-bin/VizieR-5?-source=I/355/gaiadr3&Source=4226332451596335616) parallax 10.9112 ± 0.0181 mas, about 92 pc by inversion. [VSX 904](https://vsx.aavso.org/vsx/index.php?view=detail.top&oid=904) lists a white dwarf and K3Ve star, V = 10.18–12.12. |
| Binary and spin | 9.88 h orbit, 33.077 s spin. The adopted delay corresponds to 108 km/s projected orbital speed. Fitting only the delay gives UV 1.93 ± 0.08 and 2.03 ± 0.04 s, broad 2.10 ± 0.11 and 2.17 ± 0.13 s. Eracleous et al. found 1.93 ± 0.03 s in 1992. |
| UV luminosity scale | Integrating the selected continuum over an effective 691 Å gives roughly 1.3 and 1.5 × 10³¹ erg/s. The mean 33 s semiamplitudes correspond to 1.1 and 1.3 × 10³⁰ erg/s. Isotropic equivalents without an extinction correction, not bolometric powers. |
| Pulse color | A change with the **mean pulse spectrum** predicts broad slopes just 7–9% as big as the UV slopes at 33 s. Measured minus predicted is −0.12 ± 0.22 percentage points. Consistent, but the broad response alone also permits zero. |

## What could overturn this

1. **Few bright intervals.** One sequence supplies 40% and 41% of UV brightness leverage in the two years. Removing both leaves +2.58 ± 0.93 points at 33 s (adjusted tail 0.045). Within-pointing changes alone give +2.19 ± 0.84 (0.058). The 16.5 s comparison falls to +1.17 after removing the brightest tenth (0.076), so we call that color effect **Suggestive**.
2. **Instrument and orbital effects.** An overall gain drift can make a constant blue pulse look stronger. The two UV waves grow by different fractions, which strains a pure common gain, but the distinction weakens within pointings. Changing the broad aperture and correcting detector dead time move the 33 s gap by less than 0.02 points. Allowing orbital changes in both quadratures gives 2.44–2.57. A shared, wavelength-dependent throughput error is still possible.
3. **Different experiments.** The blind TESS controls identified both stars' oscillations, although DQ Her missed the literal two-bin tolerance around a rounded period. TESS measured a reserved 33 s projection of +67 ± 28 parts per million and a bright-minus-quiet change of −72 ± 114, opposite to training. Swift's core lost coincident photons and its wings were too noisy. These external tests are **Inconclusive**. A comparable response in both colors on independent instruments would overturn the color interpretation.

[Reproduce from individual measurements](REPRODUCE.md) · [Decision history and failed checks](JOURNAL.md)

## External Handoff

1. Keith Horne (St Andrews, emeritus) could check the FOS aperture throughput and the two pulse conventions.
2. Michael Eracleous's Penn State group could compare the original major and minor peak fits with these signed changes.
3. The Warwick high-speed photometry group could coordinate independent ultraviolet and ground-based fast photometry.
4. Resolve 16.5 s with ≤3 s integrations, covering several orbits and flares on multiple nights in both bands.
5. Test equal incremental slopes against the much bluer pulse prediction, with simultaneous monitoring of light lost at the aperture.
