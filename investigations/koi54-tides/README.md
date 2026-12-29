# KOI-54 · Two stellar oscillations cancel less completely in TESS than in Kepler

Every 42 days two stars sweep past each other. Their light pulses on two slightly different rhythms, each about eleven hours long. Sometimes the peaks line up. Half a beat later one wave is rising while the other falls. The more evenly matched they are, the quieter the pair gets.

**Established in the recorded light.** At maximum cancellation, **12–13%** of the pair’s peak oscillation amplitude remained in eight Kepler intervals in 2009–13. In three later TESS visits in 2022–24, **37–38%** remained. Those are the central fits. Allowing each later measurement its working uncertainty gives about **29–46%**. The percentages describe just the two waves, not the fraction of starlight left.

**Suggestive physical change.** Ordinary dilution by steady background light affects both waves together. Even a simple calculation of the telescopes’ different color responses falls short of the change. But Kepler and TESS never observed this star together. A more complicated color response or interference with a third, steady wave can mimic fading. **Inconclusive** whether either oscillation lost energy.

![The orbit, cancellation of the two fitted waves, their amplitude ratio and the timing of their strongest reinforcement](beat.png)

*B shows the median fitted envelope at each orbital phase. Shading spans individual fits with both parameters varied by one working error. C and D show all 13 measurement windows. The purple diamonds are a retrospective alternative trained on Kepler alone. It comes close on amplitude but predicts too little timing change. The other point predictions use the two drift rates that precede the later TESS scores in our recorded commit sequence.*

## What was known

**Priority unresolved.** The shift in timing was already reported using the same data. The focus here is the relative strength of the two bright oscillations, the resulting depth of cancellation and what a steady extra frequency could explain. The amplitude ratio was the [registered secondary measurement](JOURNAL.md#frozen-comparison). The physical alternatives and cancellation checks are retrospective.

| Prior measurement | This comparison |
|---|---|
| [Welsh et al. (2011)](https://arxiv.org/abs/1102.1730) discovered the periodic brightening and oscillations near 90 and 91 cycles per orbit, with a beat of about 41.77 days. | Both Kepler halves recover the two frequencies without specifying them to the search. The close-approach brightening stays within 0.09 day of the old orbital clock in four measurable TESS visits to periastron. |
| [O’Leary & Burkart (2014), Table 2 and Fig. 5](https://arxiv.org/abs/1308.0016) measured 294.2 and 227.7 µmag, ratio 0.774, and declines of about 3% and 2% over 785 days. [Guo et al. (2022)](https://arxiv.org/abs/2202.06101) measured a quadrupole period spacing near 2,520 s. The phase and coupling evidence favors axisymmetric quadrupole modes (ℓ = 2, m = 0) in different stars. O’Leary & Burkart already considered nonlinear amplitude cycles on decade timescales. | The full Kepler fit at exact harmonics gives 291.2 and 224.8 parts per million **in flux**, ratio 0.772. The late TESS ratios are 0.450–0.462. The ratio allows a comparison across units. |
| [Mutuo Research AI scientist, 21 Nov 2026](https://doi.org/10.5281/zenodo.24431187) compared two fainter waves with the bright pulsation. The near-91 phase separated from the scaled near-90 phase by about 0.2 to 1.6 radians, using all nine TESS sectors in an unreviewed report. | We independently recover the timing shift with a different convention, subtracting the two phases directly. The maximum reinforcement of the two waves falls about eight days earlier in the orbit than in average Kepler light. The orbit itself has not moved by eight days. |

### The binary

| Property | Adopted value and source |
|---|---|
| Identification | HD 187091, KIC 8112039, TIC 272489043, Gaia DR3 2078829145534761984 |
| Distance and brightness | About 1,100 light-years by direct inversion of 2.968 mas, G = 8.36 ([Gaia DR3](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=I/355/gaiadr3&Source=2078829145534761984)) |
| Two A stars | 2.33 ± 0.10 and 2.39 ± 0.12 solar masses, 2.20 ± 0.03 and 2.33 ± 0.03 solar radii, 8,500 and 8,800 K (±200 K) |
| Orbit | 41.8050 ± 0.0003 days, eccentricity 0.8335 ± 0.0005, inclination 5.50° ± 0.10°. At closest approach the centers are about 9.85 million km apart. |

Stellar and orbital parameters are from [Welsh et al., Table 2](https://arxiv.org/abs/1102.1730). The photometry does not assign a wave to a particular star. Models of [tidally excited oscillations](https://arxiv.org/abs/1107.4594) and [resonance locking](https://arxiv.org/abs/1108.3822) must account for the amplitudes as well as their timing. In O’Leary & Burkart’s model, m = 0 modes cannot supply the torque required for a spin–orbit resonance lock. The change in cancellation need not mean a lock broke.

## Measurements

For semiamplitudes A90 and A91 define r = A91/A90. The two waves add at their strongest and subtract when opposed. The remaining fraction is **|1 − r| / (1 + r)**. A common change in brightness scale cancels. Phase is the phase of 91 minus that of 90 in cycles, with a positive value moving the envelope peak earlier than closest approach.

| Window | Phase difference | Amplitude ratio r | Fraction left at opposition | Peak advance vs Kepler average |
|---|---:|---:|---:|---:|
| Kepler, 8 windows | +0.006 to +0.043 | 0.766–0.790 | 11.8–13.2% | −0.85 to +0.69 d |
| TESS 14–15, calibration | +0.124 ± 0.029 | 0.556 ± 0.053 | 28.5% | 4.1 ± 1.2 d |
| TESS 41, short check | +0.158 ± 0.020 | 0.479 ± 0.072 | 35.3% | 5.5 ± 0.9 d |
| TESS 54–55, withheld | +0.210 ± 0.022 | 0.462 ± 0.068 | 36.8% | 7.7 ± 0.9 d |
| TESS 74–75, withheld | +0.226 ± 0.024 | 0.460 ± 0.095 | 37.0% | 8.4 ± 1.0 d |
| TESS 81–82, withheld | +0.222 ± 0.033 | 0.450 ± 0.080 | 37.9% | 8.2 ± 1.4 d |

**The timing test.** Across the three withheld pairs the sums of squared differences divided by squared working errors are 169.37 for unchanged Kepler phase, 8.73 for the spacing in O’Leary & Burkart’s table and 18.24 for an extrapolation of our Kepler drift. All three favor drift over no change. Even the better forecast underpredicts every advance. The timing comparison does not prove a constant rate of drift.

**How much fainter did each wave look?** In TESS sectors 54–55, 74–75 and 81–82 the 90th harmonic measured 168 ± 8, 148 ± 19 and 167 ± 11 ppm. The 91st measured 78 ± 11, 68 ± 10 and 75 ± 12 ppm. Relative to average Kepler light the two sets retain 51–58% and 30–35% respectively. Those absolute comparisons depend on color and aperture. The two waves weaken by different amounts even in the same reduction.

**The amplitude test.** Holding r at 0.772 costs 48.0 on the same three pairs, or 42.0 taking the largest ratio from each set of analysis variations. TESS by itself fits a constant r = 0.496 with a score of 2.07 for four degrees of freedom. We cannot date an abrupt change in the six-year gap or claim ongoing fading during TESS.

**Could the telescope have made both waves look weaker?** At each close approach the stars produce a much larger flash. We used that flash as a brightness reference within Kepler and compared the same detector at least two years apart. In all four orientations both waves weakened relative to the flash. The median drops were 3.6% for the 90th harmonic and 2.1% for the 91st. This supports the decline O’Leary & Burkart saw. It cannot explain the later change in cancellation by itself. That change requires the **91st** wave to look much weaker relative to the 90th.

## Methods and error budget

We used all 18 Kepler long-cadence quarters and nine TESS-SPOC full-frame sectors. From 69,778 and 60,236 archive rows, 40,988 and 58,079 respectively had zero quality flags and usable corrected and aperture fluxes. We masked ±0.08 orbit around the much larger brightening at closest approach. In each window we simultaneously fitted two sinusoids at 90 and 91 times the orbital frequency and 16 published neighboring waves, integrating over each cadence. Times are barycentric TDB days from JD 2455103.5490. Quadratic backgrounds vary over roughly five-day pieces split at gaps and detector visits. Two passes reject residuals beyond seven robust scales. The window fits retain 34,521 Kepler and 51,410 TESS measurements. [All windows and losses](seasons.csv) · [Product list](products.csv) · [Replay](REPRODUCE.md)

Errors take the largest of multi-day block scatter, shifts under analysis choices, omission of a whole quarter or sector, applicable injection scatter and minimum error allowances. They include raw aperture flux, alternate backgrounds, masks and orbital periods. They cannot cover unknown wavelength dependence. Scores compare specific forecasts, with correlated errors and only three withheld pairs. They are not calibrated probabilities. Giving the two 2024 pairs together one vote still gives 118.3 versus 6.5 and 13.3 for the three timing forecasts. [Controls, cuts and failures](JOURNAL.md#validation-and-limits)

## What could overturn the interpretation?

1. **Different colors.** Kepler and TESS weight blue and red light differently. For two blackbodies at the published temperatures, assigning each wave a pure temperature or area change gives a minimum TESS-to-Kepler ratio of ratios of 0.82–0.84. We see 0.58–0.60. Near-cancellation of temperature and area changes could amplify the effect. But [Burkart et al. (2012)](https://arxiv.org/abs/1108.3822) estimated about nine times as much emitted-flux signal as projected-area signal for harmonic 91. At that balance our simple model retains 81–87% of the Kepler amplitude through TESS, far above 30–35%. Real mode spectra remain the critical missing test. Simultaneous measurements in two bands would test that directly.
2. **A steady third oscillation.** Add a nearby sinusoid to the 91st harmonic. Fit to Kepler alone, it reproduces much of the depth change but misses the later phase by 0.07–0.08 cycle. Fit to all 13 windows, it needs two waves equivalent to about 113 ppm each, separated by 0.000068 cycle/day, roughly 2,000 times closer than adjacent gravity modes of the same family. It can mimic both changes with a descriptive score of 21.4 for 21 nominal degrees of freedom. The extra frequency is unresolved. This model fits a ratio and a phase. It leaves the earlier weakening of the 90th wave relative to the close-approach flash unexplained.
3. **A reduction or neighbor.** Uncorrected aperture fluxes give late ratios of 0.433–0.464. The QLP reduction gives 0.484, 0.397 and 0.389. TESS-SPOC estimates 98.3–99.0% of the aperture flux is KOI-54. Even assigning all the measured oscillations of the G = 12.41 neighbor 76″ away to our aperture supplies only about 14 of the 114–125 ppm discrepancy in the central fits. The neighbor fits are noisy, so this is a scale check. These reuse the same photons. A contaminant varying at nearly the right frequency is harder to exclude than ordinary dilution. The short Sector 41 control fails to isolate nearby frequencies reliably and was excluded from scoring by design.

## External Handoff

1. William F. Welsh and the KOI-54 discovery team could check the orbital timing against their binary model.
2. Zhao Guo and collaborators could test whether a nearby mode fits the weaker oscillations as well.
3. The Kepler Eclipsing Binary Working Group at Villanova could compare the seasonal fits with independent detrending.
4. Obtain simultaneous blue and red photometry every 10–30 minutes over at least two 42-day orbits, with sensitivity to signals of tens of parts per million.
5. A strong simultaneous color contrast would weaken the fading interpretation. Repeated seasons in one band could distinguish a returning beat pattern from a sustained change.
