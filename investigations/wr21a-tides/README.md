# WR 21a · A 28-hour brightness wave in a pair of massive stars

Every 31.68 days, two stars with a combined mass of about 146 Suns swing close together. Do the stars keep vibrating in step between encounters? **The strongest published wave failed our timing test. A weaker one repeated 27 times per orbit and predicted the direction of the signal in all four later TESS visits.** Gaia and the ground-based ASAS-SN survey also see more light near the predicted maxima.

[Barbá et al. (2022)](https://doi.org/10.1093/mnras/stac2173) found the eclipses and reported both waves. We tested which of their proposed rhythms can predict other years. Only one of ten passed. That narrows the target for spectroscopy in a system where the stars’ winds also vary, often by much more than the signal.

* **Established** — a recurring brightness wave near 28.16 hours. Its fitted TESS semi-amplitude ranges from 1.3 to 1.6 parts per thousand (ppt) across extractions and models, about 0.3% from trough to crest. Whole-campaign errors reach 0.23 ppt. This measures light in the aperture.
* **Probable** — the wave follows the orbit. The closest competing peak differs by only about one cycle a year. Both predictions even improve the fit in two of the four later visits. A slightly mistuned natural oscillation is still possible.
* **Suggestive** — the stars’ gravity drives a stellar oscillation. A repeating wind pattern, a structured orbital light curve or rotation could mimic it. The phase actually **misses** a simple tidal model’s prediction. Removing a different quarter of every orbit in turn leaves a positive signal in all four later TESS visits. That makes one isolated burst less convincing as the cause. Which star varies is **inconclusive**. Priority for this timing comparison is unresolved.

![Later TESS brightness folded on the predicted maximum with the competing wave, all ten timing tests, Gaia and ground amplitudes, and the eclipse and wave locations in two detector images](tides.png)

**A** folds the later measurements and both earlier predictions at the *same times* on the 27-wave clock. The curves use no later phase adjustment. Errors use the larger of scatter across four sectors and deletion of whole campaigns. **B** compares each prediction with randomly shifted observations. Lower means harder to match by chance under that particular null. **C** shows the amplitude in the predicted direction, including a Gaia field check. The two Gaia rows share observations. **D** compares the location of lost light in eclipse with light varying in phase. Sector 90 agrees near the center. Sector 99 also has a stronger pattern off target. Red is positive. Pixels span about 21″.

## What changed from earlier work

| Question | Earlier measurement | This test |
|---|---|---|
| How long is one orbit? | [Niemela et al. 2008](https://arxiv.org/abs/0807.0728) 31.673 ± 0.002 d from spectra, [Tramper et al. 2016](https://arxiv.org/abs/1510.03609) 31.672 ± 0.011 d. [Barbá et al., Eq. 1](https://arxiv.org/abs/2109.06311) 31.67855 ± 0.00002 d from TESS. | Eight eclipse centers give 31.6790–31.6792 d with up to 0.00032 d campaign scatter and 19–25 min timing residuals. No claim of period change. |
| Does the strongest peak repeat? | Barbá Table 4, 0.22069/day, near seven waves per orbit. | The exact seven-wave forecast improves on zero but 4,852/32,768 single-frequency scrambles match or exceed it. The pre-set limit was 1%. |
| What about peak five? | 0.85512/day, or 28.07 h, near 27 waves per orbit. Their fourth peak lies near twice that frequency. | Exactly 27 gives 0.852312/day or 28.16 h. The preferred nearby TESS frequency is 0.852290 ± 0.000043/day, conditional on the central peak. The 54-wave prediction fails despite strong waves in individual visits. |
| Does a brightening recur a third of an orbit after eclipse? | Barbá Fig. 2 and §4 describe a roughly 15 millimagnitude feature. | +6 and +11 ppt in the two covered early sectors, then −3, +2 and +3 ppt in the three covered later sectors. ASAS-SN g gives +10 ± 5 ppt. Inconclusive. |

## Methods and results

In our recorded commit sequence, the [design and predictions](JOURNAL.md) precede the four later TESS results. The search first recovered the known 229th harmonic of [KIC 8164262](https://arxiv.org/abs/1706.05051) from 297 possibilities and located all four published WR 21a eclipses without their times. Target identities and the success criteria were known. The original extraction used by Barbá et al. is different. We remeasured all eight sectors the same way.

For each frequency we fit a sine and cosine on sectors 9, 10, 36 and 37. We removed slow quadratic trends from both light and predictions per sector, masked ±0.06 orbit around eclipse and gave each sector equal weight. We carried each amplitude and phase unchanged to sectors 63, 64, 90 and 99. **Gain** is the decrease in mean squared residual in ppt² versus predicting no wave. The competing forecast uses the printed frequency fitted to the same early data. The phase test rotates each later sector by a random fraction of an orbit, keeping all harmonics together. It compares each signed projection, standardized by its null scatter, with the best of ten in each draw.

| Waves per orbit | Predicted → later amplitude (ppt) | Gain, exact / printed | Signs matched | Single / family exceedances in 32,768 |
|---:|---:|---:|---:|---:|
| 5 | 0.67 → 0.80 | −0.67 / −0.55 | 1/4 | 27,526 / 32,768 |
| 7 · primary | 1.22 → 2.14 | +0.51 / −4.17 | 3/4 | 4,852 / 26,218 |
| 9 | 0.97 → 0.34 | −0.64 / −0.13 | 3/4 | 23,341 / 32,768 |
| 14 | 1.44 → 1.22 | +0.23 / +0.85 | 3/4 | 5,708 / 28,079 |
| 17 | 0.44 → 1.08 | −0.51 / −0.43 | 0/4 | 32,302 / 32,768 |
| 18 | 1.12 → 0.76 | +0.05 / −0.52 | 4/4 | 507 / 4,492 |
| 25 | 1.50 → 0.85 | +0.11 / −1.01 | 4/4 | 171 / 3,806 |
| **27** | **1.61 → 1.28** | **+0.62 / +0.02** | **4/4** | **120 / 557** |
| 33 | 0.58 → 0.37 | −0.15 / −0.20 | 2/4 | 14,246 / 32,665 |
| 54 | 1.57 → 0.06 | −1.31 / −0.68 | 3/4 | 17,398 / 32,742 |

The primary and secondary screens require better gain than both rivals and at least three matching signs. The secondary family limit was 5%. At 27 the family fraction is **1.70%**, or 1.31% grouping adjacent sectors 63/64. The predicted maximum moves from −0.205 to −0.145 wave cycles relative to eclipse in separate early and later fits. The later signal projected onto the early prediction is 0.74 times its height. The exact forecast beats the printed one in S64 and S90 but loses in S63 and S99. At 54 the later individual amplitudes are 1.18–1.99 ppt and largely cancel in phase.

**Sensitivity.** On shifted real residuals at the actual timestamps we recovered the exact 27-wave signal in 51, 222 and 256 of 256 trials at 1, 2 and 4 ppt. Even the nearby printed wave passed the exact-wave screen in 18/256 trials at 2 ppt. At seven waves the corresponding exact recoveries were just 19, 63 and 240. The negative tests have limited power. The scramble fractions measure repeatability among published choices, with no calibration for the original discovery process.

### Independent light and the strongest objection

A faint wave in crowded, noisy images can come from the wrong star or from the observing schedule. We used the early TESS phase on other telescopes after removing camera and year offsets. Values below are the fitted component along that phase, allowing a perpendicular component. Errors are the larger of week and year jackknives. Passbands and dilution differ.

| Independent measurement | Points outside eclipse | Signed amplitude (ppt) |
|---|---:|---:|
| Gaia DR4 G | 91 | +3.04 ± 1.11 |
| Gaia BP, same visits where available | 90 | +3.05 ± 2.41 |
| Gaia RP, same visits where available | 86 | +4.25 ± 1.80 |
| Same G without three field-wide excursions | 88 | +2.61 ± 1.04 |
| ASAS-SN g, camera-day means | 1,080 | +2.26 ± 0.95 |
| ASAS-SN V, camera-day means | 146 | +0.83 ± 1.57 |

At first **25 of 27 neighbors also pointed the same way** in Gaia. The field median fell by up to 9% on one day. Excluding the three affected scans using only other stars leaves 13 of 27 positive and preserves WR 21a’s signal. Gaia separates all these stars from WR 21a. The 61″ neighbor (× in D) is brighter. Its TESS aperture varies on a 5.70-day rhythm. Fitting both stars together on the pixel maps leaves positive amplitudes at WR 21a in all four later sectors. The neighbor has the wrong sign each time. Even so, only three of eight TESS maps put the largest positive amplitude on the deepest eclipse pixel. Unresolved light and the absolute dilution correction remain open.

The strongest signed projection in both g and G is at 27. The Gaia colors share scans. In a retrospective check **excluding ASAS-SN V** we flipped the same whole years in both surveys, preserving all ten tests. The family maximum matches or beats their combined standardized signal for 113/16,384 signs, or 53/16,384 after the field cut. Including V in the cleaned annual check gives **340/16,384**. These comparisons assume sign symmetry. We do not multiply it by the TESS result. In an unconstrained 0.80–0.90/day scan, g actually prefers 0.87894/day. V is inconclusive. [Full tests and failures](JOURNAL.md) · [Offline replay](REPRODUCE.md).

**Could the annual look-alike explain the other telescopes too?** We carried the early TESS waves across unchanged in a retrospective comparison. The exact orbital rhythm improved the prediction in both Gaia G after the field cut and ASAS-SN g. The printed frequency made both worse. The ranking survived removing any one observing year in each survey. There is a limit to that evidence. The errors on the gain differences are large, the surveys see different colours and ASAS-SN V actually prefers a daily sampling alias. [Rival predictions and timing tests](JOURNAL.md#how-much-can-one-part-of-the-orbit-explain)

## What the wave can tell us about the stars

| Physical quantity | Value and status |
|---|---|
| Stars | O2.5 If\*/WN6ha and O3 V((f\*))z. [Barbá et al., Table 3](https://arxiv.org/abs/2109.06311) give 93.2 and 52.9 solar masses, 23.37 and 14.28 solar radii. Temperatures fixed at 42,000 and 48,000 K. |
| Orbit | Published eccentricity 0.695 ± 0.007, inclination 62.2°, argument of periastron 286.8°. Center separation falls to about 68 solar radii at closest approach, from about 376 at the far end. |
| Distance | Gaia DR3 and DR4 parallaxes disagree, 0.250 ± 0.014 and 0.144 ± 0.005 mas. Simple inversions span roughly 13,000–23,000 light-years. No distance enters the timing result. |
| A single rotating spot | A 28.16 h spin requires about 1,008 or 616 km/s at the equator. With radiation pressure, indicative limits fall from 872 and 841 to about 612 and 519 km/s. [Tramper et al.](https://arxiv.org/abs/1510.03609) infer only ~66 km/s projected rotation from He II 4541. One spot rotating at this rate is implausible on either star under these assumptions. Multiple spots could repeat faster than rotation. |

**Can the tide explain it?** An eccentric orbit can force many different rhythms. At 27 the calculated quadrupole forcing is about a quarter of its strongest harmonic. The driving strength alone cannot predict the stellar response. The observed sine phase relative to closest approach is 0.561 ± 0.025 cycles, about 0.096 cycles from the nearest simple aligned, adiabatic prediction of [Guo et al., Eq. 3](https://arxiv.org/abs/1911.08687). Tying each visit to its own measured eclipse moves the fitted phase by just 0.004 cycle. The quoted uncertainty excludes errors in the physical model and periastron time. We cannot assign a mode. A smooth distortion and wind model leaves 1.49 ± 0.21 ppt, but a more structured collision of the two winds has yet to be tested.

## External Handoff

1. The OWN Survey team could test which star carries the wave using lines that follow the two stars separately.
2. Use several weeks of southern photometry around 6 June 2027, when rival predictions differ by about 11 h. A single clear night covers only part of this 28 h wave.
3. The orbit-tied maximum is near BJD TDB 2461562.57 with ~0.7 h campaign scatter, or 2461562.62 ± 1.4 h freeing the nearby frequency. The printed rival gives 2461562.11.
4. A repeating velocity pattern across a photospheric line would support a stellar wave. Changes confined to wind emission would favor the collision region.
5. Continued phase drift relative to the eclipses would weaken the claim of orbital locking. Recheck against fresh eclipse times before scheduling.
