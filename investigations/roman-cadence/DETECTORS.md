# Probable · Two rhythms return at the same unresolved spot on two detectors

## Maintainer’s brief

A star in the direction of the Large Magellanic Cloud brightens about every **97 minutes**. A second rhythm takes about **76 minutes**. When Roman looked again with a different camera chip, the two rhythms still came from the same small patch of sky. The shared position is **probable**. It is a good place to look for a star that pulsates in two ways at once.

**The most persuasive evidence** is a prediction. We measured how both pulses rose and fell over a 21-hour visit. We used that pattern to predict what a different detector had seen 12 days earlier. Adding the shorter pulse reduced the typical error from 3.22% to 2.13% of the star’s light. We then asked which pixels brightened on each rhythm. All four crosses in the image below land inside the same small circle. Our method could also locate a test variation placed on the star next door.

**The strongest objection** is that even Roman could see two very close stars as a single dot. A distant second is the way we found the example. It missed our original optical cutoff, and we noticed it after looking through a large sample. The oldest measurements did not independently show the shorter pulse. An expert could reasonably accept the common location and still ask for sharper images and a longer run before using this star to calibrate distances.

**Why it matters.** A list built from the optical cutoff alone would omit this example. Yet the telescope’s ability to find known double pulsators also fell short across the field. Keep this star on a follow-up list. Leave it out of the count of secure discoveries. OGLE found the star and [Cao and colleagues](https://github.com/macrogrants/skydex/blob/3fcfac3ff962f14dd1d8af9ab2b4ad5aa80e1b9c/findings/code/roman-lmc-short-period-variable-candidates/periodic_dsct_dateA_confirmed.csv#L1047) had already marked multiple periods.

![The two-pulse forecast follows the changing heights of the peaks better than either rival. Both periods light up the same spot on each detector.](other-detector.png)

The grey and dotted curves almost coincide. The coloured bands reflect changes under time-block omissions. They describe the predicted curves, not the scatter of individual measurements. Purple ticks mark scans omitted from the upper curve. Both rows of images use every exposure, masking flagged pixels. The rings mark a catalogue coordinate, not an error radius.

## Specialist report

### Prior work and what changed

OGLE-LMC-DSCT-08358 is at 05h19m29.45s −69°44′46.3″. Other identifiers are LMC503.04.47406, LMC103.3.76595 and LMC_SC7 379278. See the [search chronology and decisions](DISAGREEMENTS.md) and [adversarial review](ADVERSARIAL.md).

| Evidence | Earlier result | This audit |
|---|---|---|
| [OGLE-IV](https://ogle.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/dsct/) | Single mode, 0.06717096 ± 0.00000011 d | The I-band search adds a trial at 0.05264735 d. Score 4.79 where 5 was required. Vector score 3.31. The half-record prediction failed. |
| Cao et al., unreviewed, RLMCV 14-042922 | 1.60954 ± 0.00242 h, F146 = 21.63 AB, flags `bm` including a multiple-period flag | Tested 1.61210 and 1.26354 h, both specified from the ground. The public summary row contains no numerical second period to compare. |
| [vishnu597](https://huggingface.co/datasets/vishnu597/roman-wfi-lmc-timeseries-variables/tree/4cb0683ff2838b86e0657e09fce8caef86cb4100), R1018_WFI14_041229 | 1.60783 h, 646 long points and zero short points in that row | 648 long measurements on WFI14 and 167 short on WFI15. Both public reductions share these Roman observations. |
| [Older OGLE-II DIA](https://ogledb.astrouw.edu.pl/~ogle/photdb/overview.html) and OGLE-IV V | No separate second-period measurement located | 466 earlier I measurements give 0.029 ± 0.046 mag at the second frequency. A daily rival fits better. All 221 V points give 0.060 ± 0.047 mag. Both checks fail. |

### Methods

Using [the specified two-sided period-ratio search](OPTICAL.md), we retained 847 of 849 OGLE-IV I measurements in 11 observing seasons. The two others failed data quality. The chosen secondary has a semiamplitude of 0.0595 mag with 0.0107 regression, 0.0124 projected season and 0.0180 vector season errors. The two test frequencies were fixed at 14.887386 and 18.994309 cycles per day before looking at the Roman series. This star was outside the 15 selected optical cases. Its selection from all 195 nominal singles with long coverage makes the [wider controls](CONTROLS.md) relevant.

For each visit we fitted a trend, the optical primary and two higher harmonics, and one independent sinusoid. Each frequency had free sine and cosine coefficients. The [Roman screen](ROMAN.md) used relative magnitudes, bounded weights and the same observations for four rivals displaced by one or two sidereal-day frequencies in either direction. The [visit ledger](other_visits.csv) and [quality audit](other_flags.csv) include the failures. All 49 excluded WFI15 points have a point-spread-function flag, one also has a warning. The loss of 23% of the short data leaves gaps at the start and around the largest predicted pulse. The short series covers only 1.18 beats.

| F146 visit | Primary semiamplitude | Second semiamplitude | Best daily rival’s fraction of the second gain |
|---|---:|---:|---:|
| 29–30 November 2026, WFI14, 648/648 | 53.9 ± 4.4 mmag | 42.9 ± 4.5 mmag | 0.041 |
| Same light, allowing 108 pointing offsets | 53.4 ± 4.7 mmag | 42.9 ± 4.9 mmag | 0.320 |
| 17 November, WFI15, 167/216 | 48.9 ± 8.5 mmag | 37.5 ± 8.8 mmag | 0.895 |

**Error budget.** The long secondary's regression error is only 1.31 mmag. Removing half-hour and two-hour groups gives 4.54 and 3.85 mmag. The [repeat-pattern fit](repeat_errors.csv) raises the worst error to 4.87 mmag when whole 108-step groups are omitted. The coefficient vector moves by 0.34 mmag between models. We took the maximum including 220 local comparisons and the 4 mmag floor. Even the weaker amplitude is 8.79 times that scale. The short visit has 215 comparisons and only two full pointing sequences. It cannot supply the same uncertainty check. Its secondary passes the short time test at 4.24 times the adopted scale. It has little power to distinguish the nearest daily rival in isolation. These scores are screening statistics, not Gaussian significances.

For the [prediction](other_predictions.csv) we used linear intensity and mid-exposure heliocentric times, keeping the pulses’ amplitudes and phases fixed from the long fit. Only the short baseline and slope were free. RMS errors were 3.22% for the primary, 3.14% for the best daily substitute and 2.13% for the two pulses. Deleting each long pointing group or each short half-hour or two-hour group kept the squared-error advantage positive. The improvement was 0.000586 ± 0.000227 in squared relative flux. The [phase difference](other_phase_change.csv) of the second pulse is 0.027–0.029 cycle with errors around 0.046 cycle in the simple model. See [all forecasts](other_performance.csv) and [paired changes](other_comparison.csv).

### Where the light changes

We fitted the changing intensity on the sky at each frequency separately in [648](images_08358_late.csv) and [216](images_08358_early.csv) calibrated cutouts. We used the [same two position models and failure rules](POSITION.md) as for [the more crowded example](CASE.md). Neither peak was forced to the catalogue position. Two masks either excluded every flagged pixel or admitted pixels flagged only for a jump. Neither mask restored any of the rejected catalogue points to the time fit.

| Visit | Peak separation, strict flag rule | Allow jumps alone | Largest rival amplitude under either mask | Displaced control |
|---|---:|---:|---:|---|
| [WFI14](locations_08358_late.csv) | 0.0025″ | [0.0023″](locations_08358_late_jump.csv) | 5.7% or less | [Recovered](challenge_08358_late.csv) within 0.006″ |
| [WFI15](locations_08358_early.csv) | 0.0060–0.0062″ | [0.0020–0.0029″](locations_08358_early_jump.csv) | 7.4% or less | [Recovered](challenge_08358_early.csv) within 0.015″ |

**Interpretation.** All separations are below the 0.020″ positional error floor. Treat them as unresolved. The strongest peak is within 0.015″ of the reference in every map. The control imposed a different, asymmetric modulation on a real star about 1.07″ away. Fitting recovered the displaced position, which checks the method at that distance and amplitude. It cannot establish the minimum separation of an unseen pair. The field, filter and calibration pipeline recur across dates. Epoch, photons and detector change.

### Physical parameters

| Quantity | Value or scale | Interpretation |
|---|---|---|
| Two periods and their ratio | 96.73 and 75.81 min, shorter/longer = 0.78378 | [Local optical error scales](other_periods.csv) are 0.008 and 0.007 s, conditional on the peaks being right. A different alias would dominate those errors. |
| Beat period | 5.84 h | Time between alignments of the two rhythms. The longer visit spans about 3.6 beats. |
| Observed brightness | I = 20.813, V = 21.111, F146 AB ≈ 21.63 | Photometric systems differ. Crowding can dilute amplitudes. |
| Conditional distance and brightness | 49.59 kpc or about 162,000 light-years, absolute I ≈ +2.20 | Assume [LMC membership and modulus 18.477](https://arxiv.org/pdf/1903.08096#page=3). [Red-clump map](https://ogle.astrouw.edu.pl/cgi-ogle/get_ms_ext.py?radec=05%3A19%3A29.45+-69%3A44%3A46.3&coord=rd) E(V−I) = 0.093. The dust range gives I₀ = 20.53–20.79. At this distance 0.10″ spans about 4,960 AU. |
| Illustrative density | 0.22–0.24 times the Sun’s | Only if the longer rhythm is the fundamental radial mode, using [Q = 0.0315–0.033 d](https://academic.oup.com/mnras/article/516/2/2080/6652514) and (Q/P)². No independent mass or temperature. |
| [Closest catalogue analogue](other_peers.csv) | OGLE-LMC-DSCT-05818, I = 20.854, periods 0.06716131 and 0.05260441 d, ratio 0.78325 | Of 470 OGLE doubles in the selected ratio interval, 14 have long periods within 0.03 dex. Rank by quadrature of log-period difference divided by 0.1 dex and ratio difference divided by 0.005. |

The [OGLE I relations](https://arxiv.org/pdf/2309.15147#page=16) predict corrected magnitudes of 20.53 and 20.58 under a fundamental and first-overtone interpretation. Mistaking the shorter pulse for the fundamental would shift the prediction by 0.34 mag, enough to underestimate distance by about 14% at fixed observed brightness. That is an illustration of the cost of a wrong label, not a proposed correction. [Physical calculations](other_context.json).

### What is still missing

An interaction between the two pulses might help distinguish one star from two. We [specified a test in intensity](COMBINATIONS.md) and separated harmonics of each pulse from terms at their sum and difference. The [sum at 33.8817 cycles/day](other_joint.csv) almost coincides with the fifth harmonic of the pointing cycle. Allowing for that pattern leaves [only 5.9% of ideal sensitivity](other_cadence.csv) in the weaker direction. Its measured amplitude ranges from 1.7% to 5.2% with errors as large as 5.8 percentage points. The difference term scores at most 3.59 and 1.82 under the conservative comparisons on the two visits. Adding both terms reduces the prediction error to 1.62%, but **neither term passes the required test**. The data cannot identify a nonlinear interaction.

A clean follow-up would resolve closer neighbours and sample many beats with a different pointing sequence. Simultaneous colour measurements would test whether both changes follow the same stellar spectrum. A confirmed identification could contribute to a variable-star catalogue or a study of the period–luminosity sequence. For now the appropriate home is this reproducible [field audit](README.md). [Replay instructions](REPRODUCE.md).
