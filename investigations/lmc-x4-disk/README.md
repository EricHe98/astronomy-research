# LMC X-4 · The brighter side of a star’s orbit switches twice a month

**Established optical pattern.** A neutron star circles a massive blue star every 33.8 hours. Tides stretch the blue star, so we see its broad side twice each orbit. About a week before the monthly X-ray maximum, the first view is brighter. A week after maximum, the second wins. Astronomers saw this switch in the 1980s. Here a pattern learned from 24 TESS observing sectors predicted the switch in both later campaigns. It cut the mean squared prediction error by **41% and 35%** compared with simply turning the orbital variation up and down.

**Inconclusive timing.** A tilted disk around the neutron star probably changes which parts of the system we see and which parts get heated. The X-ray maximum shifts by days. Does the optical pattern follow those small shifts? Swift helped predict the timing in 2023 but did worse than a smooth calendar in the last campaign. The switch is reliable enough to model. Using it as a precision clock for the disk would be premature.

![Before the X-ray maximum the first peak is higher. Afterwards the second is higher. A model that varies both peaks together misses the switch. The later optical timing departs from the Swift prediction. The 17.3-hour signal falls near LMC X-4 in a crowded field.](shadow.png)

*A–B show the same 14 later sectors on common scales. Both models use the same ordinary orbital light curve fitted in each sector. We predict the change about it. Error bars from deleting sectors can be smaller than the dots. C shows the two optical phase estimates averaged for display, with no gain in precision assumed. Negative means early relative to Chou’s reference. D maps a weaker oscillation. Light colors indicate greater signed amplitude. The white circles mark Gaia sources. One TESS pixel covers several stars.*

## Why the distinction matters

If one side of the orbit gets extra light, even the apparent times of the peaks can move. In the fitted double wave alone the peaks can shift by **18–21 minutes** without the stars changing their orbit. The size of the wave ranges from 0.72 to 1.28 times its usual value. A model using optical amplitude to infer the orbital tilt or neutron-star mass should account for where the disk is in its cycle. These are effects in the light curve. We did not time stellar eclipses or revise a mass.

| Earlier evidence | What this comparison adds |
|---|---|
| [Ilovaisky et al. 1984, pp. 253–256](https://articles.adsabs.harvard.edu/pdf/1984A%26A...140..251I) saw the unequal peaks exchange height in blue light and found no peaks at the two difference frequencies. [Heemskerk & van Paradijs 1989](https://pure.uva.nl/ws/files/3035808/561_Thesis_MHM_Heemskerk.pdf) confirmed 1.34597 and 0.68823 d in 1,275 B measurements and modeled a counter-precessing disk. | A quantitative prediction across years and instruments. TESS also resolves a weaker 17.3 h wave, about 0.41–0.45 times its faster partner. A different band and sensitivity preclude a claim that it appeared since 1984. |
| [Neilsen et al.](https://arxiv.org/abs/0902.0786) and [Ambrosi et al.](https://arxiv.org/abs/2202.07703) found spectral evidence for a changing view of the disk. [Chou 2026](https://arxiv.org/abs/2602.13491) measured a recent soft/hard X-ray phase lag of 0.044 ± 0.010 cycles. | We compare visible light with hard X-rays. The pooled timing errors with Swift and with the smooth calendar are almost identical, 0.0316 and 0.0321 cycle. |
| [Niwano et al.](https://arxiv.org/abs/2605.21294) modeled changing optical light in the related pulsar binary SMC X-1. | LMC X-4 offers 38 usable sectors. A fixed shape with varying depth fails here even if we ignore slow trends in total brightness. |

| Physical scale | Value and basis |
|---|---|
| Location and distance | Large Magellanic Cloud, about 50 kpc or 163,000 light-years at the [mean LMC distance](https://doi.org/10.1038/s41586-019-0999-4). Gaia DR4 G = 14.10, BP−RP = −0.34. |
| Stars | Neutron star 1.57 ± 0.11 solar masses, O-type star 18 ± 1 solar masses and 7.4 ± 0.4 solar radii, conditional on [Falanga et al. 2015, Tables 6–7](https://arxiv.org/abs/1502.07126). |
| Geometry | Separation 14.2 ± 0.2 solar radii, inclination 59.3 ± 0.9°, X-ray eclipse half-angle 15.8 ± 0.8° in the same model. |
| Clocks | [Jain, Sharma & Paul, Table 4](https://arxiv.org/abs/2403.09595) give 1.40837655 d at MJD 53013.5894 with orbital decay. Chou’s reference disk cycle is about 30.34 d. Two broadside views give a 16.90 h wave. |

## Methods and decisions

**What was predicted.** We trained on TESS in 2018–19 and 2020–21. In our recorded commit sequence the [numerical forecasts](https://github.com/EricHe98/astronomy-research/commit/939e23a2903cfbfbab4e055bd2b43ef50b504958) precede the later optical cutouts. We already knew the historical direction and the contemporaneous Swift measurements. Two of 16 reserved cutouts landed entirely on detector electronics. We added a footprint check after seeing the problem and kept both failed reductions for replay. The [journal](JOURNAL.md) gives the original gates, amended denominator and all failed checks.

We binned 192,160 accepted exposures into 41,021 half-hours. For each sector we fitted trends, six background components and six orbital harmonics. The unit is the fitted semiamplitude of the ordinary twice-per-orbit wave. This adapts to differing light from neighbors. We cannot recover an absolute monthly variation from these data. Each model gets exactly the same sector adjustment. No new moving-wave coefficients were fitted to make the later forecasts.

Multiplying an orbital sinusoid by a slow sinusoid produces two equally strong waves, one slightly faster and one slightly slower. A moving pattern can make them unequal. For orbital and slow phases O and S in cycles, we fit sines and cosines of **O ± S** and **2O ± S**. The two faster terms are stronger in every campaign. We let Swift’s 15–50 keV modulation set the zero of S in each group of sectors. We also repeated the forecast with the smooth X-ray calendar alone.

| Later sectors | Steady orbit | Vary scale | Moving, Swift | Moving, smooth | First minus second before / after maximum |
|---|---:|---:|---:|---:|---:|
| 62–68, six on sky | 0.1108 | 0.0998 | **0.0585** | 0.0618 | +0.565 / −0.459 |
| 87–98, eight on sky | 0.1334 | 0.1181 | 0.0769 | **0.0759** | +0.537 / −0.428 |

Costs are mean squared errors, weighted equally by group within each campaign. Last column uses simple means of the residual light within 0.06 orbit of each side view and 0.125 slow cycle of the indicated quarter. The predicted first-harmonic contrast at the *centers of those windows* is +0.587 / −0.587. The gate was the sign in all four windows. A smooth clock also predicts the switch well.

**Timing failed.** The two faster waves give two correlated estimates of delay. We used the first eight groups to learn their offsets from Swift. The last five give RMS errors of 0.0136 vs 0.0401 cycle in the first campaign and 0.0393 vs 0.0253 in the second, Swift vs smooth. A fixed 30.36 d clock does worse at 0.0752 and 0.0963. Shuffling the 13 whole X-ray delays matched or beat the observed Swift gain 4,417 times in 32,768. Removing campaign means gave 585/6,912. Some X-ray windows overlap. Neither comparison supports common short-term drift.

## What independent telescopes see

We used the smooth calendar to compare the same geometry across colors. For each instrument the switch is twice the difference of the cosine coefficients at O + S and O − S, divided by the ordinary double-wave amplitude. Errors delete whole 30-day groups for Gaia or observing seasons for ASAS-SN. The switch and the overall shape transfer below are retrospective checks. The separate, weaker 17.3 h predictions were recorded before fetching each survey’s fluxes.

| Sample | Switch, expected ≈0.59 | 17.3 h projection / ordinary wave | Sign trials as large |
|---|---:|---:|---:|
| Gaia G before TESS, 167 visits | 0.575 ± 0.170 | 0.049 ± 0.036 | 8,022/32,768 |
| ASAS-SN g, 1,921 camera-nights | 0.467 ± 0.103 | 0.041 ± 0.028 | 78/1,024 |
| ASAS-SN V, 394 camera-nights | 0.694 ± 0.401 | −0.031 ± 0.050 | 46/64 |

After fitting only the baseline, ordinary orbit and slow light in each band, applying the early TESS pattern reduces squared residuals by 31% in Gaia G and 6% in ground g relative to a scalar modulation **refitted in each band**. This comparison uses different photons. It still assumes the same orbital ephemeris. In Gaia, 109 visits fall in one group. Dropping any group leaves a 16–36% gain. The V-band gain is only 2%.

**Established in the TESS fit, probable association with LMC X-4.** The 17.3 h term has amplitude 0.0841 ± 0.0026 in double-wave units. Its ratio to the 16.52 h term is 0.435 ± 0.018 by group deletion. Adding twenty nearby harmonics reduces the ratio to 0.410. Omitting the weaker wave and refitting the other terms on early data worsens the prediction in all 14 later sectors. **Independent confirmation is inconclusive.** Neither signed test passes. A nearby star or a response tied to how TESS measures the field is harder to rule out for this component.

## What could overturn the interpretation?

1. **Crowding and slow instrumental trends.** Three stars brighter than G = 16 lie about one TESS pixel away. Median positions of both faster waves are within 1.6″ of the target in each campaign. The weaker wave is within 4.7″, with appreciable sector scatter. The field map cannot resolve the Gaia source 1.8″ away. A variable neighbor carrying the same mixture of frequencies in higher-resolution data would overturn the association.
2. **A changing view of the disk might mimic a moving shadow.** A retrospective model of a moving illuminated patch beats an illuminated face that simply brightens and dims (0.072 vs 0.099 held-out squared error). Letting both eclipse depths vary too brings the error to 0.066, essentially tied with four free waves. The moving-shadow interpretation is **suggestive**. We cannot tell which surface emits the extra light. A 17.3 h wave alone cannot identify it.
3. **The clock might depend on photon energy.** Hard and soft X-rays can peak at different times. The timing failure is specific to hard X-rays in these campaigns. A common delay that survives whole-season deletion in new simultaneous data would change this conclusion.

[Replay the measurements](REPRODUCE.md) · [Inspect the design, controls and priority audit](JOURNAL.md). Priority remains unresolved. We claim a measured cross-check of known variability.

## External Handoff

1. Yi Chou’s timing group at National Central University could compare the five reserved phases with soft X-ray maxima.
2. The OGLE XROM team could test the signed 17.3 h projection in resolved I-band data for LMC519.11 star 7934.
3. The Swift BAT transient-monitor team could check the anomalously small dwell errors in 2018–19.
4. Several southern observatories could follow both orbital peaks in two colors through at least three complete disk cycles.
5. A repeat of the weaker wave centered on LMC X-4 would support a second changing light component. A shift to another star would identify contamination.
