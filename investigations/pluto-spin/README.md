# Pluto’s moon Nix brightened on cue years later

**Probable across 2010–19.** Nix is only about 48 kilometres long. To Hubble it looks like a dot. As the moon turns, it usually shows us its broad side twice, so its brightness can tell us which way it faces. A simple wave fitted to images from 2010 through 2015 predicted brighter and fainter views in 2018 and 2019, up to **1,510 brightness cycles later**. The fitted interval between bright views was about **21 hours 55 minutes**. The forecast for Hydra, Pluto’s other large outer moon, helped less.

**Inconclusive for wobble.** A model in which the spin axis slowly sweeps out a cone fit Nix much better at first, then did much worse on the two reserved Hubble seasons. Webb saw a different story on just three dates in 2022. Those data favor a *revised* wobble model, mostly in one filter. We cannot tell how fast either axis moves, whether the spin stayed perfectly regular, or how many turns passed without a slip.

**Why it matters.** A spinning moon can change how bright it gets while keeping roughly the same beat. That distinction matters when using flickers to reconstruct how Pluto and Charon tug on these small, irregular bodies. The timing test gives future shape models something concrete to beat.

![Nix and Hydra in Hubble imaging. A simple clock tracks Nix’s later brightness. A fitted wobble misses it. In a Webb filter three later observations favor the revised wobble.](clocks.png)

*A* shows a measured Hubble stack on 23 April 2018, north up. Pluto saturates the detector. *B–C* compare later measurements with predictions, aligning the yearly mean brightness only. Crosses show each wobble prediction at that exposure group’s time. *D* also allows a yearly illumination slope. Positive scores mean the model did better than sunlight alone. *E* shows timing residuals relative to the 2010–15 clock, conditional on that fit. *F* is the most influential Webb band, selected for illustration after comparison. The other three are included below.

## What was known

| Prior work | Prior result | This test |
|---|---|---|
| [Showalter & Hamilton (2015)](https://doi.org/10.1038/nature14469) | Interpreted irregular Hubble brightness as chaotic rotation | The later seasons test predictability over years. They cannot distinguish long-term chaos from regular motion. |
| [Weaver et al. (2016), Table 2 and Fig. 2](https://arxiv.org/abs/1604.05366) | New Horizons found two maxima per rotation and rapid spins in 2015 | Search 2015 independently, then use a declared ±3% neighborhood for the precision fits. |
| [Porter et al. (2019)](https://www.hou.usra.edu/meetings/plutosystem2019/pdf/7038.pdf) | Resolved shapes and approximate tilts of 125° and 64° | Test projected ellipsoids, including the opposite Hydra pole sense. Both moons depart from ideal ellipsoids. |
| [Showalter et al. (2019)](https://www.hou.usra.edu/meetings/plutosystem2019/pdf/7052.pdf) | Already saw year-to-year amplitude changes in overlapping images and attributed them to pole precession | No numerical solution in that abstract to replay. We test our own explicit extrapolations. **Priority unresolved.** |

| Physical quantity | Nix | Hydra |
|---|---:|---:|
| Approximate dimensions, Porter et al. | 48 × 32 × 30 km | 51 × 37 × 21 km |
| Orbital period around the central pair, Weaver et al. | 24.85463 d | 38.20177 d |
| Spacecraft rotation period | 1.829 ± 0.009 d | 0.4295 ± 0.0008 d |
| Hubble brightness interval, through 2019 | ≈21 h 55 min | ≈5 h 09 min |
| Twice that interval, simple wave with several apertures and offsets | 1.82615–1.82626 d | 0.4295659–0.4295666 d |
| Through-2019 simple wave, peak to peak | 0.290 mag | 0.167 mag |

The last two rows describe the view from near Earth, about 31–35 times the Earth–Sun distance away. The two-cycle periods depend on viewing geometry, the cycle count and the brightness model. Even within one cycle count, allow about 0.00006 d (5 s) and 0.000002 d (0.17 s) of fitting uncertainty in addition to the model spread. These are local scales. They do not cover a wrong alias or predict accumulated phase indefinitely.

## Methods and the direct forecast

We measured both moons on **947 WFC3 images**, using Pluto for pointing and Charon as a separate check. We used light-travel-corrected times, corrected the flux for distance from Earth and the Sun, and modeled the extra brightness when sunlight comes almost straight from behind the observer. The fit uses a constant, a linear term in solar phase angle α in degrees and log(α + 0.06). This last term matters near opposition.

In 2015 the blind search recovered Hydra's clock, while Nix's strongest peak implied 2.00063 d per pair of maxima. That missed. We used the spacecraft periods to restrict all subsequent fits. We did not supply a phase. The table gives sums of squared magnitude errors divided by squared working errors, with no adjustment in the test seasons. Smaller is better. The [first predictions](forecast1.csv) use only the 2010–15 Hubble measurements. We evaluated their parameters at the mean times of accepted images.

| Model | Nix 2018 | Nix 2019 | Nix total | Hydra 2018 | Hydra 2019 | Hydra total |
|---|---:|---:|---:|---:|---:|---:|
| Sunlight alone, fit separately to earlier data | 52.13 | 24.45 | 76.58 | 9.99 | 14.33 | 24.33 |
| Repeating wave | 29.13 | 5.15 | **34.28** | 6.67 | 7.94 | **14.61** |
| Fixed pole, changing view | 36.33 | 2.77 | 39.10 | 6.73 | 9.74 | 16.46 |
| Precessing pole | 162.18 | 13.95 | 176.12 | 6.04 | 13.28 | 19.32 |

The precession test required improvement in both years and at least nine units combined. Neither moon passed. On Nix the precessing model still loses 59.43 to 6.84 after correcting each year's mean. On Hydra that comparison is nearly tied, 8.88 to 8.95. The early fit is unstable. Reversing the preferred direction of Nix's wobble costs only 4.86 on the training data.

### Did we really predict the timing?

To isolate rotation, subtract the training illumination law and allow each later season its own offset and linear correction in α. Use exactly the predicted phase and amplitude. Compare this with the same correction and no rotation. The error floor is 0.075 mag per visit. A separate fit measures how much of the predicted wave is present, where 1 means the full amplitude.

| 2018–19 test | Nix | Hydra |
|---|---:|---:|
| Accepted visits in each season | 12 + 7 | 12 + 10 |
| Improvement, 2018 + 2019 | 24.94 + 4.44 | 2.16 + 2.39 |
| Fitted scale ± working error | **0.97 ± 0.18** | 0.73 ± 0.32 |
| As large a projection in 32,768 draws of earlier visit residuals, real modulation included | 10 | 860 |
| Alternate illumination law, linear only, improvement | 25.62 | −1.79 |
| Drop measurements within 0.25° of opposition | 17.44 | 2.58 |

**Probable for Nix, suggestive for Hydra.** On 18 shared visits, subtracting one moon’s magnitude from the other cancels a common camera drift. Including both forecasts lowers the cost from 15.00 to 4.42. Nix still has scale 0.79 ± 0.28. No shifted control with adequate coverage did as well as the real positions. The [journal](JOURNAL.md) gives the failures and search counts.

The harder rival is the right frequency returning with a changed phase. Allow one arbitrary common phase reset. About **10%** of shifts for Nix and **7%** for Hydra score at least as well as the forecast. The forecasts carry useful information. They do not establish unbroken phase.

## Where the simple clock stops working

In our recorded commit sequence, the [refit through 2019](forecast2.csv) and [other-camera predictions](extra.csv) precede inspection of the 2007, 2022 and 2025 images. Each band gets a brightness offset. Each row tests a different epoch.

| Independent check | Nix | Hydra |
|---|---|---|
| Hubble WFPC2, 14 dates in 2007 | Simple wave improves the score by 3.55 | Improves by 3.84 |
| Webb NIRCam, 3 dates in October 2022 | Simple wave **worsens** it by 2.45. Revised wobble improves it by 6.52, including 6.20 from F090W alone. | Simple wave improves it by 2.48 |
| Hubble WFC3, 3 dates in 2025 | Only two usable dates, almost identical predicted rotational brightness | All three compatible, improvement 1.39 |

These are weak checks individually. Webb’s four filters share the same three dates. Even a competing simple wave for Nix (1.83080 d per two maxima) gains 5.61 there, almost as much as the revised wobble. It fit the earlier Hubble data much worse (530.05 vs 384.91), so we keep the original choice. The revised Nix model predicts an axis circuit in about 8.4 years, compared with roughly 6.2 years in the original fit with the opposite sense. **Inconclusive** for precession. A shape model constrained by resolved images, tested over well-separated new rotation phases, could distinguish a real change of aspect from surface markings and changing illumination.

[Reproduce the analysis](REPRODUCE.md) · [Selection, prior work and objections](JOURNAL.md) · [Visit measurements and forecasts](visits.csv) · [Hubble roster](frames.csv) · [Other cameras](independent.csv)

## External Handoff

1. Mark Showalter and the SETI Institute Pluto team could compare the two dated forecasts with their 2019 pole solution.
2. Simon Porter and the Southwest Research Institute New Horizons team could test the resolved Nix shape and Hydra pole.
3. A useful check would cover several predicted broad-side and end-on views in a single optical band away from opposition.
4. Repeat in a second season with similar illumination and publish individual times, fluxes, comparison sources and rejection flags.
5. A repeating phase with changing amplitude would support aspect evolution. Persistent timing slips would require a different clock.
