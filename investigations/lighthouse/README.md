# The Lighthouse pulsar's X-ray filament kept its bend for a decade

A fast-moving neutron star lights up a curved streak more than 30 light-years long. One explanation was a stream of particles fired in a slowly turning direction, like water from a rotating sprinkler. That idea makes a testable prediction. **The bend should move sideways. In two separate sets of Chandra images, it stayed in almost exactly the same place.**

**Established in these images.** At a point about 25 projected light-years out, the rotating models predict shifts of **15–33 arcseconds**. We measure **+0.3 ± 2.5** and **+1.0 ± 2.4 arcseconds**. The quoted errors include allowances for changing shape and telescope alignment. A second X-ray telescope, XMM-Newton, independently locates the early ridge within about 3 arcseconds of the later Chandra measurements across the seven sections.

**Probable interpretation.** A persistent path dominates the X-ray light. Fast particles could keep streaming through the same magnetic channel or a standing bend in a jet. Which one is **inconclusive**. We tracked a brightness pattern, and individual particles could still move close to light speed. Several overlapping strands could hide a fainter moving one.

![Two X-ray images of the same curved filament with observed shifts near zero, 16 turning forecasts, and the faint section where they diverge.](ridge.png)

*Follow the cyan line from the first image into the second. Gold shows where the closest turning forecast puts the same ridge. The left panels share a nominal exposure scale. Detector sensitivity has changed, so compare positions only. At upper right the points are offset slightly along the horizontal axis for clarity. At lower right the two epochs have separate normalizations. The dashed curve shifts the early shape by the closest first-test forecast. [Numerical data](motion.csv) · [Replay](REPRODUCE.md) · [Design and challenges](JOURNAL.md)*

## What changed since the original images?

| Prior work | Earlier result | What a decade adds |
|---|---|---|
| [Pavan et al. 2014](https://arxiv.org/abs/1309.6792), Fig. 6 | The 2012 image fit a cone turning once in ~66 years, inclined 50° to our line of sight. Kinks were also possible. | A turning launch direction would advance 54–59° between our images. Even the most favorable of the tested projections misses. |
| [Pavan et al. 2016](https://arxiv.org/abs/1511.01944) | In 2014 a 60-year model at 38° left substantial residuals. Other threads were already visible. | Test **change** from the observed ridge, allowing the original shape to be imperfect. The 60-year prescription also predicts large shifts. |
| [Klingler et al. 2023](https://arxiv.org/abs/2212.03952), [Dinsmore & Romani 2026](https://doi.org/10.3847/1538-4357/ae48eb) | Hard X-rays trace energetic particles. The pulsar moves (−25, −21) milliarcseconds per year. | The pulsar moves ~0.36″ in eleven years. A sky-fixed reference gives the same verdict as a pulsar-centered reference. |
| [Dinsmore et al. 2026](https://doi.org/10.3847/1538-4357/ae64f3) | IXPE found 55 ± 18% filament polarization with an inferred magnetic field along the filament. | Consistent with particles following an ordered field. IXPE used Chandra spatial templates and did not measure the ridge motion. |

The contribution here is a time test of a specific old picture, alongside existing evidence for magnetic guidance. **Priority unresolved.** We do not claim discovery of the filament or of the magnetic interpretation.

## The measurement

We split the 2014 observations by whole visit. Each early image defines a forecast without using later images. Seven 30″ sections cover 90–300″ along position angle 301° east of north. Positive shifts point toward increasing position angle. Each pair uses different photons on **both** sides. They share Chandra calibration and the same sky.

| Chandra comparison | Early → late exposure | Interval | Largest absolute shift among seven | Cost for no shift | Lowest turning cost |
|---|---:|---:|---:|---:|---:|
| A · one visit → seven in 2024 | 116 → 155 ks | 9.96 yr | 1.11″ | 0.57 | 164.72 |
| B · four other visits → fifteen in 2025–Jan 2026 | 131 → 296 ks | 10.81 yr | 1.03″ | 0.61 | 182.18 |

| Along axis | A shift ± working error | A turning range | B shift ± working error | B turning range |
|---:|---:|---:|---:|---:|
| 105 | +1.01 ± 2.29 | −13.2 to +5.8 | +0.39 ± 2.27 | −14.3 to +5.6 |
| 135 | +0.46 ± 2.31 | −5.7 to +10.9 | −0.69 ± 2.29 | −7.1 to +10.8 |
| 165 | +1.11 ± 2.29 | +4.5 to +21.0 | +0.13 ± 2.28 | +4.4 to +21.2 |
| 195 | −0.39 ± 2.30 | +12.8 to +25.1 | +0.67 ± 2.28 | +13.4 to +27.1 |
| 225 | +0.31 ± 2.49 | +14.8 to +30.9 | +1.03 ± 2.38 | +16.7 to +32.9 |
| 255 | −0.30 ± 2.31 | +5.5 to +35.0 | +0.92 ± 2.29 | +6.5 to +37.7 |
| 285 | −0.14 ± 2.33 | −4.0 to +37.0 | +0.75 ± 2.34 | −3.8 to +40.4 |

All entries in the second table are arcseconds. Ranges cover 16 reconstructions of the published scenarios. They are model spreads. **1.11″ is the largest point estimate**, with no implication of a 1.11″ upper bound.

### Physical scale

| Quantity | Value and assumption |
|---|---|
| Pulsar | PSR J1101−6101 in IGR J11014−6103. [Halpern et al. 2014](https://arxiv.org/abs/1410.2332) measured a 62.8 ms spin and estimated a spin-down power of 1.36 × 10³⁶ erg/s. |
| Distance | Assumed 7 kpc (~22,800 light-years), also tested 6.3 kpc. No precise geometric distance here. |
| Projected section at 225″ | 7.64 pc or 24.9 light-years at 7 kpc. The measured shifts correspond to 0.011 ± 0.085 and 0.035 ± 0.081 pc across the filament. |
| Apparent transverse speed at that location | +0.003 ± 0.028 and +0.011 ± 0.024 times light speed, conditional on identifying the same pattern. A 20″ sweep in ten years would be ~0.22 times light speed. |
| Ejection model | Particle speed 0.8 times light speed, cone half-angle 4.5°. A stationary pattern places no such limit on the particle speed. |

### Methods and error budget

1. Register each image on the pulsar. Bin 1–7 keV events at 1″, correct for the fraction of detector area exposed during telescope dither and mask four compact features. Estimate the background beyond ±60″. Cross-correlate the early transverse excess within ±45″ against the later profile, with 2.5″ Gaussian smoothing, lags through ±42″ and parabolic peak interpolation.
2. Fit axis and phase to early peaks with 3″ shape allowance. Project straight trajectories launched around the cone at the two published periods and inclinations. Include both rotation senses, two distances and direct versus light-travel-time projections. Add each predicted **difference** to the actual early ridge. This reconstructs the kinematics from the papers. Their original fitted images and launch phases are unavailable here.
3. Cost is the sum of squared displacement residuals weighted by inverse covariance. Use 512 Poisson resamples per pair (0.41–1.10″), add 2″ independently per section and 1″ shared pointing error in quadrature. Real near-contemporaneous splits give up to 1.59″. The costs favoring a stationary ridge are unusually small because the allowances are generous. Treat the differences as comparative scores. We required ≥4 qualifying sections and a cost advantage ≥9 in **both** tests. All seven qualified in each.
4. In the recorded commit sequence, the forecasts preceded the first measurement and its result preceded the reserve comparison. The MAXI J1820+070 benchmark needed an amended bipolar search. On each early filament, simulations distinguished 256/256 stationary cases and 512/512 turning cases. These tests share early structure. XMM-Newton is a retrospective check with a separate early telescope and the same late Chandra data.

### What could reverse the conclusion?

**1. A different strand dominates.** The method follows the bright profile. Translating half of that profile while leaving half in place fits much worse than holding it still. A weak strand could turn, or several strands could trade brightness. An independently traced moving strand carrying most of the emission would challenge this interpretation.

**2. Projection or pointing hides the movement.** Letting axis and phase vary over acceptable early fits leaves a cost advantage of at least 129 in each comparison. A free tilt plus translation can erase the advantage, but the fit then needs about 8° of tilt and 11″ of translation. Field peaks favor rotations of 0.10° and 0.05°. Doubling both error allowances still leaves advantages of 44 and 47.

**3. The physics lies outside the two models.** The test cannot exclude a slower turn, a different cone, a confined jet, a standing kink or motion mostly along the filament. A fit that reproduces the early image **and** the later ridge with a physically specified moving pattern would reopen the question.

## External Handoff

1. Oleg Kargaltsev and the Chandra program 25500121 team could check the late-2026 visits once public.
2. Lucia Pavan and collaborators could propagate their original model including brightness and overlapping strands.
3. Jack Dinsmore and Roger Romani could test for motion along the field inferred from IXPE.
4. At 225″ from the pulsar the late-2026 test predicts ~0″ for persistence versus +20–36″ for the reconstructed turns, relative to 2014.
5. Separating the strands would show whether a faint moving component can coexist with the persistent bright ridge.
