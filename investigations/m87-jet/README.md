# M87’s jet · Established outward shift of the light at D West

Earlier Hubble work found that the center of a bright patch in M87’s jet nearly stopped moving by 2008. We asked where its light is brightest now, comparing images at the same approximate resolution. **The peak in Hubble’s 2026 visible-light images lies 0.15–0.17 arcseconds farther down the jet.** That is roughly **40–45 light-years on the sky in 18 years**. Webb sees two peaks there. Blurred to Hubble’s resolution, they merge near the forecast position.

**Established** describes the outward shift of the light at matched resolution. **Inconclusive** describes what moved. One traveling pattern fits the sequence better than two fixed patches trading brightness. But a new patch lighting up just ahead of the old one fits Webb’s images about as well as a traveling pattern, even using only Hubble shapes from 2022 or earlier. No particle has to outrun light. Even a single approaching disturbance can appear to do so because its later light has less distance to travel.

The distinction matters for models of how a black hole’s jet loses energy. The optical maximum did not stay put. Meyer et al. measured a light-weighted center within transferred contours, so a displaced maximum need not contradict that earlier slowdown. Using the new speed as a bulk plasma speed, or claiming a particular shock accelerated again, would go beyond these images.

![M87's jet with D West boxed, four aligned cutouts, peak positions against three forecasts, competing fixed and moving models, and the failed direction test for E.](jet.png)

*Hubble and Webb images from MAST. A shows the jet after galaxy subtraction with an asinh stretch. B uses linear intensities normalized separately in each strip. C shows selected stacks and visits. Crosses show how strongly the Webb maximum depends on smoothing. The lines apply the forecast speeds to the starting maximum. The scored predictions use the whole D West profile. D compares two endpoint shapes either held fixed or shifted, plus a third fixed location. E shows why we cannot assign a unique direction to knot E. Red denotes F814W, visible denotes F606W in E.*

## What was known

| Earlier result | Earlier measurement | What this check adds |
|---|---|---|
| Biretta, Sparks & Macchetto (1999), as quoted by [Meyer et al. (2013), Fig. 2 and Table 1](https://doi.org/10.1088/2041-8205/774/2/L21) | D West at 2.77 ± 0.98 times light speed. Meyer found 2.73 ± 0.40 in 1996, slowing to nearly zero along the jet in 2008. Their linear estimate was 5.7 ± 0.5 milliarcseconds per year (mas/yr). | From a May 2008 Hubble image to January 2026 the maximum moves +155 mas and the profile +174 mas. These test what happened later. We do not refit their acceleration. |
| [Snios et al. (2019)](https://arxiv.org/abs/1905.04330) and [Poitras et al. (2026), §6.2 and Table C1](https://arxiv.org/abs/2606.13800) | Chandra gave +9.2 ± 2.3 mas/yr for D at 2.79″, near **D East** in 2012–17. The later raw D-W estimate is +1.9 ± 1.7 in 2012–25. They warn that D Middle and West cannot be reliably tracked in X-rays. | Resolved optical D West and D East move by different amounts. Even their peak separation grows by 79 mas between the two ACS epochs. No assumption that the X-ray and optical peaks coincide. |
| [Röder et al. (2025)](https://arxiv.org/abs/2507.18716) | Webb resolved D’s three-part structure in 2024. Poitras et al. also show its 0.90 µm profile. | Register that imaging and the 2025 and 2026 observations to older Hubble data. Test the predictions recorded before the Webb analysis in our recorded commit sequence. |

Priority remains unresolved. This is a dated position comparison for a known feature. The [journal](JOURNAL.md) records earlier work, failed searches and the order of the tests.

## Measuring the shift

We selected 61 mosaics in one galaxy and could align 55. Each field is tied to a 2005 ACS image using compact sources off the jet. A third of the reference candidates, reserved by position, test the transformation. We subtract smooth galaxy light, match the resolution approximately and measure distance along position angle 290°, positive away from the nucleus. No jet feature sets the alignment. One milliarcsecond is 0.001 arcseconds.

For each proposed shift we slide the earlier image across a fixed rectangle, fitting only intensity and background for the fixed axial forecasts. **Loss** is the fraction of spatial variance left unexplained. Lower is better. The free fit also allows transverse motion. We independently locate the brightest pixel with a local quadratic fit and measure the center of the brighter light in the same rectangle. These three estimators share photons.

| D West comparison | Years apart | Shift of peak | Bright-light centroid | Free profile shift |
|---|---:|---:|---:|---:|
| WFPC2 → WFC3, 2008 → 2026, F606W | 17.81 | +166 mas | +150 mas | +181 mas |
| WFPC2 → ACS, 2008 → 2026, F606W | 17.72 | +155 | +145 | +174 |
| ACS → ACS, 2006 → 2026, F606W | 19.97 | +168 | +155 | +191 |
| ACS → WFC3, 2006 → 2026, F606W | 20.07 | +180 | +161 | +198 |
| ACS → WFC3, 2006 → 2026, F814W | 20.07 | +154 | +154 | +178 |
| WFC3 → WFC3, 2012 → 2026, ultraviolet | 13.17 | +115 | +99 | +119 |
| ACS → Webb, 2006 → 2026, 0.81 → 1.15 µm | 20.39 | +170 | +144 | +187 |

The 2026 WFC3 product corrects charge-transfer losses. The January ACS mosaic is an uncorrected DRZ product, so we give the WFC3 endpoint more weight. Their peak shifts differ by 11 mas.

At the [16.7 Mpc distance adopted by Meyer](https://arxiv.org/abs/1308.4633) (~54 million light-years), D West lies about 340 projected parsecs from the nucleus. One mas corresponds to 0.081 pc. The 2008–26 peak and profile imply about 8.7–10.2 mas/yr, or 2.3–2.7 times light speed in projection. The 57 mas structure uncertainty below alone corresponds to about 0.85 times light speed on that baseline. All conversions scale linearly with distance.

**What could go wrong?** The main uncertainty is changing shape. Injections with a different camera’s view, smooth brightness changes and imperfect alignment produce a **57 mas** rms apparent shift at stationary D West. One of 48 crosses three such scales in absolute value, and five of 48 do so somewhere among the eight regions. The 2008–26 ACS profile shifts 174 mas with a constant background but 164 mas with a sloping one. Even with identical assumptions, eight new batches of 48 give rms shifts from 43 to 63 mas (51 mas pooled). Thus the original 171 mas screen is **unstable**. We rely on the direction across estimators and cameras. These simulations cannot calibrate discovery probabilities. The shorter ultraviolet and 2016–26 baselines support the sign but fail this stand-alone threshold.

Measurement precision is better than feature identification. We allow at least 18 mas **per peak**, covering the 17 mas difference between the two 2016 cameras. The 2008 WFPC2 and 2026 ACS endpoints have 8.0 and 3.5 mas axial scatter on withheld field sources. In the comparisons from 2006 a compact object beside E shifts by at most 3.8 mas. The following cross-check changes the telescope, optics, detector and passband while sharing the early reference.

**Does the reference image matter?** We aligned each 2026 mosaic directly to 2008 without the 2005 reference, measuring the maximum before image registration. In the same visible filter, 63 field sources tied the two frames and another 33 checked them. The peak shift was +154 mas, or +148 to +161 mas across changes in background and blur. With Webb’s 2026 infrared image the direct shift ranges from +123 to +155 mas. The sign holds up better than the exact speed.

## What Webb saw

After selecting D West from the Hubble tests we [recorded predictions](https://github.com/EricHe98/astronomy-research/commit/0b2b855b7c1e7b8a116953b0092c3ae40694c3b2) for three NIRCam images. The 8.5 mas/yr rate came from the earlier Hubble decade. The table compares shifts from the 2006 F814W stack. The three losses are for zero, 5.7 and 8.5 mas/yr, in that order.

| Webb epoch | Predicted at 8.5 | Measured profile | Matched peak | Peak without extra smoothing | Forecast losses |
|---|---:|---:|---:|---:|---|
| 2024 F090W | +156 mas | +164 mas | 4.136″ | 4.214″ | 0.816 / 0.192 / 0.043 |
| 2025 F070W | +164 | +182 | 4.158″ | 4.218″ | 0.890 / 0.246 / 0.053 |
| 2026 F115W | +173 | +187 | 4.169″ | 4.227″ | 0.876 / 0.223 / 0.044 |
| 2024 F150W, additional color | +156 | +172 | 4.141″ | 4.102″ | 0.832 / 0.221 / 0.051 |

Without the extra blur, the 2024 F090W and 2026 F115W mosaics have competing maxima at 4.105/4.214″ and 4.111/4.227″. In both the downstream peak is brighter. The matched maximum in between need not correspond to a single emitter. The other 2024 color actually peaks upstream. That sensitivity is larger than a decade of the slower forecast.

All three primary matched peaks passed 4.10″, the free shifts fell within 57 mas and the faster model beat both alternatives each time. For the independent same-camera ACS comparison the losses are 0.912 / 0.273 / 0.065. These scores test fixed predictions. They cannot establish an exact speed.

## Can different patches simply take turns shining?

Yes. In a **retrospective** test we mixed the 2006 and 2026 shapes with independent nonnegative intensities in each intermediate image. Moving both shapes to the intervening date at 8.5 mas/yr cuts mean loss from 4.0% to 1.25% with ACS endpoints. But add a fixed 2016 shape and it fits almost as well as motion (1.14% vs 1.11% in the five years outside 2016–17). The extra shape buys flexibility. This counterexample defeats a unique identification of one traveling object. A resolved polarization pattern that persists as it moves would be far harder for that explanation to mimic.

Could the three-site explanation work without seeing the 2026 Hubble shape first? We tried it with **only Hubble images through 2022**. Simply reweighting those earlier shapes in place leaves 4.81% of Webb’s variance unexplained. Sliding them at 8.5 mas/yr leaves **0.91%**. Now let a copy of the 2022 shape light up at one fixed point 32 mas farther along the jet. It also leaves **0.91%**. Both fits allow three brightnesses per image. We chose the extra location using the motion forecast and tried this rival after seeing Webb. It shows how easily a new bright spot can imitate a traveling one. [All fits and limitations](JOURNAL.md#could-a-new-stationary-patch-mimic-motion-in-webb)

**The original question about E remains inconclusive.** Its two optical peaks previously moved outward at 7.2 and 9.6 mas/yr. The blended raw Chandra rate was −4.4 ± 1.4. With the 2006 red reference the stationary forecast wins every usable year, leaving 9.0% variance versus 28.6% inward and 26.1–40.5% outward. Start with the 2016 WFC3 image instead and +7.2 beats zero, 5.5% vs 7.4%. The differing baselines and evolving mixture preclude a claim of reversal. [All eight outcomes](JOURNAL.md#all-regions) and the [replay](REPRODUCE.md) include the failed checks.

## External Handoff

1. Eileen Meyer’s HSTPROMO collaborators could compare D West with their original fixed contours and the 2008 endpoint.
2. Camille Poitras and the Chandra team could test whether the optical track crosses more than one X-ray feature.
3. Jan Röder and the JWST GO-3055 team could check the NIRCam color dependence and field registration.
4. The decisive measurement is repeated resolved optical polarimetry, with the same band and off-jet reference grid.
5. A moving polarization pattern would support propagation. Brightening at fixed polarized sites would favor changing illumination.
