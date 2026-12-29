# Gaia16aye · Two foreground stars bent a giant’s light just as its brightenings predicted

A distant giant in Cygnus brightened five times as two stars passed in front of it. Their gravity made several images of the giant, too close together for Gaia to see separately. As some images grew brighter, **the center of the light should have moved**. In 2020, [Wyrzykowski and colleagues](https://doi.org/10.1051/0004-6361/201935097) published the orbit and predicted that motion. [ESA/Gaia DPAC, Rybicki and Wyrzykowski](https://www.cosmos.esa.int/web/gaia/iow_20210924) already showed the astrometric signal in September 2021. **What can we now check?** Anyone can replay the public DR4 measurements visit by visit, let the changing balance of light mimic the motion, and predict where a camera should find the foreground stars.

**Established · The position shifts follow the predicted pattern.** The characteristic angle of the bending is **3.16 ± 0.37 milliarcseconds** from 112 Gaia visits. The original estimate from brightness and stellar size was **3.04 ± 0.24**. At the original scale, the complete prediction misses the positions by just 0.12 milliarcsecond RMS after ordinary stellar motion is removed. The hardest alternative is that the center moved simply because one of two unresolved sources brightened. Even letting their relative positions and motions float freely leaves the predicted bending signal.

**Try hiding the brightest part.** Fit the system’s ordinary sky motion using only the 95 visits when the published orbit predicts less than a doubling of the giant’s light. Now predict the positions on the other 17 visits. The binary misses by **0.12 milliarcsecond** on average (RMS), compared with **1.52** if only the balance of light changes. We chose this split after seeing the result. It checks how the prediction works on the original observations.

**Probable · The foreground pair together weigh about as much as the Sun.** The new scale implies **0.97 ± 0.12 solar masses** given the light-curve orbit and parallax. This is a check using a different observable. Gaia contributed brightness data to the earlier solution too. The orbit, its distance assumptions and light from the foreground stars remain part of the inference. A single October 2016 visit supplies 24% of the weight. Removing its whole observing group leaves the result intact.

**An observing consequence.** The original discussion anticipated about 50 milliarcseconds of separation in 2021. Earth's motion matters when extending the short event into other years. The published parameters themselves give about **22** in August 2021 after that correction. The updated prediction reaches **53** (working range **46–60**) in August 2027. Look southwest of the giant. For a camera that sees the pair as one spot, the predicted separation of the two bright spots is about **51–53 mas**, depending on how we link the bending angle to the orbit.

![A model of five unresolved images, 112 measured versus predicted scan shifts, a single-lens brightness failure and a separation forecast including Earth’s motion.](lensing.png)

*One milliarcsecond (mas) is 1/3,600,000 of a degree.* A shows model images on 27 September 2016, with marker size indicating their relative brightness. B removes the same 11 fitted motion and blending terms from both axes. Only 30% of the original weighted squared prediction survives. The 21 October prediction changes from −0.32 mas raw to −1.91 mas relative to that fitted motion. Bars are individual working errors before this projection, so the points are correlated. The line is the earlier angular scale. The extreme point is 21 October. C shows all 25 visits in the displayed interval, including overlapping scans. Brightness errors are smaller than the markers. The red crosses are the maximum magnification at each date for the best position-only single lens we found. D gives a sensitivity range for the pair's center of mass relative to the unlensed giant. The 2021 diamond marks a published estimate, **not an observation**.

## What changed

| Prior work | Earlier result | Test here |
|---|---|---|
| [Gaia Science Alerts](https://gsaweb.ast.cam.ac.uk/alerts/alert/Gaia16aye/) and the ground follow-up network | Alert on 9 August 2016, four crossings of high-magnification boundaries and a fifth brightening. | Public positions from October 2014 to January 2020. Two peak visits with alert photometry lack usable position geometry. |
| [Wyrzykowski et al. 2020](https://arxiv.org/abs/1901.07281), Tables 5–6 and Fig. 10 | Predicted the motion of the source images alone. Binary period 2.88 ± 0.05 yr, eccentricity 0.30 ± 0.03, inclination 65.5 ± 0.7°. | Include the two luminous foreground stars and project into each Gaia scan. Even the rounded orbit with the paper's ~25% foreground light works at the original scale (χ² 34.38 for 107 degrees of freedom). |
| [ESA/Gaia DPAC, 24 September 2021](https://www.cosmos.esa.int/web/gaia/iow_20210924), [Rybicki’s presentation, slide 24](https://conference.ipac.caltech.edu/romantimedomain/pdfs/session4_Rybicki.pdf#page=24) | Cycle 3 astrometry already showed motion on the ~3 mas scale. | An open 112-visit test against flexible blending, plus an Earth-corrected prediction of 21.8 mas separation for August 2021 from the published orbit. |
| [Bachelet et al. 2024](https://doi.org/10.3847/1538-3881/ad4862), Table 2 | Stellar models and published observables gave 0.97 ± 0.13 solar masses at 759 ± 92 pc. | A consistent scale from the image motion without adopting their mass. |
| [Gaia DR4, §6.2](https://doi.org/10.1051/0004-6361/202663049), event 0060, and [James 2026](https://doi.org/10.5281/zenodo.24812458) | The one-star fit gave 1.769 ± 0.069 mas, just 58% of the earlier value. Reduced χ² was 83.24 for brightness and 65.13 for position. The team excluded it from the mass sample. | A single lens **and** omitted astrometric blending can bias the scale. [Pucek et al.](https://arxiv.org/abs/2611.40017) show how blending alone biases recovery low. Our fit changes both assumptions and cannot apportion the shortfall. Our error model differs from the catalog's. Compare models within the rows below. |

The object and its binary interpretation were already known. **Priority for the positional test remains unresolved.** The [search record](JOURNAL.md#priority-and-history) includes recent preprints and public analyses.

## How the comparison works

**Forecast chronology.** In our recorded commit sequence the [question](https://github.com/EricHe98/astronomy-research/commit/10792c7) and [forecast and control tests](https://github.com/EricHe98/astronomy-research/commit/92a4c68) precede the reported position residuals. The public cache included positions, so independent blinding cannot be certified. The DR4 failure summary was known. We propagated the published Kepler orbit, subtracted Earth's position and linear motion at the reference date and included Gaia's actual displacement. Solving the two-mass lens equation gives three or five images. Weight each by its magnification, subtract the unlensed source position and dilute by the instantaneous source fraction. The resulting deflection per unit Einstein radius predicts one signed number along each scan.

**Account for blended light.** We refined the rounded trajectory with 417 ground measurements and used Gaia brightness to estimate the baseline foreground share (22%). For the full prediction, allow the light balance to shift between the giant and the foreground pair and let the pair's own center of light orbit. The primary test is more permissive. Fit position, proper motion and annual parallax, a second copy of those five terms weighted by the changing light balance and one free coefficient for the pair's orbital light motion. Compare that fit with one extra number multiplying the predicted gravitational deflection. No angle or timing search enters this test.

**Can we see the foreground stars themselves?** On 89 visits with matching detector settings, both colors and no crowding record, the constant share of the unmagnified light is 22% in blue and 23% in red. The giant and the constant light have nearly the same apparent color. The spectra cannot tell us which star emitted the constant light or verify the predicted velocity orbit. [Color and velocity checks](JOURNAL.md#what-survives-in-color)

**Measure once per visit.** Of 119 visits, seven lacked the required parallax factors. All remaining visits supplied at least four usable detector readings. Use their median and add 0.20 mas in quadrature to the visit uncertainty. The extra allowance is conservative. With it, the primary fit gives χ² 26.68 for 100 degrees of freedom. Without it, the result is 3.15 mas and χ² 105.59 for 100 degrees of freedom. A single 1,202 mas detector outlier makes no material difference. Excluding it gives 3.158 mas. The table gives weighted squared residuals with the allowance. Lower is better. Degrees of freedom count fitted position parameters, conditional on the light model. Search rows are nominal and do not correct for choosing a frequency or trajectory.

| Competing explanation | χ² | Parameters / degrees of freedom | What was allowed |
|---|---:|---:|---|
| Ordinary motion | 864.37 | 5 / 107 | Five astrometric terms |
| Changing blend | 397.31 | 11 / 101 | Eleven terms as above |
| Blend and an unrelated circular orbit | 267.27 | 16 / 96 | Best of 1,801 frequencies over 10–4,000 days, free projected ellipse |
| Blend and one lens on the published center-of-mass track | 258.86 | 12 / 100 | Free single-lens amplitude |
| Blend and an independently optimized single lens | 51.23 | 17 / 95 | Free path, timescale, parallax and amplitude. Retrospective search, no brightness penalty |
| Blend and the binary at 3.04 mas | **27.20** | 11 / 101 | Precomputed image deflection, fixed scale |
| Blend and the binary with free scale | **26.68** | 12 / 100 | 3.16 mas. Improvement of 370.63 over blend alone |
| Complete physical forecast at 3.04 mas | **29.50** | 5 / 107 | Only the five ordinary astrometric terms fitted, including baseline parallax |

**Why one star still fails.** The most competitive single lens needs a 34-day timescale and 10.5 mas angle. At the September visit in A, even if all the light came from the source, that trajectory allows only **1.07 times** the normal light. Gaia measured **5.43 times**. A stationary luminous neighbor makes this worse. An optimized single lens was a retrospective challenge, so its score is a search result, not an exact likelihood ratio.

**Uncertainty and controls.** The formal 0.16 mas error increases to 0.21 over 18 observing campaigns. We use the larger 0.30 mas scatter of 48 nearby comparison stars, including the worst outliers. Allowing 15–30% foreground light moves the result to 3.01–3.36 mas. Combining those sensitivities with scan, color and trajectory changes gives the working ±0.37 mas, not a calibrated confidence interval. None of the 48 stars reached the signed improvement threshold of 25. All 48 recovered an injected 3.04 mas signal. These controls measure ordinary field behavior. They cannot reproduce every color change of this particular event.

## Physical interpretation and a direct test

| Quantity | Earlier solution | Position-based check or prediction |
|---|---:|---:|
| Angular Einstein radius | 3.04 ± 0.24 mas | 3.16 ± 0.37 mas |
| Giant's angular radius | 9.2 ± 0.7 microarcseconds | 9.6 ± 1.1 from the light-curve radius ratio |
| Two stellar masses | 0.57 + 0.36 solar | About 0.60 + 0.38 solar, correlated through the same angular scale |
| Lens distance | 780 ± 60 pc | About 760 ± 90 pc (2,500 ± 300 light-years) |
| Relative motion in the event frame | 10.1 ± 0.8 mas/yr | 10.4 ± 1.2 mas/yr |
| Long-term motion relative to the Sun | 4.72 mas/yr from rounded inputs | About 5.0 ± 0.6 mas/yr toward position angle 225°, east of north |

In general relativity, mass in solar units is the angle in mas divided by 8.144 times the microlensing parallax (0.398 in our trajectory). The product of the angle and that parallax gives a relative parallax of 1.26 mas. Add the assumed source parallax of 0.067 mas to estimate the lens distance. The division of mass uses the photometric mass ratio of 0.635. We fitted the angle multiplying the bending signal while keeping the stars on the light-curve orbit. This does not remeasure the orbit. When the same angle also sets the gravity in the orbital calculation, a [local sensitivity fit](JOURNAL.md#what-a-camera-would-see) gives 3.04 mas and a comparably good fit. These are conditional quantities. The data give only a small improvement for orbital motion of the **foreground light itself** (Δχ² 2.66). They do not separately weigh the two stars.

[The reference-frame conversion](https://arxiv.org/abs/1408.0797) adds Earth's projected velocity times the relative parallax to the lens-minus-source velocity at the event. In this direction Earth's contribution cancels much of the north–south motion. Applying the same correction even to the original numbers changes the imaging forecast.

| 15 August | Earlier orbit propagated with Earth's motion | Updated separation and sensitivity range |
|---|---:|---:|
| 2021 | 21.8 mas | 23 (20–26) mas |
| 2027 | 50.1 mas | 53 (46–60) mas |
| 2028 | 54.8 mas | 58 (50–65) mas |
| 2030 | 64.3 mas | 68 (59–76) mas |

**What could overturn this?** A centroid bias tied to both brightness and scan direction could mimic motion. Allowing color, brightness and scan harmonics still gives 3.08–3.12 mas. Removing every five-image visit gives 3.23 mas. A different binary trajectory might agree too. Holding the binary fixed at its reference configuration worsens χ² to 92.25, yet slowing the orbit by 5% gives 27.02. The positions support the predicted pattern much more strongly than they constrain the precise orbit. Resolved imaging far from the predicted location, at demonstrated sensitivity to the foreground stars, would challenge the trajectory or light assignment.

[Analysis record](JOURNAL.md) · [Offline replay](REPRODUCE.md) · [Visit measurements](visits.csv)

## External Handoff

1. Łukasz Wyrzykowski and the Warsaw University Observatory microlensing team could compare the scan residuals with their unrounded solution.
2. The Gaia DPAC microlensing team could test the reduction and calibration around the missing November 2016 peak.
3. A Keck/NIRC2 adaptive-optics team could search 37 mas south and 38 mas west of the giant in August 2027.
4. Test contrast with injected pairs. The two foreground stars together are ~1.4 mag fainter in G. Search ~53 mas from the giant or ~41 mas from the unresolved G photocenter in 2027. Recompute the light ratio for infrared imaging.
5. Repeat in the same season to test the predicted ~5 mas yearly movement. A substantially faster separation would challenge the frame conversion or model.
