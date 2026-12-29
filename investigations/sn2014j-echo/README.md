# SN 2014J · A probable light echo 127 light-years from the sightline

In 2014 a star exploded in the nearby galaxy M82. Some of the flash took a detour, scattering off dust on its way to Earth. **Eleven years later, Hubble saw a bright arc where the earlier dust map predicted it.** The arc lies about 127 light-years to the side of our direct view of the explosion. That is three times as far out as the last point in the original four-epoch map.

**Probable** identification of the March 2025 arc with the earlier echo. The new measurement tests how far the same dust geometry works. It doesn't establish that the dust is one continuous sheet. The single October image failed our original coverage rule. Reinstating usable pixels reveals a weaker arc at 2.29″, a retrospective check. Separate red and ultraviolet observations also missed their detection thresholds. **Inconclusive** motion within 2025.

![Hubble difference images show the arc moving away from the central cross. March follows the nearer dust prediction. The October image has gaps. Coral and teal guides compare the two distances, with radial profiles for every late test.](echo.png)

*Read the top row from left to right. Follow the gold crescent below and left of the central cross. Each frame covers the same 6.52″ square. In B the lines predict the radius for two published dust distances. The curves in C–F measure how much brighter the arc is than the opposite side. The grey bands show the spread at each radius. A uses the original masks. D shows the retrospective correction at the same 70% coverage for target and controls. B varies Yang’s depth at fixed distance to avoid treating their shared distance scale as independent. The counts compare the strongest peak anywhere in the shaded search window.*

## What changed

The [GO 17744 team](https://www.stsci.edu/hst-program-info/download/hst/pdf/17744/) led by Stephen Lawrence obtained these images to find echoes in M82. They named this known echo as a test case. Here we use their images to check a quantitative forecast frozen before the 2025 analysis in our recorded commit sequence. **Priority unresolved.** This is a measurement of the reach of a known echo.

| Prior work | What was known | Test here |
|---|---|---|
| [Fossey and collaborators, 2014](https://vsx.aavso.org/index.php?view=detail.top&oid=359480) | Type Ia supernova, V ≈ 10.5 at its brightest | Use B maximum on 2 February 2014 as time zero. |
| [Crotts 2015, ApJL 804 L37](https://arxiv.org/abs/1409.8671) | Bright echo at ~0.6″, initially placed ~330 pc in front of the explosion | That depth predicts 2.78″ in March. The best score nearby is 0.14 versus 3.17 near the shallower prediction. |
| [Yang et al. 2017, ApJ 834, 60, Table 4](https://arxiv.org/abs/1610.02458) | 0.539″ and 0.689″ at 216 and 365 days. Four epochs out to 12.58 pc in projection give a depth of 228 ± 7 pc. | Recovered 0.53″ and 0.69″ in a wide search. The same depth predicts 2.32″ in March. We measure **2.28 ± 0.07″**. |
| [Hubble time series](https://science.nasa.gov/missions/hubble/hubble-shows-light-echo-expanding-from-exploded-star/) and [late photometry](https://arxiv.org/abs/1810.07258) | Graur’s Fig. 1 shows the advancing arc. He found no unresolved echo contaminating his central photometry. | Nine early peaks move outward to 1.36″ in December 2017. The March 2025 peak lies another 0.92″ out. |

**Why it matters.** The flash probes otherwise hard-to-map dust in a galaxy viewed nearly edge-on. A flat layer at 228 pc still predicts the bright ridge at a projected radius of 39 pc. Even a modest extrapolation of the tilt fitted to the 2015–17 sectors performs worse. Models of the dust should reproduce both the early arc and the extended ridge. Yang et al. also found diffuse echoes from dust at 100–500 pc. The 330 pc prediction fails for the **bright ridge** alone. Separate clouds at similar depths remain possible.

## What passed and what failed

| Hubble observation | Predicted radius | Peak in window | Score | Comparison sites as high | Decision |
|---|---:|---:|---:|---:|---|
| March 2025, F555W | 2.316″ | 2.276″ | 3.17 | **0/360** | All six checks pass |
| October 2025, F555W | 2.373″ | 2.353″ | 1.37 | 35/314 | Coverage failed. Numbers at a relaxed cut only. |
| October, revised pixel mask | 2.373″ | 2.293″ | 1.80 | 3/360 | Retrospective support only |
| June 2019, F814W | 1.575″ | 1.695″ | 0.83 | 40/265 | Fails at the outer edge |
| October 2024, F336W | 2.232″ | 2.112″ | 0.25 | 259/360 | Fails at the inner edge |

**The main objection is subtraction of M82 itself.** The March and 2006 images share almost exactly the same camera angle. A stationary structure or detector residual could look like an arc. The telescope placed the galaxy on different pixels. More importantly, using a December 2017 WFC3 image taken at a different angle in place of the 2006 ACS template gives **2.246″, 0/337** as high. Two disjoint pairs of March and pre-explosion exposures each beat all their field controls. They share the same camera, sky and observing dates, and disagree by 0.10″ on the peak. This limits the precision.

**Is the arc actually bright, or is the opposite side dark?** We tried a second measurement that ignores the opposite side. Compare the arc to strips just inside and outside it, and fit the background beyond all comparison sites. The ridge still peaks at 2.28″ and exceeds all 360 field controls. With stricter bad-pixel masks it peaks at 2.30″. Using the original method, the strongest signal in the March search window in any of nine earlier visits was 0.88, against 3.17 in March. This makes a persistent ridge in the galaxy less likely. The checks share March’s exposures.

**October is sensitive to which pixels we keep.** Only 71 of 110 directions survived at the worst radius, below the required 77. Even accepting 66 after inspection, the peak misses the field cut. The original reduction discarded even stable hot and warm pixels corrected by calibration. Keeping those in the October and 2006 frames restores at least 100/110 directions. The peak beats the opposite side (0.22) and the 330 pc window (0.38), but the mask choice came after inspection. Its +0.017″ shift from March is too small to resolve a predicted +0.056″ advance. In a direct October-minus-March comparison with the revised mask, 84/360 displaced sites score as high. The direct and indirect checks share one exposure.

**Neither other color confirms the echo.** These predictions used the March result, recorded before opening each band. Different wavelengths can give very different signals from a heavily reddened flash. At a peak brightness of 2 in the units below, only 80/132 broken red arcs and 152/180 broken ultraviolet arcs pass the field cut. Neither null sets a model-independent dust limit.

## Methods and physical scale

We register individual calibrated Hubble exposures on galaxy structure outside the search, reject flagged pixels, stack by exposure time and fit the reference brightness, sky gradient and a blur correction in a surrounding annulus. The early supernova fixes the center. At each radius we take the median of 110 paired differences between position angles 60.5°–169.5° east of north and their opposites. Scores approximate differential surface brightness in 10⁻¹⁸ erg s⁻¹ cm⁻² Å⁻¹ arcsec⁻². The local normalization absorbs most differences in pixel area. We apply no separate pixel-area map and ACS and WFC3 F555W transmission differs, so color-dependent galaxy residuals can remain. Symmetric echo light cancels. This measures the bright arc rather than the total echo luminosity.

The search moves ±0.12″ in 0.01″ steps about each forecast. We repeat the whole search at 360 displaced positions, counting only sites meeting the coverage rule. With one added to both numerator and denominator the March rank is 1/361. The sites overlap, so this is a local comparison, not a false-alarm probability. A much wider 0.36–3.15″ search gives 2.29″ with 2/360 as high. All five sectors are positive at the primary peak. Their local radii miss the flat 228 pc, fitted tilted and 330 pc forecasts by 0.035″, 0.119″ and 0.496″ RMS respectively. The fitted plane changes depth by −1.19 pc per pc eastward, a tilt of about 50°. This tests an extrapolation from bright patches, without establishing a physical sheet. Sectors share structure and are not independent experiments.

| Physical quantity | Estimate and limiting assumption |
|---|---|
| Distance to M82 | Adopt 3.53 ± 0.04 Mpc, about 11.5 million light-years, as in Yang et al. |
| Projected radius in March | **38.9 ± 1.3 pc** (127 ± 4 light-years). Includes the distance scale and a conservative split-image allowance. |
| Effective foreground depth | **220 ± 15 pc** (~720 ± 50 light-years). For projected radius R and delay t, z = [R² − (ct)²]/(2ct). The terms are ~14 pc from the radius, 5 pc from distance and ~2 pc for a 30-day shift of the effective flash date, combined in quadrature. |
| Apparent sweep since December 2017 | About 16 pc in 7.3 years, roughly seven times light speed in projection. Different parcels of dust light up in succession. Neither matter nor a message travels along the arc that fast. |

The ±0.07″ working uncertainty uses the disjoint peak difference divided by √2, larger than the planned 0.04″ minimum and the 0.024″ sector scatter. These are error scales, not calibrated confidence intervals. The finite depth and patchiness of the dust can move a brightness peak away from any single physical surface.

[Observing log, forecasts and failed checks](JOURNAL.md) · [Offline replay and archive retrieval](REPRODUCE.md) · [Exposure ledger](exposures.json)

## External Handoff

1. Stephen Lawrence and Charlotte Wood’s GO 17744 team could compare the March ridge with their independent M82 subtraction.
2. Yi Yang and collaborators could test the five sector radii against their three-dimensional scattering model.
3. A deep F555W visit at a different roll around 1 February 2028 would test 2.55 ± 0.08″ for the March layer versus 3.12″ for 330 pc (±0.04″ from M82 distance alone).
4. Multiple dithered exposures should cover both the predicted arc and its opposite. A ridge fixed near 2.28″ would favor a stationary residual.
5. A shifted ridge would support continuing illumination. A disappearance at adequate depth would challenge uniform dust coverage.
