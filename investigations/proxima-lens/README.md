# Proxima Centauri · tracing the star behind our nearest neighbor

**Established motion, inconclusive mass.** In 2016 Proxima passed so close to a faint star on the sky that its gravity should have shifted the star’s apparent position by about 1.4 milliarcseconds. The faint star itself moved **44 milliarcseconds** over Hubble’s five years of observations. To weigh Proxima we have to subtract that much larger movement and see what is left.

Hubble and Gaia agree that the background star moves **7.9 milliarcseconds west and 2.5 south each year**. Even three pairs of Hubble visits a year apart, with the camera pointing the same way each time, give nearly the same answer. This supplies a measured path for a new analysis of [Zurlo et al.’s gravitational mass](https://doi.org/10.1093/mnras/sty1805).

**What stops a new weighing?** Proxima’s light spilled over the background star in every long Hubble exposure at closest approach. At the next closest visit the displacement is comparable to the measurement uncertainty. In the ground-based data, changing the time assigned to one night by 12 hours changes the fitted bending signal by more than the expected signal itself. The published mass remains plausible. Our fits cannot verify it or replace it.

![Hubble detector image showing a saturated column over the predicted source, the two components of its drift checked by Gaia, competing annual motions, and the dependence of lens strength on the assumed trajectory](lens.png)

*A* shows a 47-pixel crop of the detector, with the saturated region outlined in cyan. The white circle marks a prediction. *B* removes annual motion and weak deflection from ten Hubble visits. The dashed Gaia slopes are placed at the same origin. Shading gives their slope errors. *C* compares two annual motions with position and drift refitted for each. *D* shows how much bending the positions prefer when allowed either sign. Negative values diagnose fit instability. The bars are sensitivity scales, not confidence intervals for Proxima’s mass.

## What changed

| Object or measurement | Prior work | This analysis |
|---|---|---|
| Proxima, about 4.25 light-years away | [Sahu et al. 2014, Table 1](https://arxiv.org/abs/1401.0239) predicted passages at 1.6″ and 0.5″. [Zurlo et al. 2018](https://arxiv.org/abs/1807.01318) measured an Einstein radius of 30.6 ± 5.7 mas and a mass of 0.150 (+0.062/−0.051) M☉. | At 0.12 M☉ and 767 mas relative parallax, the Einstein radius is 27.4 mas. Expected outward shift at the closest Hubble visit is 1.42 mas. One mas is 1/1,000 of an arcsecond. |
| Source 2, the 2016 background star | Sahu measured V = 19.89. Zurlo measured J = 16.4 ± 0.2 and estimated parallax 1.7 (+1.0/−0.6) mas assuming an unreddened main-sequence star. | Gaia DR4 5853498713190524032, G = 18.99, BP−RP = 1.92. Hubble parallax 0.38 mas with a 1.13 mas stress scale, widening further if camera bias is free. No reliable distance inversion. |
| Its motion east, north in mas/year | Zurlo found (−1.65, +2.79) **relative to their field**. [Gaia DR4](https://gea.esac.esa.int/archive/) lists (−8.05, −2.57) in the celestial reference frame. | Hubble on Gaia field stars **(−7.91 ± 0.22, −2.52 ± 0.33)**. Independent fit of Gaia scans (−7.96 ± 0.27, −2.47 ± 0.47). Three matched Hubble pairs (−7.79, −2.64). |
| Annual displacement of lens relative to source | Zurlo Tables 3 and 5 give 767.33 − 3.25 = **764.08 mas**. Their source error of 0.39 mas alone cannot quantify the uncertainty in this difference. | Gaia lens (768.024 mas) minus Hubble source gives **767.65 mas**. Measuring the bright lens with Hubble’s short exposures instead gives **764.10 mas**. Telescope orientation limits the comparison. |

**Why the background star matters.** Changing its parallax by 3 mas changes the mass conversion by only about 0.4% at fixed Einstein radius. But that same 3 mas can move the predicted star by twice the bend we are looking for. Observers can now test a model that predicts the star’s path without using the close encounter to determine its drift. Priority for this reanalysis is unresolved.

## Methods and errors

**Path outside the glare.** We used all 120 WFC3/UVIS F555W frames in 12 visits over October 2012–January 2018. In 63 long exposures we fitted stellar light profiles and a local background on the original pixel grid. We transformed each frame with a separate fit to Gaia stars, excluding Proxima and both targets. We estimated one position per visit. For Source 2, 47 frames at ten visits farther than 2″ set the position, drift and annual displacement. Six frames test the August 2015 encounter. Five at the February 2016 peak have saturated cores and five elsewhere fail quality cuts.

At epoch J2017.5 the resulting unlensed tangent-plane position is (−558.00, +263.27) mas east and north of (217.39278333°, −62.676364°). Weak bending was removed using the resolved outer image of a point lens, with Einstein radius squared in mas² given by 8.144 × mass in Suns × relative parallax in mas. Taking the mass anywhere from zero to 0.20 M☉ changes the fitted source parallax by only 0.065 mas.

* **Calibration.** In 103 field stars withheld from their own plate fits, Hubble minus Gaia has standard deviations 0.21 and 0.30 mas/year in proper motion. We add the largest extraction shifts in quadrature. Panel B’s visit bars combine 0.444 mas positional scatter with the field drift scatter times elapsed years. Starting the image search at a stationary source changes the recovered slopes by less than 0.012 mas/year.
* **Annual motion.** Leaving out visits gives an optimistic 0.145 mas error. Field scatter of 0.81 mas combined with a 0.80 mas reduction shift gives the 1.13 mas stress scale. Worse, a fixed detector offset rotates with the seasons. Allowing one changes the source fit to **1.28 ± 3.51 mas** and leaves the drift nearly unchanged. The red curve in C uses 768.024 − 764.08 = 3.94 mas. Its poor fit with the detector held fixed cannot establish a discrepancy.
* **Independent light.** We fitted 52 of 56 Gaia scans using 22 time groups. The nearest useful visit was 3.60″ away. The fitted parallax is −0.35 ± 0.73 mas, with χ² = 137.3 for 47 degrees of freedom. Negative estimates are allowed for a weak signal. The Gaia catalogue value, −1.09 ± 0.32 mas, uses the same photons. Hubble shares the Gaia reference system and used Gaia for identification. Neither instrument supplies precise evidence for the source distance.

## What happened at the close passes?

We predicted the location before subtracting a detector-aligned image of Proxima’s glare built from other visits. We then transferred real field-star images to the same detector locations in 11 other visits, with and without a known outward shift. The table reports the measured displacement before subtracting the transfer bias. The stress scale combines the transfer scatter, covariance of the predicted path and largest change in path across reductions. All entries are in mas.

| Star and Hubble visit | Expected at 0.12 M☉ | Outward | Perpendicular | Transfer bias | Stress scale |
|---|---:|---:|---:|---:|---:|
| Source 2, Feb 2016 | 1.42 | No usable core in 5 frames | — | — | — |
| Source 2, Aug 2015 | 0.86 | +0.60 | −0.12 | −0.14 | 0.71 |
| Source 1 candidate, Oct 2014 | 0.47 | +1.98 | −0.09 | −0.08 | 0.88 |
| Source 1 candidate, Apr 2015 | 0.41 | −0.24 | −0.08 | −0.32 | 0.74 |

No unshifted transfer beat the August measurement, but only **3/11** shifted controls cleared twice the observed scatter. Freeing the detector offset reduces the August displacement to **0.10 mas**. The two observations of the other star disagree about the strength. Neither planned Source 2 test passed the joint standard for a strong result.

## Why one VLT night matters

[Zurlo’s Table 4](https://arxiv.org/pdf/1807.01318) gives July at JD 2457112.65 + 478.34. Read literally, that is 21 July 2016 at 11:45:36 UTC. [ESO’s SPHERE records](https://archive.eso.org/eso/eso_archive_main.html) for 097.D-0516(B) put the approximate mean exposure midpoint at **20 July 23:39 UTC**. The predicted separation vector moves **8.80 mas** between those times. Only about 0.23 mas of bending is expected that night. A wide-separation visit can set the baseline against which the near passes are measured.

| Fit to the published positions | Signed strength in solar-mass units | χ² / degrees of freedom |
|---|---:|---:|
| Printed dates | +0.157 ± 0.072 | 43.1 / 14 |
| July at ESO time | −0.033 ± 0.081 | 55.4 / 14 |
| Omit July | +0.095 ± 0.097 | 39.4 / 12 |
| ESO time, different camera zero points | +0.109 ± 0.148 | 47.3 / 12 |

**Inconclusive.** Our fit approximates coordinate errors from the separation plot and inflates them for excess residual scatter. It does not reproduce the authors’ reduced χ² of 0.87. Even the other nine positions predict the printed July point better than the retimed one, missing by 3.55 versus 5.49 mas. The published positions may already depend on the original reduction and date convention. We cannot infer what time the authors actually used internally. Only recalibration of the original images with exposure times and correlated camera errors could turn this sensitivity into a revised mass.

[Methods, decisions and objections](JOURNAL.md) · [Offline replay and visit table](REPRODUCE.md)

## External Handoff

1. Kailash Sahu and Jay Anderson’s Hubble astrometry collaborators at STScI could check the visit positions and detector-orientation term.
2. Alice Zurlo and the SPHERE astrometry team could identify the exact epoch, coordinate corrections and covariance for each Table 4 position.
3. An independent reduction should compare paired IRDIS and IFS images using the same reference stars and exposure midpoints.
4. Fit the Hubble and Gaia drift while allowing separate camera offsets and retaining the saturated visit as a non-measurement.
5. A common positive bending amplitude across cameras and date treatments would support a mass measurement. Continued disagreement would limit the result to the source path.
