# AU Mic · Probable outward shift of a dust arch by about 5 au

A young star 32 light-years away has a disk of dust that we see nearly edge-on. In one part of the disk the bright ridge rises into an arch. **The crest moved about five Earth–Sun distances farther from the star on the sky between October 2017 and July 2022.** We probably see the same arch across those gaps. Like a wave on water, it can move at a different speed from the material in it.

[Boccaletti and colleagues](https://doi.org/10.1038/nature15705) discovered the moving structures. Here we test how long the early measurements predict what comes next. Hubble found the inner crest within 0.03″ of the forecast in each of three later seasons. Two reserved nights on Chile’s Very Large Telescope (VLT) traced it in 2018 and 2019. A different Hubble mask put it at **1.835″ in 2022, against 1.85″ predicted**. Rejecting every flagged input pixel puts the crest at 1.901″. That changes the measured shift from 4.75 to 5.41 au. This gives dust models a later position to match. **Priority remains unresolved** because the catalog history and literature search are incomplete.

**The 2023 and 2024 infrared forecasts both failed, even with all 704 integrations from those two nights.** A sharp artificial arch survives the same processing on both nights. A broader one can disappear in the subtraction. Even near the 2022 Hubble sighting, only one of three nights in a second infrared band passed both checks. We cannot tell whether the arch spread out, changed its appearance with wavelength or stopped following the track. An orbit can also produce the measured motion. These observations do not establish that grains escaped, that a stellar wind drove them or that a planet launched them.

![Five Hubble views of the two crests, their measured separations against the early forecasts, and ground-based profiles showing both the successful and failed checks](arches.png)

*Read A from top to bottom. The solid white trace follows the disk while the vertical line stays put. The frames use the same intensity stretch after multiplying by separation squared, with the vertical scale compressed. In B, circles and squares use different Hubble masks. The cross shows the stricter pixel cut. Shading gives the formal one-standard-error range of each early mean trend assuming 0.07″ per date. It excludes uncertainty about feature identity. C and D measure how far the ridge bows above a local straight line. The 2023 and 2024 rows in D use the full nights. The extra curves show what bends added to the data would look like. E checks three nights in a second infrared band around the time of the last Hubble measurement. [All peaks on both sides](peaks.csv) · [Reproduction](REPRODUCE.md) · [Dated decisions and challenges](JOURNAL.md)*

## What was known and what changed

| Earlier evidence | Previous measurement | This test |
|---|---|---|
| [Boccaletti et al. 2018, Table 2](https://arxiv.org/abs/1803.05354), inner feature A/SE5 | 0.747 ± 0.025″ in 2011, 1.360 ± 0.025″ in 2017. A straight fit to their seven dates gives 4.60 km/s at our distance. | Hubble 0.677″ near the mask in 2011, 1.347″ in 2017. Six seasons in 2017–22 give **4.7 ± 0.8 km/s**. |
| Same table, B/SE4 | 1.268 ± 0.037″ in 2010, 1.390 ± 0.012″ in 2011, 1.925 ± 0.061″ in 2017 | Hubble 1.273, 1.358 and **2.217″**. The 2017 difference of +0.292″ fails our cross-band tolerance. The optical comparison below passes. |
| [Grady et al. 2020](https://doi.org/10.3847/2041-8213/ab65bb) | Table 1, STIS 2017.80, A 1.32″, B 2.21″, C 3.17″ | A and B agree within 0.03″ on shared images. A wavelength or estimator difference could explain the SPHERE mismatch. This does not settle the later identity of B. |
| [Wisniewski et al. 2019](https://arxiv.org/abs/1907.10113) | July 2018 loop centered at 14.2 au at 9.8 pc | Ridge maximum at 14.1 au in the same images. Loop center and ridge maximum need not coincide. |
| [Lawson et al. 2023](https://arxiv.org/abs/2308.02486) | Webb in October 2022, tentative SE4 near 2.5″ and weaker structure near 3.25″ | The July 3.167″ optical peak might mix B and C or select a different crest entirely. A bright patch alone cannot identify a bend. |

## Measurements and physical scale

| Quantity | Result | Interpretation |
|---|---|---|
| AU Mic, Gaia DR3 6794047652729201024 | Parallax 102.9432 mas, distance 9.71 pc or 31.7 light-years | 1″ spans 9.71 au. Lengths and speeds scale linearly with distance. |
| Inner projected radius, 2017 → 2022 | 13.08 → 17.83 au, difference 4.75 ± 0.96 au | Two endpoints, allowing 0.07″ each. Strict masks give 5.41 au and a six-season speed of 5.11 km/s. |
| Inner motion, six seasons | 0.103 ± 0.017″/yr, or 4.72 ± 0.79 km/s | Omitting one season at a time gives 4.62–4.84 km/s. Hubble’s original mask alone gives 4.96 ± 1.09 km/s. |
| Stellar mass explored | 0.5–0.7 solar masses | Escape speed at the inner projected endpoint is 7.05–8.35 km/s, an upper bound at the true distance. |
| Second optical crest, five seasons | 9.15 ± 0.87 km/s if linked, ending at 30.76 au | **Suggestive**. Its mean speed exceeds the 5.37–6.35 km/s endpoint escape scale. The identification and the comparison of mean with instantaneous speed limit this inference. |

### Hubble positions and predictions

All values are arcseconds southeast of the star along position angle 128°. WEDGE forecasts extrapolate the July 2011–October 2017 table. The separate BAR5 test uses the 2017–21 WEDGE fit, recorded before the BAR5 analysis in our recorded commit sequence. The 2018 and 2020 tests therefore interpolate. Only 2022 extends the optical baseline. We score the recorded targets. Recomputing the line at the final dates changes the predictions by at most 0.012″ (2020 BAR5, 1.641″ versus 1.63″).

| Date and mask | Inner forecast | Inner measured | Second measured | SE4 forecast |
|---|---:|---:|---:|---:|
| 2017 Oct WEDGE | 1.360 benchmark | 1.347 | 2.217 | 1.925 benchmark |
| 2018 Jul BAR5 | 1.42 | 1.451 | — | — |
| 2019 Oct WEDGE | 1.551 | 1.538 | 2.609 | 2.130 |
| 2020 Aug BAR5 | 1.63 | 1.655 | 2.760 | — |
| 2020 Oct WEDGE | 1.646 | 1.675 | 2.807 | 2.213 |
| 2021 Oct WEDGE | 1.747 | 1.769 | 2.994 | 2.301 |
| 2022 Jul BAR5 | 1.85 | 1.835 | 3.167 | — |

For the three WEDGE predictions the summed squared errors in 0.07″ units are **0.31 for continued motion versus 60.93 for a stall at 1.360″**. For the second peak both fail, 217.04 versus 487.52. The 2017–21 inner displacement is 4.27 times the combined allowance, above even a two-arch Bonferroni screen (~3.2 for a family threshold equivalent to 3σ). The floor is empirical and the shapes evolve, so these scores do not give a calibrated false-alarm probability.

### Did the arch move or did two stationary humps trade brightness?

Does the arch only appear to move because the fitted disk tilts? Across all seven optical profiles we also tracked the strongest bend relative to a straight local chord between 1.20″ and 2.65″. Its speed is **4.53 km/s**, close to 4.72 from the absolute crest. The bend stays almost equally high at the endpoints (44.9 and 44.6 milliarcseconds) even as the height above the fixed disk axis falls. The optical images do not establish that the arch flattened.

As a retrospective check we moved the entire 2017 ridge profile by the early forecast, without fitting its position. We also let the 2017 and 2022 profiles stay put and vary independently in height. The moving profile fits better in **all five intermediate Hubble images** and both reserved 2018–19 VLT images. For example, the typical vertical error in 2019 falls from 23.5 to 4.2 mas on Hubble and from 40.1 to 5.9 mas on the VLT. On the opposite side of the disk, none of the five Hubble profiles favours motion. This comparison rejects a simple alternative. More complicated changes in illumination could still shift the ridge.

### Where the infrared evidence runs out

The original test requires a peak in the ridge height relative to the disk plane. The **bend**, added after the initial ground inspection, subtracts the average height 0.25″ either side to reduce tilt sensitivity. We then reserved three further nights (★). This table preserves the original first-integration results. Values in the last three columns are milliarcseconds of bend at fixed positions. NW is the opposite side at the forecast distance.

| VLT H band | Inner forecast ″ | Nearby absolute peak ″ | Forecast | Stall at 1.36″ | NW |
|---|---:|---:|---:|---:|---:|
| 2017 Oct | 1.336 | 1.361 | 65 | 65 | −10 |
| 2018 Jul ★ | 1.42 | 1.439 | 46 | 28 | 1 |
| 2019 Sep ★ | 1.54 | 1.528 | 83 | 23 | 11 |
| 2021 Sep 3 ★ | 1.75 | — | 8 | −4 | 12 |
| 2021 Sep 11 | 1.759 | — | 28 | −5 | 5 |
| 2023 Aug | 1.964 | — | 5 | 4 | −2 |
| 2024 Jun | 2.056 | — | 0 | −12 | −2 |

The early VLT sequence independently supports the direction of motion. Its short baseline alone gives only a 0.167″ shift. The two 2021 nights share a season and disagree in strength. The September 3 signal is weaker than the opposite side. **Neither late night has an absolute crest within 0.20″.** Artificial compact and diffuse bends placed in the late data before subtracting other orientations return 75 and 32 mas in 2023, 67 and 23 mas in 2024. A bright, similarly shaped bend should have been visible under these assumptions. A fainter or broader one could be missed.

**Did we miss the arch by using too little of each night?** We went back to every exposure on those two dates, increasing coverage from 1,008 to 11,264 seconds. The full stacks show bends of just **+6.0 and −0.7 mas** at the forecast positions, with no qualifying crest nearby. Leaving out all the first integrations gives +6.5 and −0.7 mas. One slice, the last third of 2023, shows a crest at 1.882″, but the opposite side also develops a still larger bend elsewhere. Neither whole night supports the forecast.

We added two example arches to the exposures before removing starlight. The added patterns assume a fixed brightness normalization and are not a completeness curve. We used no dedicated flat, sky or satellite-spot calibration in this reduction. The sharp one raised the measured bend by 70 and 62 mas and returned a crest on both nights. The broader, weaker one added 27 and 19 mas and returned a crest only in 2023. This makes insufficient exposure time a less convincing explanation for missing a sharp arch. We still cannot rule out a diffuse one. The [full audit](JOURNAL.md#what-the-full-nights-showed) is retrospective.

A change in how we center the images restores a 1.717″ peak on September 11, 2021 but does not restore either later H-band peak. We also reserved three nights at a longer wavelength (Kₛ, about 2.2 µm) around the last optical position. **Inconclusive.** We required two nights with both an absolute crest near 1.84″ and a local bend above 20 mas beating the controls. June 10 gave a crest at 1.791″ but only a 16 mas bend. July 3 passed at 1.883″ and 26 mas. July 31 gave neither. All three showed the disk itself on both sides. This leaves the difference between wavelengths unresolved.

## Methods and error budget

* **Sampling.** We used all six qualifying multi-orientation Hubble STIS WEDGE seasons from 2010–21, then three BAR5 seasons with separate reference stars. Two optical measurements in 2020 count as one season. The original test on seven selected VLT nights used the first integration of 309 of 310 targeted SPHERE/IRDIS cubes. This samples the field rotation but uses only 15% of the available integration time in the retrieved cubes. Photon noise alone could be about 2.6 times higher than for a full stack. The full-depth check replaces this subsampling only for the two late H nights. The supplemental Kₛ check used one integration in each of 48 cubes, 9% of their exposure time. These data cannot set a general limit on infrared emission.
* **Extraction.** Locate the hidden star from diffraction spikes for Hubble and dither-corrected bright pixels for IRDIS. Subtract the stellar halo in detector coordinates and rotate to the sky. Fit a Gaussian plus background with robust weights across the disk every 0.025″. Find peaks in the smoothed ridge height from 0.65 to 3.60″ with ≥12 mas prominence, ≥9 mas height and ≥0.25″ spacing before matching. The optical WEDGE assignment takes the outermost two accepted peaks in 2017–21. This excludes a new 0.664″ peak in 2021, which cannot continue either earlier track under the speed cut. See the [full rules](JOURNAL.md).
* **Systematics.** Allow 0.07″ per season from the largest accepted early position error. Alternate masks, reference stars, vertical profiles and roll deletions move the 2017–21 inner crest by at most 0.020″. All four nominal 2022 visits give 1.804–1.850″ across two distinct orientations. With all flagged contributions removed, only 78% of the nearby sky grid remains and the second crest no longer passes. Applying just the same sky coverage to the original images shifts the inner peak to 1.912″. This isolates the effect of missing coverage. Doubling the floor doubles the speed uncertainty to 1.57 km/s and reduces the WEDGE displacement to 2.13 combined errors. Repeated fitting of the same light cannot test absolute calibration.
* **Physical alternatives.** Across six seasons a free fixed position gives χ² = 36.41/5 dof, straight motion 0.26/4. Projecting a circular orbit onto the same axis, with free radius, phase and projection factor, gives 2.20/3 at 0.6 solar masses (1.30–3.47 over the mass range). The best radius is 27 au with the projection factor at its allowed maximum of one. This shows feasibility only. A grain released from a circular parent remains bound for a sustained outward force below half the stellar gravity (β < 0.5). [Wind models](https://doi.org/10.3847/1538-4357/ae90a7) explore β around 1.8–10. Neither force regime follows from a projected pattern speed. At the second crest, the shortest travel time allowed by gravity is more informative than comparing its average speed with escape at one date. If the endpoints were exact, a bound grain would require at least 1.25 solar masses. But the endpoint is mask-sensitive and the linkage failed calibration. The [travel-time test](JOURNAL.md) cannot establish escape. The small residuals give no reason to shrink the adopted errors. The strongest objection is that changing illumination or overlapping structures can shift a crest. Only a match in position, vertical profile and color through the missing interval can test the continued identity of the arch. Even a match would leave the motion of individual grains open.

## External Handoff

1. Anthony Boccaletti’s SPHERE team could test the 2023–24 null with stellar calibration frames, independent centering and a different halo subtraction.
2. Glenn Schneider and John Wisniewski’s STIS collaborators could check the 2022 position in the individual BAR5 dithers.
3. Kellen Lawson’s Webb disk team could compare ridge elevation across filters at a common resolution.
4. Arcelia Hermosillo Ruiz and Ruth Murray-Clay could test whether their launch models predict both position and decreasing height.
5. Matched optical and infrared images would distinguish a continuing optical crest with weak infrared contrast from a change seen in both bands.
