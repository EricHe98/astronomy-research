# J0952−3827 — Independently detected dimming every 381.86 seconds in a candidate ultracompact double white dwarf binary

**Established · This star loses about 40% of its light every 6 minutes 22 seconds.** We used Gaia’s measurements from space to predict which of 80 photographs taken in Chile in 2010 would catch a dip. Before measuring the star, we marked ten exposures. **All eight of the faintest measurements fell in those ten.** You can see the result in panel C.

The photographs come from Hakala and colleagues’ [RApid Temporal Survey](https://academic.oup.com/mnras/article/360/1/314/1061372) at La Silla. All 80 came from one night. The fixed prediction passed our test, and none of 193 similarly faint stars matched it as well. Another camera in Chile, DECam, independently measured **95% ± 19% of the predicted signal** in 23 catalog exposures.

**Probable · Two white dwarfs orbit each other every 12.7 minutes.** A pair of Earth-sized stars could take turns blocking each other twice per orbit. One hot star and a much cooler one could instead circle every 6.36 minutes. The cool star can block the hot one, then disappear behind it almost unnoticed. The longer orbit fits the durations and timing better under a particular model of how white dwarfs lose energy. Under skeptical assumptions it gets about **66% of the weight among detached white dwarf pairs**. This calculation cannot tell us how likely the star is to be a binary.

**Suggestive · Gravitational waves may be shortening the orbit.** The change in timing is much clearer than its cause. A model in which the dips get closer together predicted their arrival in 2010 to within about two seconds, with a forecast uncertainty of 26 seconds. A nearby steady model put them about 153 seconds away. A distant companion pulling the pair toward us could also make the dips arrive earlier.

**How much of the DECam evidence rests on one night?** Fifteen of the 23 DECam catalog measurements came from one night in 2018. Without it the signal falls to **0.795 ± 0.319** times the prediction, only **2.49 standard errors**. The original improvement scores for the changing and nearby steady clocks are close, **55.75 versus 53.39**. The combined Gaia color test failed. TESS was inconclusive.

**Eight more DECam images give one useful clue.** We measured the light directly at the star’s position, even in exposures with no catalog measurement. The star was unusually faint in a red exposure on 14 April 2023. Two different changing periods predicted a dip. Neither matches its full depth particularly well with the measured errors alone. Allowing for night-to-night calibration uncertainty weakens the evidence, and removing that image leaves little to choose between the predictions. [Image tests and all exclusions](JOURNAL.md#what-the-images-add)

**How often did the search work?** Only **1 of 8** known binaries reached the timing threshold. The solver received no benchmark period. We knew the objects’ identities and dip shapes by that stage. Under the broader eight-visit rule only **89 of 672** simulated systems yielded a correct clock. The search misses most systems and cannot tell us how rare they are.

**Why it matters.** If the longer orbit is right, this would be a Galactic source of gravitational waves with a predicted frequency of 2.62 millihertz. Its orbit would be only 1.5 seconds shorter than that of the well-studied [J0651](https://arxiv.org/abs/1208.5051). A second pair with almost the same period and potentially different masses would give observers a way to test how losing energy to gravitational waves and heating the stars through tides affect the orbit. For now the useful result is a location and a timing prediction that a fast camera can test.

![A possible orbit, Gaia dip shape, all 80 La Silla measurements and competing predictions, Gaia arrival times, DECam light curves and the 2023 image](eclipses.png)

**How to read the figure.** A shows an illustrative view from above. Eclipses require us to see the orbit nearly edge-on. B stacks short Gaia measurements around each expected dip. The dashed curve is a smooth three-harmonic alternative.

**C is the independent timing test.** The dark points are the star’s brightness in consecutive La Silla exposures. Green bands mark the ten frames we picked from their timestamps. The green diamonds show predictions for a shortening interval. The orange squares show what a steady interval would look like. A 30-second exposure spreads a brief dip over the whole photograph, so even the two deepest points lose only about a quarter of the light. Two marked frames, 5 and 38, show little loss.

D times 14 dips separately against a reference interval fixed near 2017. A steady interval would give a straight line. The curved band includes timing and shape uncertainty, conditional on the number of cycles between visits. E compares the 23 catalog measurements with the frozen prediction and the nearby steady model averaged over its timing and shape uncertainty. Positive means fainter relative to that filter’s average. The highlighted night carries 15 of the 23 measurements.

F shows the actual DECam field in April 2023. G shows all seven red-filter images relative to the weighted mean of the five earlier ones. Each model uses its own mean. The purple triangles show an alternative 1,146-second interval that lines up with some of the same dips. Gray bars add a 5% calibration allowance to the dark measurement errors. The short colored bars show the spread in predictions. [Figure data and all tests](evidence.json) · [Research record](JOURNAL.md) · [Reproduction guide](REPRODUCE.md)

## Prior work and identification

J0952−3827 is shorthand for **Gaia DR4 5432156408416880256**, also the DR3 source number. ICRS position 09ʰ52ᵐ54.26ˢ −38°27′06.6″ (148.226079°, −38.451840°). The white dwarf and its variability were already catalogued. The [two papers linked by SIMBAD](JOURNAL.md#prior-work-check) identify a likely white dwarf. Neither gives this period. We found no earlier report of the 381.86-second dips. **Priority remains provisional.** Catalog and literature searches can miss results.

| Source | Previously reported | This investigation |
|---|---|---|
| [Gentile Fusillo et al. 2019](https://doi.org/10.1093/mnras/sty3016), Gaia DR2, 0.003″ away | White dwarf probability 0.801. Single hydrogen atmosphere fit 27,300 ± 8,400 K and 0.54 ± 0.46 solar masses | Earlier identification of the same source, with large uncertainty. No eclipse period in the catalog. |
| [Gentile Fusillo et al. 2021](https://doi.org/10.1093/mnras/stab2672), Gaia EDR3, 0.002″ away | White dwarf probability 0.976. Single hydrogen atmosphere fit 14,380 ± 3,685 K and 0.28 ± 0.19 solar masses | Two light sources could bias a single-star fit. Neither component has a measured temperature or mass here. |
| [RATS](https://arxiv.org/abs/1101.2445), ESO programme 084.D-0054(A) | The first five-year report ends in 2008. The team also took 80 unfiltered exposures of field B6 in March 2010. | The dip train in those images agrees with the Gaia prediction. We have not located an earlier period report for this star. |
| [GALEX](https://archive.stsci.edu/missions-and-data/galex) J095254.2−382705 | Catalog far-ultraviolet magnitude 19.97 ± 0.32 | A fixed aperture on Gaia’s position gives 19.99 ± 0.41 with allowance for aperture choice. Both periods fit this measurement. |
| [Gaia DR3 quasar candidates](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=I/356/qsocand), same source ID | Flagged redshift estimate 2.68 (flag 10), supplied in review | At that redshift the [GALEX far-UV band](https://doi.org/10.1086/520512) would sample 365–485 Å in the source frame, far below hydrogen’s 912 Å absorption edge. Detecting that light disfavors a distant quasar. A spectrum would settle the identification. |
| [Gaia DR4](https://gea.esac.esa.int/archive/), same star | Variable, white dwarf class score 0.947. The summary uses 122 G visits over 1,995 days. The classifier's leading sinusoid is 12.480718 cycles/day, or 115.38 min. No entry found in the eclipsing-binary or short-timescale tables. | Individual detectors resolve a 226.26 cycles/day pattern of dips. The classifier feature is not a published orbit. |
| [Burdge et al.](https://arxiv.org/abs/2009.02567), benchmark J0722−1839 | Orbital period 1,422.548655 s | Without a benchmark period the solver recovered a spacing of 711.27445 s, half the orbit to within one cycle over the observation span. |
| [Hermes et al.](https://arxiv.org/abs/1208.5051), comparison J0651 | Period 765.206543 s, early measured change −0.31 ± 0.09 ms/year | For J0952 the two-eclipse interpretation gives 763.718 s and an apparent change around −0.47 ms/year. |
| [Recent search of 1.64 billion Gaia time series](https://arxiv.org/abs/2612.20959) | Searched visit photometry down to 2 min and reported a different, 36.4 min binary. No match among the 88 other unequal-minimum sources in Table 6 | We used changes within a visit. We found no earlier public report of this clock in the searches listed in [JOURNAL.md](JOURNAL.md). Priority is provisional. |

## Methods and uncertainty

**Discovery.** We searched a defined southern extension of 3,179 Gaia variable white dwarf selections, 3,177 usable. We restored readings excluded only from the mean, looked for repeated fades and recoveries, and checked the light in the original detector windows. These windows reuse the same photons. Only J0952 had at least eight qualifying dips. We estimated a center for each, tried integer cycle counts between widely separated events, then ranked the proposed clocks using all usable flux, including times when a false prediction would put an eclipse on a bright star. See [search and calibration](JOURNAL.md#search-and-calibration) for misses, simulations and selection limits.

**Timing.** We fit 1,082 individual 4.42 s measurements in 128 of 129 visits. We converted Gaia's barycentric times from TCB to TDB, integrated each eclipse model over the exposure and allowed the spacing to change. Two free depths gave 40.5% and 38.1% relative to the detector medians. Their difference improves the robust fit statistic by only 0.56. We froze an equal-depth Gaussian before opening the comparison photometry. At BJD TDB **2457800.497339 ± 0.000011**, the fitted interval was **381.858977 ± 0.000010 s**, with derivative **(−7.40 ± 0.37) × 10⁻¹² s/s**. The stated errors describe this cycle assignment.

| Error source | Effect on the interval derivative, in 10⁻¹² s/s |
|---|---:|
| Local fit curvature | 0.12 |
| Omit each of 56 observing groups | 0.17 |
| Omit each of 12 half-year blocks | 0.36 |
| Change eclipse shape or free the depths | −7.40 to −7.35 |
| Keep only readings with zero flags, or apply ESA error corrections | −7.36 or −7.40 |
| Adopted within this family, allowing for shape | **0.37** |

The errors use the largest resampling scale with a shape allowance. Independent alternatives remain a larger uncertainty. In the Gaussian alias search the best retained changing model scores 881 on the robust cost scale, versus 1,051 for a different spacing and 1,124 for the strongest steady rival. Lower is better. These differences are not detection probabilities.

**Timing cross-check.** Fit an intercept and slope to the 14 individual dip times over 4.96 years and the weighted residual is 22.87 s RMS. Allow curvature and it falls to 1.46 s. The derivative is −7.35 × 10⁻¹² s/s, ranging from −7.41 to −7.28 × 10⁻¹² across 13 group deletions. This reuses the photons and the integer counts between events. It checks the calculation only.

**Independent test at La Silla.** We converted exposure midpoints from UTC to BJD TDB and measured the light at the predicted sky position on all 80 images. We used 183 comparison stars to track transparency and a separate 193 to test for false signals. After allowing for a linear trend, the scale was **1.42 ± 0.36** relative to the prediction blurred by timing uncertainty. Removing 16-minute blocks gave the largest error. No adjustment to the dip times was allowed. The eight faintest points are a way to see the result, chosen after measurement. The test used all 80 points.

The actual dips were sharper than the average of many uncertain forecasts. Allowing a common time shift after the test, a sharp template gave **0.99 ± 0.14** of the expected depth and arrived 1.5 s early. Omitting time blocks moved the fitted time by about 1.7 s RMS on the jackknife scale. The absolute accuracy of the observatory clock remains unverified. Odd and even dips were indistinguishable. [Timing, field controls and every alternative](JOURNAL.md#what-la-silla-settles)

**Retrospective comparison of all 80 exposures.** We scored how well each Gaia model predicted the pattern of dimming, averaging over uncertain timing and dip shape. Higher scores mean a better prediction relative to a smooth trend. The changing clock leads its nearest steady rival by **35.17**. These scores depend on the noise model. They do not give the odds of gravitational radiation.

| RATS forecast | Changing, 381.86 s | Nearby steady | Changing, 1,146 s | Steady, 1,154 s |
|---|---:|---:|---:|---:|
| Reference score | 293.98 | 258.81 | 84.22 | −28.12 |
| With 15 s of shared clock uncertainty | 292.76 | 262.65 | 84.16 | 3.98 |

**Could we have miscounted the dips?** We checked all 1,289,953 possible whole counts between the first and last Gaia dips for regular spacings from 2 minutes to 3 hours. No steady spacing placed a dip within 15 seconds of all 14 centers. Looser tolerances admit aliases, and the test assumes each event belongs to the same repeating pattern. The independent 2010 timing agrees with a dip interval shortening by about **0.23 milliseconds a year**. That says nothing by itself about the force responsible.

**Which star fades?** We compared the center of the light that vanished with the center of the star. The offset was 0.09 arcseconds in Chile. Gaia placed it about 0.003 arcseconds away. Both offsets are within the measurement errors. [The position tests](JOURNAL.md#which-star-loses-light) disfavor a more distant neighbor, though a very close blend could still fool us.

**Independent DECam test.** At the star's position, [NOIRLab Source Catalog DR2](https://datalab.noirlab.edu/data/nsc) supplied 23 DECam measurements in five filters. We checked exposure start times, added half the integration, corrected to the Solar System barycenter and used nearby stars to correct each exposure. The amplitude is measured relative to the prediction, where 1 means exact agreement and 0 means no dip. Statistical error 0.13 grows to 0.19 on omitting nights. The fitted scale ranges from 0.80 to 1.06 on leaving out one night and 0.87 to 1.15 across photometry choices. Just 43 of 32,768 random shifts of whole nights matched the fixed prediction as well. This is a test at one preselected star. **A steady model with nearly the same interval also fits much of the Chilean signal.** Those observations establish the timed dips much better than the change in spacing.

**A fairer comparison of clocks.** We repeated the prediction with the same treatment of uncertainty for four period choices, including two pulse shapes and correlated errors in time, width and depth. The changing and nearby steady models scored 55.68 and 51.34 on a twice-log predictive likelihood scale. Without the 2018 night they scored **8.73 and 7.80**. The new comparison was designed after inspecting the data. [Details and all four forecasts](JOURNAL.md#four-clocks-on-equal-terms)

**Raw and calibrated images.** Of 106 public DECam pointings in our search, 32 put the star on a detector. We could calibrate 31 across 13 nights. Using an aperture matched to the image sharpness on the calibrated frames, the original 23 gave **0.946 ± 0.190** of the predicted signal. With eight more exposures this became **1.13 ± 0.23**. Without the 2018 night it was **1.25 ± 0.62**, just **2.00 standard errors** above zero. Measuring directly from the raw counts gave **1.05 ± 0.17** for all 31. These are different reductions of the same images. In April 2023 the star gave 88% of the earlier red average, against forecasts of 94% for the changing clock, 101% for the nearby steady one and 93% for the longer alternative. One dip of the measured shape can remove at most 7.9% of the light in 90 s. A dip plus the 4.4% offset seen in three other blue stars could explain the apparent 12% loss. The reference levels differ, so this is a plausibility check. The extra data alone cannot establish orbital decay.

**Other checks.** Gaia's separate sky-mapper detector gave 1.02 ± 0.17, but the planned combination with blue and red photometry **failed** at 0.49 ± 0.54. A flagged blue measurement was nine times the median. The cameras shared visits and calibration risks. TESS gave 1.59 ± 1.79 electrons/s for an expected source rate around 1.2, too imprecise to locate the signal. The Australian SkyMapper survey missed the predicted eclipses in its usable data. [Checks and model comparisons](evidence.json)

## What kind of pair fits?

| Physical quantity | Inference | Assumption |
|---|---|---|
| Brightness, color, distance | G = 20.01, BP−RP = −0.077, roughly 2,500 light-years | Gaia parallax 1.302 ± 0.257 mas. Inverting its endpoints gives 2,100–3,100 light-years, not a distance posterior. |
| Dip | About 38–44% deep, about 17 s at half depth for the Gaussian | The range spans equal-depth pulse shapes. The equal-disk model takes about 39 s from first to last contact. |
| Likely orbit | 12 min 43.72 s, apparent change −0.47 ± 0.02 ms/year | Two eclipses per orbit. The alternative is 6 min 21.86 s and −0.23 ± 0.01 ms/year. Neither rate proves orbital decay. |
| Mass combination governing radiation, called chirp mass | 0.442 ± 0.013 solar masses | Circular 12.7 min orbit with all drift from gravitational radiation. The error propagates timing only. |
| Example component sizes and separation | 0.51 solar masses and radius about 9,600 km each, 126,000 km apart, relative speed 1,035 km/s | Equal masses, cold white dwarf radii. The predicted central eclipse lasts 37 s. |
| Gravitational waves | 2.62 mHz, face-on amplitude scale about 7.5 × 10⁻²² | Same orbit and distance. An edge-on system has a different projection. No wave detection is claimed. |
| Remaining time | About 610,000 years to formal coalescence | Point particles radiating gravitational waves. Real stars would interact earlier and could transfer mass. |

**Why favor the longer orbit?** The eclipse shape alone barely distinguishes the periods. But the timing change sets a mass scale if gravitational radiation drives it. For the shorter orbit, two equal stars would then be less massive and larger. A central eclipse would last 73 seconds, about twice the observed length. In the longer orbit the same calculation gives 37 seconds. Unequal masses and a grazing eclipse can change this comparison.

In the detached white dwarf models, adding the timing drift gives the longer orbit **over 99%** of the weight with equal period priors. Giving it only 1% in advance, increasing the noise and allowing a large acceleration from another companion reduced that to **64–67%** in the initial integrations. More precise integrations give **65.5–65.7%**. Real uncertainty about the stars is much larger than this numerical spread. These are conditional model weights. They do not give the probability that the star is a binary. DECam alone distinguishes changing and steady intervals poorly. The earlier La Silla sequence gives a much stronger test.

### Can both explanations produce the light we see?

Yes. We required the same two stars to produce the dips, the visible colors and the brightness at Gaia’s distance. Here are two examples with hydrogen atmospheres, fitted **without** asking the stars to explain the drift. The masses and temperatures illustrate the alternatives. Neither has been measured directly.

| Prediction | Two eclipses per 12.73 min | One visible eclipse per 6.36 min |
|---|---:|---:|
| Temperatures | 16,200 and 15,800 K | 16,400 and 5,400 K |
| Masses in Suns | 0.54 and 0.59 | 0.36 and 0.56 |
| Shares of visible light | 54% and 46% | 98% and 2% |
| Speeds toward and away from us, peak | 559 and 514 km/s | 765 and 492 km/s |
| Predicted far-ultraviolet magnitude before eclipse | 20.06 | 20.05 |
| Predicted shortening of the **dip interval** per year from gravitational radiation | 0.28 ms | 1.20 ms |

The cool star can block much of the hot one. When it passes behind, almost no light disappears. NASA’s GALEX satellite recorded **28 far-ultraviolet photons against about eight expected from the sky** in a 6″ aperture. The inferred magnitude, about **20.0 ± 0.4**, fits both examples. That single 109-second exposure cannot test the period.

The **observed** shortening is about **0.23 ms per year** for this dip sequence. The short-orbit example predicts five times as much. Refitting the stars to explain the drift still favors the longer orbit, but the short-period fit runs into a limit of the stellar models. [What the models miss and a failed check between dips](JOURNAL.md#brightness-and-orbital-motion)

**How could the shorter orbit still work?** Suppose the pair also circles a third, faint white dwarf every 22 years. The extra travel time for its light can hide much of the faster shrinking orbit. With one fewer dip between 2010 and Gaia, [this example](JOURNAL.md#a-counterexample-with-three-stars) fits the timing and brightness data fairly well. We built it after seeing the images. Gaia’s positions challenge the heavier example but leave a lighter companion possible. We have no direct evidence for a third star.

**Could the dips come from one spinning star?** Gas falling onto a magnetic white dwarf could make it spin faster. Across six passes in May 2020, the eROSITA telescope counted **zero X-ray photons** at the star’s position. For a white dwarf with 60% of the Sun’s mass, suppose a steady flow of gas explains the whole change in spin rate. If 1% of the available power reached us as soft X-rays, we would expect 36 or 92 counts in 111 seconds, depending on whether we see two dips per turn or one. Other masses and lower X-ray output can fit. Dark patches on a spinning star need no infalling gas at all. [The nearby X-ray source, limits and assumptions](JOURNAL.md#could-infalling-gas-spin-up-a-magnetic-white-dwarf)

**The decisive observation would be a series of short spectra.** Look for two sets of lines moving in opposite directions and exchanging sides every 382 seconds. One prominent set making a complete return in that time would favor the shorter orbit.

## What would change the conclusion?

| Claim | Strongest challenge and decisive observation |
|---|---|
| **Established** recurring dips | The calibrated Gaia positions and the 2010 images are consistent with J0952 fading. A very close blend remains possible. Fast resolved imaging showing a neighbor disappearing would move the signal to that source. |
| **Probable** 12.7-minute white dwarf pair | The dips barely differ. A bright and a faint component in a shorter orbit could hide one eclipse. Velocities repeating every 381.86 s would favor that orbit. Polarized pulses locked to stellar rotation would challenge the eclipse interpretation. |
| **Suggestive** gravitational radiation | With the 2010 timing included, a half-solar-mass companion about 32 AU away can still supply half the apparent drift at almost the same residual scatter. Changing curvature, systemic velocity shifts or independent masses inconsistent with the inferred chirp mass would change the interpretation. |

## A test with a fast camera

Observe for at least an hour with a 1–3 s cadence and a GPS-checked clock. A continuous run covers nine or ten dips and looks for a faint secondary halfway between them. The two proposed orbital periods **predict the same bright dips**. Different depths or colors on alternating dips and phase-resolved velocities can break that ambiguity. A later season can check the changing clock against its strongest nearby steady rival. The predictions below were frozen before the La Silla test.

| Night at Cerro Tololo, UTC date | Predicted dip UTC | BJD TDB | Conservative timing uncertainty | Nearby steady dip relative to prediction |
|---|---|---:|---:|---:|
| 2027 Jan 15 | 05:02:01 | 2461420.712781 | ±41 s | −21 s |
| 2027 Feb 15 | 04:01:53 | 2461451.672339 | ±42 s | −7 s |
| 2027 Mar 15 | 01:58:12 | 2461479.586767 | ±42 s | +6 s |
| 2028 Feb 15 | 04:01:57 | 2461816.672376 | ±51 s | +175 s |

The table above preserves the pre-RATS prediction. Its ± values are **one standard error**. The steady column tracks a specific competing dip. On 15 February 2028 the [original mixture](evidence.json) gives a 95% range of −72 to +72 s for the changing clock and +112 to +240 s for that steady dip. **Allow at least ±101 s around the frozen time** for the changing clock that night. Averaging three estimates of the timing error gives too narrow a window for scheduling.

**Retrospective observing guide.** The second column uses the largest projected variance plus the pulse-shape allowance. Half-widths are rounded up. The joint prediction uses the 2010 La Silla night and the 14 Gaia dip times. The last column gives the nearest dip in one specific three-star model, measured from the original frozen time. Positive means later.

| UTC date at Cerro Tololo | Frozen 95% | 2010 + Gaia UTC | Joint 1σ | Joint 95% | 22.06-year triple |
|---|---:|---:|---:|---:|---:|
| 2027 Jan 15 | ±81 s | 05:01:58.9 | 12.6 s | ±25 s | +122 s |
| 2027 Feb 15 | ±82 s | 04:01:50.6 | 12.8 s | ±26 s | +57 s |
| 2027 Mar 15 | ±84 s | 01:58:09.6 | 13.0 s | ±26 s | −2 s |
| 2028 Feb 15 | ±101 s | 04:01:54.2 | 15.4 s | ±31 s | −33 s |

January 2027 best separates this triple from the joint clock. They nearly coincide in March. The nearby steady clock runs close throughout early 2027 and separates more clearly in 2028. The joint errors assume the assigned cycles, quadratic timing and a 5 s La Silla clock allowance. Changing that allowance to 1 or 15 s gives 9.1 or 19.6 s for February 2027 at one standard error. Other triples can give other times. Record neighboring cycles and use the [44 barycentric predictions](evidence.json) to recalculate UTC for a different site or revised leap seconds.

## External Handoff
- The [Burdge ultracompact-binary team](https://arxiv.org/abs/2009.02567) is a suitable specialist group for the maintainer to approach.
- Supply Gaia DR4 5432156408416880256, the coordinates above and [the frozen prediction](prediction.json).
- Request at least an hour of simultaneous multicolor photometry at 1–3 s cadence on a southern telescope.
- Compare alternate minima and seek opposite velocity shifts in short, phase-resolved spectra.
- Repeat eclipse timing in another season to separate orbital evolution from changes in light travel time.
