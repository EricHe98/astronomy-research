# J0952−3827 is a probable pair of white dwarfs in a 12.7-minute orbit

**A faint blue star loses about 40% of its light every 6 minutes 22 seconds.** Two white dwarfs taking turns blocking each other would explain why the dips come twice as often as the stars go around. At the likely separation the entire orbit would fit inside the space between Earth and the Moon.

The strongest evidence came from a telescope we kept out of the search. We used Gaia measurements made in space to predict which old photographs taken in Chile would show the star dimming, including how much each long exposure would wash out the dip. **The Dark Energy Camera measured 95% ± 19% of the predicted signal** across 23 exposures on six nights. We made no timing adjustment. One night supplies much of the precision. The result stays positive if any night is removed.

**What could be wrong?** The alternating dips are almost identical. A single eclipse every 6.4 minutes can look much like two every 12.7. The longer orbit makes better physical sense if gravitational waves are draining energy from the pair. A third star pulling the system toward us could imitate part of the timing change. The exact orbit, the identities of both stars and the cause of the change still need testing.

**Why it matters.** If the longer orbit is right, this would be a Galactic source of gravitational waves with a predicted frequency of 2.62 millihertz. Its orbit would be only 1.5 seconds shorter than that of the well-studied [J0651](https://arxiv.org/abs/1208.5051). A second pair with almost the same period and potentially different masses would give observers a way to test how losing energy to gravitational waves and heating the stars through tides affect the orbit. For now the useful result is a location and a timing prediction that a fast camera can test.

![A scale drawing of the possible binary, Gaia light and timing measurements, and all 23 independent exposures from Chile](eclipses.png)

**How to read the figure.** A shows an illustrative view from above. Eclipses require us to see the orbit nearly edge-on. B stacks short Gaia measurements around each expected dip. The dashed curve is a smooth three-harmonic alternative. C times 14 dips separately against a reference interval fixed near 2017. A steady interval would give a straight line. The curved band includes timing and shape uncertainty, conditional on the number of cycles between visits. D compares each Chilean exposure with its own filter average. Positive means fainter. The highlighted night carries 15 of the 23 measurements. The [research record](JOURNAL.md) explains the errors and the failed tests.

## Prior work and identification

J0952−3827 is shorthand for **Gaia DR4 5432156408416880256**, also the DR3 source number. ICRS position 09ʰ52ᵐ54.26ˢ −38°27′06.6″ (148.226079°, −38.451840°). The proposed new result is the eclipse timing and binary interpretation. The star and its variability were already catalogued.

| Source | Previously reported | This investigation |
|---|---|---|
| [Gentile Fusillo et al.](https://arxiv.org/abs/2106.07669), same position to 0.002″ | White dwarf probability 0.976. Single H atmosphere fit about 14,380 K and 0.28 ± 0.19 solar masses | Two light sources could bias a single-star fit. Neither component has a measured temperature or mass here. |
| [Gaia DR4](https://gea.esac.esa.int/archive/), same star | Variable, white dwarf class score 0.947. The classifier's leading sinusoid is 12.480718 cycles/day, or 115.38 min. No entry found in the eclipsing-binary or short-timescale tables. | Individual detectors resolve a 226.26 cycles/day pattern of dips. The classifier feature is not a published orbit. |
| [Burdge et al.](https://arxiv.org/abs/2009.02567), benchmark J0722−1839 | Orbital period 1,422.548655 s | Blind search recovered a spacing of 711.27445 s, half the orbit to within one cycle over the observation span. |
| [Hermes et al.](https://arxiv.org/abs/1208.5051), comparison J0651 | Period 765.206543 s, early measured change −0.31 ± 0.09 ms/year | For J0952 the two-eclipse interpretation gives 763.718 s and an apparent change around −0.47 ms/year. |
| [Recent search of 1.64 billion Gaia time series](https://arxiv.org/abs/2612.20959) | Searched visit photometry down to 2 min and reported a different, 36.4 min binary | We used changes within a visit. We found no earlier public report of this clock in the searches listed in [JOURNAL.md](JOURNAL.md). Priority is provisional. |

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

**Independent test.** At the star's position, [NOIRLab Source Catalog DR2](https://datalab.noirlab.edu/data/nsc) supplied 23 DECam measurements in five filters. We checked exposure start times, added half the integration, corrected to the Solar System barycenter and used nearby stars to correct each exposure. The amplitude is measured relative to the prediction, where 1 means exact agreement and 0 means no dip. Statistical error 0.13 grows to 0.19 on omitting nights. The fitted scale ranges from 0.80 to 1.06 on leaving out one night and 0.87 to 1.15 across photometry choices. Just 43 of 32,768 random shifts of whole nights matched the fixed prediction as well. This is a test at one preselected star. **A steady model with nearly the same interval also fits much of the Chilean signal.** Those observations establish the timed dips much better than the change in spacing.

**Other checks.** Gaia's separate sky-mapper detector gave 1.02 ± 0.17, but the planned combination with blue and red photometry **failed** at 0.49 ± 0.54. A flagged blue measurement was nine times the median. The cameras shared visits and calibration risks. TESS gave 1.59 ± 1.79 electrons/s for an expected source rate around 1.2, too imprecise to locate the signal. The Australian SkyMapper survey missed the predicted eclipses in its usable data. [All checks](checks.csv) · [Model comparisons](evidence.json)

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

In the detached white dwarf models, adding the timing drift gives the longer orbit **over 99%** of the weight with equal period priors. Giving it only 1% in advance, increasing the noise and allowing a large acceleration from another companion reduces that to **64–67%**. These are conditional model weights. They do not give the probability that the star is a binary. A separate comparison using only Chilean fluxes is substantially less decisive about the changing clock.

**Assessment.** The repeating loss of light is established. The two-white-dwarf interpretation is **probable**. Attributing the timing change to gravitational radiation remains suggestive. An expert would likely ask to see two distinct eclipses in a continuous recording and the two stars moving in opposite directions. A narrow pulse from a rotating star, a blended eclipsing source or a third body would need different follow-up. [Reproduce the analysis](REPRODUCE.md)

## External Handoff
- The [Burdge ultracompact-binary team](https://arxiv.org/abs/2009.02567) is a suitable specialist group for the maintainer to approach.
- Supply Gaia DR4 5432156408416880256, the coordinates above and [the frozen prediction](prediction.json).
- Request at least an hour of simultaneous multicolor photometry at 1–3 s cadence on a southern telescope.
- Compare alternate minima and seek opposite velocity shifts in short, phase-resolved spectra.
- Repeat eclipse timing in another season to separate orbital evolution from changes in light travel time.
