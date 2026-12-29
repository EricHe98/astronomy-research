# CY Arietis probably has a luminous third star

Two stars in CY Arietis eclipse each other every few hours. Their eclipses also run early and late over about five years. A third body can explain that slow change by pulling the pair closer to Earth and then farther away. Previous work suggested a white dwarf, the small, hot remnant of a star.

**Probable · light from a companion on the outer orbit.** When the pair dims, the apparent center of the system shifts as if pulled toward a steady light. Its direction changes as the pair goes around its outer orbit. The shift implies **about 5 ± 1% of the visible light near maximum**. A white dwarf bright enough to do that should be conspicuous in ultraviolet. Even giving it all the ultraviolet light measured by GALEX, the hydrogen and helium models tested here allow only **about 1.2%** or less.

**Suggestive · an ordinary late-K star.** The mass estimate for the eclipsing pair itself used the total light. Once we subtract the companion’s share and update the distance, the companion looks roughly twice as bright as a typical dwarf of its revised mass. Measuring the two orbiting stars’ speeds separately would test the mass scale.

**Established · the sky orbit.** [Gaia’s supplementary solution](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu4nss/sec_cu4nss_intro/ssec_cu4nss_intro_preprocessing.html) supersedes the original flux-dependent fit. It reports an orbit alone. Our independent reduction still recovers the light term after correcting the detector flags. Both reductions share Gaia photons. Four later TESS timings fall below [Xiao et al.’s forecast](https://doi.org/10.3847/1538-4357/ae314c) and our sky-orbit prediction. For **V Puppis**, the companion type remains **inconclusive**. Priority remains unresolved.

![A through E show the projected CY Ari orbit, eclipse shifts predicted for omitted scans, a white dwarf's excessive ultraviolet light, the TESS timing discrepancies, and V Puppis's incomplete arc.](eclipses.png)

*In A, the same orbit is shown at two fixed brightness levels. In B, each point was predicted without its half-year of observations. Bars show scan errors. C uses the most forgiving extinction case, with pure hydrogen and helium tracks and the shaded 4–6% optical range. Higher means fainter. D shows Xiao’s central 95% parameter range and a one-standard-error band for the quadratic including year deletions. Triangles are the two eclipse types, circles their mean with systematic allowances. E shows 39 later scans against a linear extrapolation. Horizontal segments span the central 68% of correlated orbital predictions, vertical bars include measurement and early-fit errors. Points share calibration.*

## What changed

| Source | Earlier inference | Check here |
|---|---|---|
| ASAS discovery credited by [Xu et al. 2025, Tables 5, 8 and 11](https://doi.org/10.3847/1538-4357/ade152) | 0.380167 d contact pair. Outer 5.39 ± 0.03 yr, eccentricity 0.42 ± 0.06, projected orbit 1.22 ± 0.03 AU. Very weak extra light, possible white dwarf. | Gaia scans alone give 5.44 ± 0.36 yr, eccentricity 0.418 ± 0.033 and 1.27 ± 0.09 AU. The optical light is measurable through the motion. |
| [Xiao et al., Table 3 and §4.2.2](https://arxiv.org/abs/2512.20087) | 5.406 yr, eccentricity 0.526, third mass 0.640 ± 0.029 solar, dark solution. Estimated G ≈17.5 for a low-mass star. | Similar mass, different sky orientation and a brighter G ≈14.8. The fixed orbit improves just one of six later half-years. |
| [Gökay et al. 2020](https://dergipark.org.tr/en/download/article-file/1062282) and Xu et al. Table 6 | W-subtype contact system. Xu’s unspotted third-light percentages are B 2.87 ± 0.56, V 1.23 ± 0.69, Rc 2.10 ± 0.99 and Ic 4.5 ± 1.3. Spotted fits allow zero. | The degeneracy with spots motivates an astrometric test. |
| [Gaia DR4 original VIMO](https://arxiv.org/abs/2612.04623), 101358960442870528 | 523 good CCDs, 1,942 ± 71 d, 83.15 ± 0.23°, 3.886 ± 0.168 mas. Original `nss_masses` VIMO_M2 gives F₂/F₁ = 0.0722. | Superseded. Its fixed orbit gives χ² 20.0. |
| [DR4 §11.1.3.4](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu4nss/sec_cu4nss_intro/ssec_cu4nss_intro_preprocessing.html) | Special flags belonged to gate 4 and were applied to gate 0. Supplementary CY Ari is **Orbital**, 477 good CCDs, 1,968 d, flux-ratio bounds 0–0.75. V Pup has **JerkColour** acceleration. | Applying the corrected public flags to CY Ari gives 4.82–4.97% third light, χ² improvement 30.3–34.1. Our visit binning differs from Gaia’s. |

### How much light and mass?

We combined accepted Gaia detector positions into 64 visits. We fitted position, proper motion, parallax and the sky projection of a Kepler orbit, without eclipse times. A dark companion moves the inner pair but adds no light. A luminous one also shifts the center of light toward itself whenever the pair dims.

Let **B** be the third body's share of total mass, **F₃** its steady G flux, **F** the observed total and **F₉₆** the 96th percentile of those totals. The light follows the inner pair's displacement multiplied by **1 − F₃/(B F)**, from the [Gaia model, equation 11.22](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu4nss/sec_cu4nss_astrobin/ssec_cu4nss_astrobin_models.html). We fit the high-state ellipse times **1 − λ(F₉₆/F − 1)**. Thus **F₃/F₉₆ = B λ/(1 + λ)**. Gaia's own reference flux is 360,926 electrons/s from [Appendix F](https://arxiv.org/abs/2612.04623), so the original mass-table ratio r gives r/(1+r) × 360926/F₉₆ = 5.67% at our reference brightness.

| CY Ari quantity | Estimate | Main dependence |
|---|---:|---|
| Parallax and distance | 3.055 ± 0.018 mas, about 1,070 light-years | Local fit, before any absolute zero-point correction |
| Inclination and node | 83.22 ± 0.44°, 276.2 ± 0.6° | Eclipse delays select one of the two node directions |
| Periastron and argument | JD 2458080 ± 8, 91.6 ± 1.6° | Inner pair’s reflex orbit |
| High-state apparent semimajor axis, λ | 3.28 ± 0.22 mas, 0.188 ± 0.030 | Joint fit, including their covariance |
| Inner pair's projected orbit divided by light speed | 632 ± 43 s | Light-travel scale, before eccentric projection |
| Third mass | 0.67 ± 0.03 solar masses | For Xu's 1.4 solar masses in the inner pair. Varying that to 1.1–1.7 gives 0.58–0.75. |
| Third light in G | 5.1% at high state, G ≈14.77, absolute G ≈7.20 before dust correction | About 6% at mean observed flux. A late K dwarf is plausible. |

The mass follows from the projected axis cubed divided by the period squared in AU and years, equal to M₃³ sin³ i divided by total mass squared. The larger of the fitted and half-year jackknife errors sets the quoted precision at fixed inner mass. The table describes the original 64-visit fit. The corrected selections give third masses 0.659–0.662 and light fractions 4.82–4.97% on that assumption. The 0.82 percentage point formal light error, shifts up to 0.26 points from nuisance models and 0.36 points from the inner mass give about one point combined. The [Pecaut–Mamajek sequence](https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt) puts 0.64–0.70 solar mass dwarfs near absolute G 7.57–6.83 and 4,100–4,440 K. This is a comparison, not a temperature measurement.

### The two masses depend on the same light

Xu et al. used the system’s brightness, a 2.97 mas parallax, temperatures and eclipse shape to estimate 1.4 solar masses for the pair. That number is sensitive to extra light. Keeping their stellar model otherwise fixed and using the corrected Gaia scans at Xu’s 5.39-year period gives **1.19 solar masses for the pair and 0.60 for the companion**. Its inferred absolute G is 7.18–7.21 before extinction. A typical 0.60-solar-mass dwarf is fainter at 7.90–7.93.

When the model must match the motion and brightness together, an average dwarf fits almost as well as free light if we assume 1.4 solar masses (extra χ² 0.4–0.5). With the brightness-based mass rescaled at each step, it costs 16–19, close to the white-dwarf light ceiling’s 17–20. [These sensitivity tests](JOURNAL.md#joint-mass-and-light-test) show why identifying the star needs independent masses. Neither the mean dwarf sequence nor the rescaling accounts for the full range of stellar properties.

### The strongest objections

**Could the extra light come from a fixed star?** Yes, geometrically. A fixed source also dilutes the orbit when the binary dims. It fits just as well (χ² 17.13 versus 17.57 for a moving companion), but requires **15.3%** of the light within about 1 mas of the barycentre, best offset 0.26 mas. Even allowing 1.1 mas, a random alignment is of order 10⁻⁸ or less at the local catalogue density. This rough scale assumes a uniform field and says little about a bound source. The wide 21.4″ WDMS neighbour WDJ022602.27+222702.44 is too far away.

The moving model has χ² 17.6 for 51 degrees of freedom. Predicting withheld half-years gives summed squared normalized errors of 25.3 for moving light, 31.6 for a physical fixed blend and 95.2 without extra light. Doubling the adopted scan floor reduces the gain over darkness from 38.9 to 14.4 while the inferred fraction stays near 5%. These are internal checks.

**Could a hot white dwarf supply the light?** The [GALEX AIS](https://mast.stsci.edu/) source J022601.3+222646 lies 1.56″ away and has near-ultraviolet magnitude 17.18 ± 0.03 in 112 s. We allow it to be 0.2 mag brighter and assign every photon to the third star. The [IRSA dust map](https://irsa.ipac.caltech.edu/applications/DUST/) gives E(B−V) 0.120–0.139 through the entire sightline. We allow two magnitudes of UV extinction, well above the roughly one expected from [Yuan et al.](https://arxiv.org/abs/1301.1427), and zero optical extinction. The [Montréal grids](https://www.astro.umontreal.ca/~bergeron/CoolingModels/) at 0.60, 0.65 and 0.70 solar masses need 96,000–133,000 K to supply the inferred G light. Even then they predict near-UV 15.04–15.14, over six times the measured flux. Inverting the test gives a 1.1% ceiling for these six tracks. Widening the mass grid to 0.45–0.80 solar masses raises it to 1.22%. A hidden white dwarf could still share an unresolved subsystem with another source of light. Exceptional local UV absorption or a mistaken flux association would weaken this argument.


## Where the clocks fail

Xiao's fit used earlier Gaia summaries. We fitted position, motion and parallax on the early scans with and without the published orbit and predicted scans after JD 2457902.5. CY Ari's later root-mean-square error changes from 4.47 to 4.41 mas, or 3.94 with the orbit scaled to 92%. Just 441 of 1,024 correlated samples improve the error. **The fixed sky prediction failed.** The full fit above recovers a different orientation.

For TESS, we measured the two eclipse types separately in four-day blocks and took sector medians against Xu's linear ephemeris. The first three sectors overlap the 360 published timings. Four later sectors were reserved before measurement. All values below are seconds late relative to the linear clock.

| TESS sector | Primary / secondary | Mean ± allowance | Xiao | Timing-only refit | Quadratic only | Sky orbit |
|---|---:|---:|---:|---:|---:|---:|
| 58 | 753 / 717 | 735 ± 56 | 900 | 805 | −89 | 843 |
| 70 | 897 / 765 | 831 ± 94 | 965 | 935 | 27 | 1,077 |
| 71 | 807 / 765 | 786 ± 68 | 926 | 918 | 37 | 1,039 |
| 85 | 303 / 358 | 331 ± 69 | 587 | 575 | 181 | 583 |

Xiao misses by 180 s RMS, our sky orbit by 224 s (χ² 37.8), the timing-only refit by 152 s and the quadratic by 691 s. Xu’s energy requirement for magnetic redistribution inside the stars (the Applegate mechanism) exceeds the available budget by 8.4–41.5 times. It also cannot explain Gaia’s reflex orbit alone. Post-2021 residuals leave room for a secondary timing effect such as spots, a magnetic cycle or an inaccurate secular trend. Avoid precision scheduling from these curves.

### V Puppis · inconclusive companion type

Here the fixed [14-year model](https://doi.org/10.3847/1538-4357/ae314c) improves all six later half-years, from 3.78 to 1.64 mas RMS. But Gaia spans only five years. On all 82 visits a free acceleration fits better than the fixed orbit (χ² 196 vs 264). With fixed contaminating light allowed, the acceleration gives 152. A projection of [Li et al.'s two timing periods](https://doi.org/10.3847/1538-4357/ae4de8) gives 145 with extra freedom and an inclination on our search boundary. The tested [5.47-year dark orbit](https://arxiv.org/abs/0806.4944) fares poorly at 333. Allowing light from the outer stars also fits the long-period scenario. Bright-star noise and unknown light prevent a general exclusion. **There is no black-hole identification here.**

[Research record and failed checks](JOURNAL.md) · [Reproduce offline](REPRODUCE.md)

## External Handoff

CY Ari · Xu and Zhu’s team could measure both inner velocities at quadrature and refit spotted and unspotted eclipses with third light.<br>
Xiao and Feng’s team could jointly fit the new timings and the Gaia scans with a luminous companion.<br>
The Gaia DPAC astrometric-binary team could check the flux calibration across detector gates.<br>
Obtain high-resolution red spectra near both outer velocity extrema to test a narrow component moving with ≈16 km/s semiamplitude against a fixed blend.<br>
For V Pup, Li’s team could compare future systemic velocities with both long-period predictions.
