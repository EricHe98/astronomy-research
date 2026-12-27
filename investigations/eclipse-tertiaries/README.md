# CY Arietis probably has a luminous third star

Two stars in CY Arietis eclipse each other every few hours. Their eclipses also run early and late over about five years. A third body can explain that slow change by pulling the pair closer to Earth and then farther away. Previous work suggested a white dwarf, the small, hot remnant of a star.

**Probable · a cooler, ordinary star supplies the extra light.** When the pair dims, the apparent center of the system shifts as if pulled toward a steady light. Its direction changes as the pair goes around its outer orbit. The shift implies **about 5 ± 1% of the visible light near maximum**. A white dwarf bright enough to do that should be conspicuous in ultraviolet. Even giving it all the ultraviolet light measured by GALEX, the models tested here allow at most **1.1%**.

**Established · Gaia already measured the brightness-dependent orbit.** Our contribution is a physical interpretation of the light, a test against independent ultraviolet photometry and a check of both binaries in [Xiao et al. (2026)](https://doi.org/10.3847/1538-4357/ae314c). Four later TESS visits to CY Ari support the timing reversal but **all four miss the published forecast on the low side**. The spectrum cannot yet identify the third star. For the other binary, **V Puppis, the companion type remains inconclusive**. Priority for this interpretation is unresolved.

![A through E show the projected CY Ari orbit, eclipse shifts predicted for omitted scans, a white dwarf's excessive ultraviolet light, the TESS timing discrepancies, and V Puppis's incomplete arc.](eclipses.png)

*In A, the same orbit is shown at two fixed brightness levels. In B, each point was predicted without its half-year of observations. Bars show scan errors. C uses the most forgiving extinction case, with pure hydrogen and helium tracks and the shaded 4–6% optical range. Higher means fainter. D shows Xiao’s central 95% parameter range and a one-standard-error band for the quadratic including year deletions. Triangles are the two eclipse types, circles their mean with systematic allowances. E shows 39 later scans against a linear extrapolation. Horizontal segments span the central 68% of correlated orbital predictions, vertical bars include measurement and early-fit errors. Points share calibration.*

## What changed

| Source | Earlier inference | Check here |
|---|---|---|
| ASAS discovery credited by [Xu et al. 2025, Tables 5, 8 and 11](https://doi.org/10.3847/1538-4357/ade152) | 0.380167 d contact pair. Outer 5.39 ± 0.03 yr, eccentricity 0.42 ± 0.06, projected orbit 1.22 ± 0.03 AU. Very weak extra light, possible white dwarf. | Gaia scans alone give 5.44 ± 0.36 yr, eccentricity 0.418 ± 0.033 and 1.27 ± 0.09 AU. The optical light is measurable through the motion. |
| [Xiao et al., Table 3 and §4.2.2](https://arxiv.org/abs/2512.20087) | 5.406 yr, eccentricity 0.526, third mass 0.640 ± 0.029 solar, dark solution. Estimated G ≈17.5 for a low-mass star. | Similar mass, different sky orientation and a brighter G ≈14.8. The fixed orbit improves just one of six later half-years. |
| [Gaia DR4 orbital variability-induced motion, or VIMO](https://arxiv.org/abs/2612.04623), source 101358960442870528 | 1,942 ± 71 d, 83.15 ± 0.23°, 3.886 ± 0.168 milliarcseconds (mas), flux factor 0.203 ± 0.018. | Replaying the published orbit gives χ² 20.0. Our separate fit to the **same scans** gives 17.6. The flux factor is **not** a 20% share of the light. |

### How much light and mass?

We combined accepted Gaia detector positions into 64 visits. We fitted position, proper motion, parallax and the sky projection of a Kepler orbit, without eclipse times. A dark companion moves the inner pair but adds no light. A luminous one also shifts the center of light toward itself whenever the pair dims.

Let **B** be the third body's share of total mass, **F₃** its steady G flux, **F** the observed total and **F₉₆** the 96th percentile of those totals. The light follows the inner pair's displacement multiplied by **1 − F₃/(B F)**, from the [Gaia model, equation 11.22](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu4nss/sec_cu4nss_astrobin/ssec_cu4nss_astrobin_models.html). We fit the high-state ellipse times **1 − λ(F₉₆/F − 1)**. Thus **F₃/F₉₆ = B λ/(1 + λ)**. Gaia's own reference flux is 360,926 electrons/s from [Appendix F](https://arxiv.org/abs/2612.04623), giving about 5.5% at our reference brightness, consistent with the refit.

| CY Ari quantity | Estimate | Main dependence |
|---|---:|---|
| Parallax and distance | 3.055 ± 0.018 mas, about 1,070 light-years | Local fit, before any absolute zero-point correction |
| Inclination and node | 83.22 ± 0.44°, 276.2 ± 0.6° | Eclipse delays select one of the two node directions |
| Periastron and argument | JD 2458080 ± 8, 91.6 ± 1.6° | Inner pair’s reflex orbit |
| High-state apparent semimajor axis, λ | 3.28 ± 0.22 mas, 0.188 ± 0.030 | Joint fit, including their covariance |
| Inner pair's projected orbit divided by light speed | 632 ± 43 s | Light-travel scale, before eccentric projection |
| Third mass | 0.67 ± 0.03 solar masses | For Xu's 1.4 solar masses in the inner pair. Varying that to 1.1–1.7 gives 0.58–0.75. |
| Third light in G | 5.1% at high state, G ≈14.77, absolute G ≈7.20 before dust correction | About 6% at mean observed flux. A late K dwarf is plausible. |

The mass follows from the projected axis cubed divided by the period squared in AU and years, equal to M₃³ sin³ i divided by total mass squared. The larger of the fitted and half-year jackknife errors sets the quoted precision. The 0.82 percentage point formal light error, shifts up to 0.26 points from nuisance models and 0.36 points from the inner mass give about one point combined. The [Pecaut–Mamajek sequence](https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt) puts 0.64–0.70 solar mass dwarfs near absolute G 7.57–6.83 and 4,100–4,440 K. This is a comparison, not a temperature measurement.

### The strongest objections

**Could the shift be an unrelated star or a detector effect?** Allowing the orbit to respond to flux lowers χ² from 56.4 to 17.6 for 51 remaining degrees of freedom. With a separate, fixed contaminating source in both fits the difference shrinks to **24.1**, just under our screening bar of 25. That is the main reason for “probable.” The light fraction stays at 4.9%. Detector gate, color, scan direction and inner orbital motion give 5.1–5.4%. Predicting omitted half-years favors extra light in 10 of 11 groups. These checks reuse the Gaia observations.

**Could a hot white dwarf supply the light?** The [GALEX AIS](https://mast.stsci.edu/) source J022601.3+222646 lies 1.56″ away and has near-ultraviolet magnitude 17.18 ± 0.03 in 112 s. We allow it to be 0.2 mag brighter and assign every photon to the third star. The [IRSA dust map](https://irsa.ipac.caltech.edu/applications/DUST/) gives E(B−V) 0.120–0.139 through the entire sightline. We allow two magnitudes of UV extinction, well above the roughly one expected from [Yuan et al.](https://arxiv.org/abs/1301.1427), and zero optical extinction. The [Montréal grids](https://www.astro.umontreal.ca/~bergeron/CoolingModels/) at 0.60, 0.65 and 0.70 solar masses need 96,000–133,000 K to supply the inferred G light. Even then they predict near-UV 15.04–15.14, over six times the measured flux. Inverting the test gives the 1.1% ceiling. A hidden white dwarf could still share an unresolved subsystem with another source of light. Exceptional local UV absorption or a mistaken flux association would weaken this argument.

**Does spectroscopy decide?** No. In 31 Gaia spectra a narrow calcium feature on the predicted track beats a stationary line by only about 3 in fit χ². The search is suggestive at best. A recurring narrow spectrum moving opposite the inner pair would settle the identification.

## Where the clocks fail

Xiao's fit used earlier Gaia summaries. We fitted position, motion and parallax on the early scans with and without the published orbit and predicted scans after JD 2457902.5. CY Ari's later root-mean-square error changes from 4.47 to 4.41 mas, or 3.94 with the orbit scaled to 92%. Just 441 of 1,024 correlated samples improve the error. **The fixed sky prediction failed.** The full fit above recovers a different orientation.

For TESS, we measured the two eclipse types separately in four-day blocks and took sector medians against Xu's linear ephemeris. The first three sectors overlap the 360 published timings. Four later sectors were reserved before measurement. All values below are seconds late relative to the linear clock.

| TESS sector | Primary / secondary | Mean ± allowance | Xiao | Timing-only refit | Quadratic only |
|---|---:|---:|---:|---:|---:|
| 58 | 753 / 717 | 735 ± 56 | 900 | 805 | −89 |
| 70 | 897 / 765 | 831 ± 94 | 965 | 935 | 27 |
| 71 | 807 / 765 | 786 ± 68 | 926 | 918 | 37 |
| 85 | 303 / 358 | 331 ± 69 | 587 | 575 | 181 |

The published orbit misses by 180 s RMS versus 691 s for a quadratic. The timing-only refit misses by 152 s. Starspots can shift the two minima differently. The shared shortfall, especially in sector 85, also leaves room for an inaccurate long-term trend. These curves are unsuitable for precision scheduling.

### V Puppis · inconclusive companion type

Here the fixed [14-year model](https://doi.org/10.3847/1538-4357/ae314c) improves all six later half-years, from 3.78 to 1.64 mas RMS. But Gaia spans only five years. On all 82 visits a free acceleration fits better than the fixed orbit (χ² 196 vs 264). With fixed contaminating light allowed, the acceleration gives 152. A projection of [Li et al.'s two timing periods](https://doi.org/10.3847/1538-4357/ae4de8) gives 145 with extra freedom and an inclination on our search boundary. The tested [5.47-year dark orbit](https://arxiv.org/abs/0806.4944) fares poorly at 333. Allowing light from the outer stars also fits the long-period scenario. Bright-star noise and unknown light prevent a general exclusion. **There is no black-hole identification here.**

[Research record and failed checks](JOURNAL.md) · [Reproduce offline](REPRODUCE.md)

## External Handoff

CY Ari · ask Hu-Shan Xu at Yuxi Normal University and Li-Ying Zhu at Yunnan Observatories to test the extra light in their multicolor curves.<br>
Xiao and Feng’s team could jointly fit the new timings and the Gaia scans with a luminous companion.<br>
The Gaia DPAC astrometric-binary team could check the flux calibration across detector gates.<br>
High-resolution red spectra at opposing outer velocities should reveal a narrow component with about 16 km/s semiamplitude.<br>
For V Pup, Li’s team could compare future systemic velocities with both long-period predictions.
