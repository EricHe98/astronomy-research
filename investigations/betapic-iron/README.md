# Beta Pictoris · Neutral iron still blocked less starlight in 2024–25

When light from this young star passes through its edge-on disk, iron atoms remove a sliver of blue light. That sliver shrank after 2011. By 2017 it seemed to be growing again. **Did the missing absorption return?** On all seven nights observed in 2024–25 the strongest iron line was still short of halfway back.

**Established for the observed nights.** The line was about a third weaker than in 2003–11. Depending on how we measure it, the shortfall is 31–38%. A second, weaker iron line also remained below its old level. The evidence for a partial rebound in 2025 is **suggestive**. The last four nights all beat the first three, but there are only seven and the telescope optics were serviced between the two groups. The cause remains **inconclusive**. Iron that loses an electron disappears from these measurements even if it stays in the same place.

The distinction matters for models of how a young planetary system supplies gas. The old amount of warm iron spread across the same part of the star would absorb too much light. Clouds covering less of the star can imitate a loss of iron. A model with changing illumination, short bursts of supply, or gas moving across our view could still work. We cannot tell what happened in the gaps.

![The iron absorption measured over two decades, two spectral lines, the seven later nights and independent UVES checks](iron.png)

*Higher means more light removed. A shows HARPS seasons and separate UVES measurements, horizontally offset for legibility. B and C compare the actual profiles on different vertical scales. Dotted boundaries enclose the fixed integration window. D labels each night by the UTC midnight it contains. The starred 30 April point is the 29 April 2025 observing night in the Hubble study below. Error bars can cross the halfway line even where the central measurements fall below it. E shows why four exposures on a single night can be misleading.*

## What the data add

| Earlier work | Previous measurement | This test |
|---|---|---|
| [Welsh & Montgomery 2016](https://doi.org/10.1088/1538-3873/128/964/064201) and [Kiefer et al. 2019](https://arxiv.org/abs/1810.10421), §3.1 and Table 4 | Ground-level Fe I fell about 30%. One-component log₁₀ column fell from 12.38–12.43 to 12.215–12.258 in cm⁻². | The same archive gives a 33% decrease in line area and illustrative log columns 12.42 and 12.23. This is calibration on overlapping data. |
| Kiefer et al., 2016–17 | A rise to 12.328 ± 0.015, with an explicit request for later monitoring | Fitting 2016–19 together gives 12.23 in our model. The 2024–25 endpoint gives 12.18. Different sampling and profile fits preclude a direct comparison of formal errors. |
| [Vidal-Madjar et al. 2017](https://arxiv.org/abs/1709.08170) and [Hoeijmakers et al.](https://arxiv.org/abs/2505.21625) | Multiple iron populations and variable calcium and sodium absorption, including a long-lived blue component in 2017–18 | We test a fixed iron window with a second ground line, three excited lines and separate calcium controls. The endpoint extends beyond that HARPS study. |
| [Vrignaud & Lecavelier des Etangs 2026](https://doi.org/10.1051/0004-6361/202557819), Tables 1 and B.1 | Hubble and the same 27 HARPS exposures on 29–30 April 2025 revealed three slow exocomets. No neutral iron was detected **in those comets**. The outer disk had an Fe II column of (2.2 ± 0.2) × 10¹⁴ cm⁻². | We measure 4.15 and 0.84 mÅ at the disk velocity that night. Our test follows the neutral lines across seasons. |

These observations answer the monitoring question raised by Kiefer et al. for seven later nights. **Priority unresolved.** The [journal](JOURNAL.md) records search coverage, unavailable services and the decisions made before each release of data.

## Methods and measurements

An equivalent width is the width of a completely black strip that would remove the same amount of light. Here it is measured in thousandths of an ångström (mÅ). We used 968 [HARPS](https://doi.eso.org/10.18727/archive/33) spectra on all 206 available nights in the frozen sample. Earlier high-cadence runs contribute at most four long exposures per night, 743 of 9,055 spectra and 11.9% of integration time. This sacrifices precision to preserve every night at manageable archive cost. The endpoint uses **all 225** spectra. A further 72 earlier spectra only test sampling.

We interpolated onto a 1 km/s barycentric grid, divided by a local quadratic fit at 7–20 km/s on both sides and integrated within 5 km/s of +20.2 km/s. We took the median per night, mean per July–June season and equal weight per season. Direct integration is primary. Our fixed-width Gaussian fit on the same photons overestimates a narrow test line by 8% at the late width and 2% at the early width. This can make recovery look stronger. Season ranges below use start years, except the last row which gives actual calendar coverage.

| HARPS interval | Nights / seasons | Fe I 3859.911 Å (mÅ) | Fe I 3824.443 Å (mÅ) | Model ground column (10¹² cm⁻²) |
|---|---:|---:|---:|---:|
| 2003–10, early | 99 / 8 | 6.43 ± 0.16 | 1.68 ± 0.12 | 2.60 ± 0.07 |
| 2013–15, low | 34 / 3 | 4.32 ± 0.36 | 1.41 ± 0.27 | 1.72 ± 0.14 |
| 2016–19, bridge | 66 / 4 | 4.43 ± 0.17 | 1.07 ± 0.13 | 1.70 ± 0.07 |
| Jan 2024–Oct 2025 | 7 / 3 | 3.97 ± 0.39 | 0.94 ± 0.27 | 1.51 ± 0.15 |

In our recorded commit sequence, the [design](https://github.com/EricHe98/astronomy-research/commit/a933d3739a12fb0a2c4056b71f270c2c3e4e70cf) required a recovery above half the loss and a rise over the low by two block errors. Both failed. The endpoint was **1.40 ± 0.43 mÅ below halfway** and 0.35 ± 0.53 below the low. The latter does not establish a further fall. The recovered fraction was −0.17 ± 0.27 by first-order propagation. A fitted line gives −0.04. Dropping any one season gives −0.40 to −0.06 for direct integration. No inference about a period follows.

**Uncertainty.** Use the largest of the between-season standard error, pooled scatter of nights within seasons propagated through the actual counts, and dispersion over ten offset windows. For the main line also impose at least 0.74 mÅ per independent night from the paired observations below. Propagate separate eras in quadrature and check against the actual scatter of offset contrasts. The early-to-late differences are 2.46 ± 0.42 and 0.74 ± 0.29 mÅ. These are empirical error scales with three late seasons. Continuum, width and profile choices are reported separately. The estimated deficit relative to halfway spans 1.04–1.48 mÅ across those choices.

## Physical interpretation

**Could the same iron hide in a narrower line?** Concentrating the atoms at one velocity makes them compete for the same photons. Fit only the stronger line and predict the weaker one in the same spectra. The late measurement is **0.94 ± 0.27 mÅ**.

| Retrospective one-layer model | What must change to match 3.97 mÅ at 3859 Å | Predicted 3824 Å |
|---|---|---:|
| Fewer neutral atoms along each ray | Ground-state column from 2.58 to 1.51 × 10¹² cm⁻² | 0.92 mÅ |
| Same atoms per covered ray | Cover 62% of the previously covered stellar light | 0.96 mÅ |
| Same column and covering | Narrow the Doppler width from 0.80 to 0.15 km/s | 1.37 mÅ |

That last width requires a kinetic temperature at most 77 K, or at most 131 K over the sensitivity grid. If the gas instead stayed near the [earlier 1,300 K excitation temperature](https://arxiv.org/abs/1709.08170), thermal motion alone predicts 6.19 mÅ in the strong line. Excitation and kinetic temperatures can differ, and there may be several clouds. The weak line alone cannot resolve these alternatives. This comparison uses the same nights as the joint fit below.


| Quantity | Constraint |
|---|---|
| Distance | About 64 light-years from the [SIMBAD](https://simbad.cds.unistra.fr/simbad/sim-id?Ident=HD+39060) parallax of 50.93 mas |
| Main line | Early and late Gaussian depths 15.1% and 10.7%, both near +20.3 km/s barycentric. Observed widths σ = 1.32 and 1.19 km/s include the instrument. |
| Column model | Single absorbing layer, full covering, Doppler parameter 0.8 km/s, resolving power 115,000. Fit both ground lines with finite optical depth. Varying width from 0.4 to 0.95 km/s and resolution from 95,000 to 125,000 gives 2.55–3.03 early and 1.49–1.64 late in 10¹² cm⁻². Errors above are local to the reference model. |
| Excitation | Matched sum of the three 416 cm⁻¹ lines falls from 1.23 ± 0.11 to 0.59 ± 0.21 mÅ. The published ~1,300 K concerns a warm component. This blend of populations cannot give a unique temperature or a total iron mass. |

## What could overturn this?

1. **Sparse dates.** The 2024 and 2025 night means were 3.40 and 4.59 mÅ. The difference ranks first among 35 ways to assign four nights to the group with deeper absorption. The split was noticed afterwards. [Mirror recoating and an optics cleaning](https://www.eso.org/sci/facilities/lasilla/instruments/harps/news.html) fell in April 2025. Uniform throughput cancels in normalization, but a profile change need not. Repeated high values on a stable instrument would make a rebound persuasive.
2. **Resolution and sampling.** The drop was already present before the [2015 fibre change](https://www.eso.org/sci/facilities/lasilla/instruments/harps/news/harps_upgrade_2015.html). Artificially broadening later profiles changes the endpoint by under 0.02 mÅ. On six overlapping nights, HARPS minus [UVES](https://doi.eso.org/10.18727/archive/50) averaged +1.02 mÅ initially and +0.09 with 12 reserved HARPS spectra per night (scatter 0.74). UVES also saw weak absorption in 2022, 3.89 mÅ on three nights. Neither UVES nor [FEROS](https://doi.eso.org/10.18727/archive/24) observed the seven final nights in this sample.
3. **Passing comets.** Removing the most active quarter of nights by either of two calcium-wing measures leaves 3.82–3.90 mÅ. Narrow or slow gas can still blend with the disk. Neutral calcium is too noisy to separate ionization from supply. The April comet at +2.5 km/s falls inside our window. Dropping that whole night leaves **3.81 and 0.97 mÅ** on six nights, still 1.56 ± 0.51 mÅ below halfway for the stronger line. The published ionized iron and our neutral absorption need not trace the same gas. Their ratio alone cannot measure the ionized fraction.

[Replay and provenance](REPRODUCE.md) · [Research record](JOURNAL.md)

## External Handoff

1. For F. Kiefer and the IAP exocomet group, compare the new dates with the original component-by-component fits.
2. For H. J. Hoeijmakers and colleagues, test the same dates against velocity-resolved calcium and sodium.
3. With T. Vrignaud and A. Lecavelier des Etangs, fit the April 2025 Hubble and HARPS lines by velocity component. Repeat on several quiet nights.
4. Bridge the 2026 HARPS detector change with simultaneous UVES spectra or another stable high-resolution spectrograph.
5. Sustained return toward 6.4 mÅ would support recovery. Opposing Fe I and Fe II changes in the same gas would favor ionization.
