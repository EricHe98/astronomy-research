# The Crab Nebula · How fast are the dark knots moving?

A star exploded in 1054. Knots of dust in the wreckage block the glow behind them, letting us follow their shadows across the sky. **Established** · Hubble tracks 87 of the 92 catalogued shadows from 2013–15 to 2024. All 87 move outward. The median apparent speed is about **480 km/s** across our line of sight.

**Could the knots just be coasting?** For 34 knots with separate Hubble measurements from the 1990s to 2003, a simple radial flow predicts the early displacements about as well as separate velocities for every knot. Both miss by about 49 milliarcseconds, roughly one camera pixel. Allow a shared drift and the radial prediction is slightly better. We cannot reliably predict an extra push on each knot.

**Suggestive** · Across the wider field, the shadows travel about 4–5% faster than coasting predicts, close to the speed of the glowing filaments. The preselected central test gives **3.0 ± 1.8%** extra, short of the required three error scales. The amount of extra speed depends on which regions we can see and which color we use. The cause remains **inconclusive**.

![Two dust shadows through time, the outward motions, the prediction errors on earlier images and the competing expansion dates](dust.png)

*A* · The same sky coordinates at every date. Each image has its own contrast stretch. CrN 16 moves southwest. In CrN 22, even two nearly contemporaneous colors disagree about which part of a filament to track. *B* · Arrows show 20 times the displacement in 9.5 years. Crosses mark failures. *C* · Each column compares five predictions of one earlier displacement. *D* · A later apparent date means a faster expansion. The vertical lines show the historical explosion and the gas estimate. The bands share images, so their results cannot be averaged as independent measurements.

## What changed

| Prior work | Earlier result | This measurement |
|---|---|---|
| [Grenman, Gahm & Elfgren 2017](https://arxiv.org/abs/1610.08449), §3.4 and Table A.1 | Identified 92 globules, measured outward motions from 1994–2014, estimated ~45 mas/yr accuracy from stellar offsets and argued that the dust follows the gas. | [New vectors and all rejected fits](motions.csv). The 2013–15 to 2024 measurements beat the tabulated vectors on 31 of 34 earlier tracks. The earlier test shares no exposures with these new vectors. |
| [Martin et al.](https://arxiv.org/abs/2502.19632) | 19,974 CFHT optical filament motions give an apparent date of 1105.5 ± 0.5. This changes with direction, with the earliest dates along the east–west bays. | Dust absorption gives about 1095–1099 in the wide green samples, with 13–19 years of uncertainty per comparison. The locations and emitting material differ. |
| [Blair et al.](https://arxiv.org/abs/2512.11103), §4.2.2 and Figs. 6–7 | Compared 2000 and 2024 dust shadows by eye and saw little change in their appearance. | 51 matches on those cameras in F547M. The inferred expansion rate agrees closely with the newer camera pair on the same 51 knots. |
| [Wootten et al. 2022](https://doi.org/10.3847/1538-4357/ac391a), §3 and Table 3 | Used 1,340 km/s across the sky for Knot 51. Identified separate near- and far-side gas toward Knot 53. | Knot 51 gives **990 km/s** at the same 2 kpc, or **940 km/s** at the radio distance. Its motion is still nearly in the plane of the sky. |

[Temim et al.](https://arxiv.org/abs/2406.00172) locate dust in dense filaments. [Ding et al.](https://arxiv.org/abs/2606.26231) map the gas in three dimensions. A shadow must have light behind it and preferentially selects near-side material. The gas dates therefore need comparisons at matched positions and depths. The [radio synchrotron bubble](https://arxiv.org/abs/1509.04687) gives a much later 1255 ± 27 and traces a different component.

## What the speeds mean

The [radio distance](https://arxiv.org/abs/2306.01617) is 1.90 (+0.22/−0.18) kpc, about 6,200 light-years. At that distance 1 milliarcsecond per year (mas/yr) is 9.01 km/s. Here are five examples with distinct, published molecular associations. The first two velocity columns use **the same distance** to isolate the change in motion.

| Shadow | Prior at 2 kpc | Here at 2 kpc | Here at 1.9 kpc | CO along sightline | Illustrative space speed |
|---|---:|---:|---:|---:|---:|
| CrN 12 · Knot 51 | 1,340 | 990 | 940 ± 55 | +89 | 945 |
| CrN 16 · Knot 53 foreground | 653 | 520 | 494 ± 55 | −408 | 641 |
| CrN 20 · western component | 589 | 504 | 479 ± 73 | −539 | 721 |
| CrN 22 | 586 | 494 | 469 ± 65 | −496 | 683 |
| CrN 45 | 573 | 649 | 617 ± 55 | −337 | 703 |

All speeds are in km/s. The transverse values use the 87-track sample. The ± values use the larger of 6.1 mas/yr (the RMS difference on separate early images) and that knot’s largest vector change among accepted green comparisons. They are working error scales, excluding the shared −9%/+12% distance uncertainty and any mismatch between filters. This is a working precision for the population. An individual shadow can do worse. The last column combines transverse and published local-standard-of-rest CO velocities in quadrature, assuming the same material and neglecting the remnant’s systemic velocity. A wrong gas association invalidates it.

CrN 16 shows why this matters. Grenman et al. associated it with receding hydrogen at +696 km/s heliocentric. ALMA separates two CO components less than half an arcsecond apart on the sky. Wootten et al. associate the **approaching** −408 km/s component with the dark knot. With that identification, our 54.9 mas/yr southwest motion puts the trajectory about 40° toward us from the sky plane. The globule radius is about 1,900 AU and Grenman’s dust mass estimate is 58 millionths of a solar mass at 2 kpc. If CO follows this shadow, its position should shift **0.55″ southwest per decade**. A second resolved CO map can test that prediction directly.

## Methods and competing histories

We used the science arrays of 37 [Hubble products](visits.csv) without a separate detector-quality mask, registered them to moving Gaia stars, masked point sources and matched dark structure in both directions. A match needed 78% weighted overlap, correlations of at least 0.75 and agreement within 0.08″. Neither speed nor direction entered acceptance. A separate search centered on **zero movement** recovered 72 of the 87 with all 72 outward. Filtering, sensitivity to the search center, the reference-star checks and failures are in the [journal](JOURNAL.md).

For position **r** in arcseconds from Martin’s center at reference year 2014.75, we fit motion **μ = b + h r**. A common two-axis offset **b** allows an origin or registration shift. A constant-speed extrapolation gives an apparent date **2014.75 − 1000/h**. Coasting from 1054.5 gives *h* = 1.0414 mas/yr per arcsecond. The optical gas gives 1.0998. These dates summarize velocities measured today. They cannot date a later acceleration.

| Green comparison | Kept / covered | Fields | Rate *h* | Apparent date |
|---|---:|---:|---:|---:|
| **2003→2024 primary** | 36/40 | 5 | 1.072 ± 0.019 | 1082 ± 17 |
| 2013–15→2024 | 87/92 | 11 | 1.092 ± 0.019 | 1099 ± 16 |
| 1999–2002→2024 | 51/92 | 11 | 1.087 ± 0.018 | 1095 ± 15 |
| 1999–2002→2013–15 | 56/92 | 11 | 1.088 ± 0.022 | 1096 ± 19 |
| 1994–96→2024 extension | 78/90 | 11 | 1.089 ± 0.016 | 1096 ± 14 |

The [error budget](rates.csv) combines whole-field deletion scatter, coherent plate errors, injection bias and the largest matching-method shift in quadrature. These are sensitivity scales, not guaranteed confidence intervals. The primary result is 1.6 such scales above coasting. Even the longer, retrospective extension is only 2.95. For the same central subset the other green comparisons give 1.064–1.071, versus 1.093–1.098 elsewhere. Changing the sky coverage matters more than changing cameras.

### Does each knot need its own velocity?

We tested a simpler rival after the original analysis. Let the knots coast outward from the explosion and add the same east and north motion to all of them. This can absorb a drifting origin or a small alignment error. Fit that shift to the newer images alone, then predict the earlier displacements. **The simple prediction beats the individual vectors on both reductions of the early images.** Drift fitted on the newer data alone gives 43.2 versus 48.5 mas on the original early images and 45.3 versus 53.1 on the alternate registration. It keeps that advantage when each of the five test fields is left out in turn.

A different test learns the correction on the other four early fields before predicting the fifth. It gives **45.2 mas for coasting versus 49.0 for individual vectors**, well below the original catalog’s adjusted error of 136.6 mas. Departures from an eastward expansion trend hardly repeat between epochs (correlation −0.08). The published east motions rise about 31% faster than ours in a direct comparison. This describes a discrepancy without identifying its source.

For a wider check we measured motions from 1999–2002 to 2013–15 and used them to predict the whole 1990s–2024 displacement. On 53 knots, individual vectors miss by 86 mas, versus 151 mas for simple coasting and 90 mas for a single fitted expansion rate plus drift. Omitting one field can reverse the last comparison. The dates here overlap in time, but the predictions and checks use separate exposures. [All four comparisons](JOURNAL.md#what-can-be-predicted-without-individual-motions) support a shared outward pattern. The relative advantage of individual velocities depends on sky coverage and baseline.

**Strongest objection.** A changing backlight or bright gas edge can move a shadow’s measured center without moving any dust. In 35 paired tracks the red rate exceeds green by 0.039. CrN 22 alone differs by 25 mas/yr between colors. These offsets exceed the registration errors. F763M admits nickel and oxygen emission, so the green uncertainty does not transfer to arbitrary passbands. A second same-filter epoch tracing the same silhouettes, together with independent molecular motions, could separate material motion from changing illumination. The measured outward pattern and the failed primary acceleration test stand separately.

[Reproduce the results](REPRODUCE.md) · [Survey design, controls and literature limits](JOURNAL.md) · [Original catalog inputs](catalog.csv)

## External Handoff

1. William Blair’s Johns Hopkins Hubble group could inspect the F547M and F763M mismatch at CrN 22.
2. The ALMA team behind project 2015.1.00188.S could compare the −408 and +591 km/s components at Knot 53.
3. Register new CO maps to the same inertial frame and test the forecast of 0.51″ west and 0.20″ south per decade.
4. Thomas Martin’s SITELLE team could compare gas and dust in matching sky regions and velocity layers.
5. Agreement would support motion of the same material. A stationary CO peak would weaken that identification.
