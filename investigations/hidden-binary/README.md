# Kepler-1658 · The faint star that gave away a supposed planet

Kepler’s first planet candidate seemed to be spiraling into its star. In 2025, **Winn & Stefánsson** argued that a much fainter pair of stars was eclipsing instead. We tested their explanation by looking back through fourteen years of spectra. **The faint star moves back and forth every 3.85 days.** Its motion in visible light predicted where to find its absorption lines in older infrared observations from a different telescope.

**Established** · The moving lines follow the eclipse clock. **Probable** · The body pulling on that star is a small star itself, around one-sixth the mass of the Sun under the published model. We see its gravitational effect. We do not detect its own spectrum. **Inconclusive** · Whether the bright light comes from a gravitationally bound third star and whether its pull explains the early eclipses.

We call the bright subgiant **A**, the faint moving star **B** and its proposed companion **C**. A hides almost all the light of the other two. When C blocks some of B’s light, the combined light drops by only about one part in a thousand.

![A diagram of the proposed triple, the preferred velocity amplitudes, and every optical and infrared visit sorted by eclipse phase. The bright streaks generally align with the predicted circles. Some individual infrared visits miss.](orbit.png)

*Read C and D one row at a time. Yellow means a strong match to a cool star’s absorption lines at that velocity. White circles use the optical orbit unchanged, including its velocity zero point. Crosses reverse the motion. The colors use no eclipse clock. Rows have different noise and are spaced by visit, not time. Panel B allows a constant offset at each trial speed. An exactly stationary spectrum disappears when we subtract the common light. The gap around zero avoids connecting that special case to fits with arbitrarily large line strengths.*

## What changed

| Evidence | Earlier result | This measurement |
|---|---|---|
| Blended light | [Fleming et al. 2015](https://doi.org/10.1088/0004-6256/149/4/143) saw a single broad peak. Six 2011 APOGEE and five optical velocities gave amplitudes differing by a factor of 2.5. They explicitly suspected a blend. | The **same six** infrared visits plus five in 2018–19 reveal the moving pattern. They are independent of the optical prediction, not of Fleming’s data. |
| Apparent planet | [Chontos et al. 2019](https://arxiv.org/abs/1903.01591) inferred 5.88 ± 0.47 Jupiter masses from the bright star’s apparent motion. [Vissapragada et al. 2022](https://arxiv.org/abs/2212.09752) found the interval shortening by about 131 ms/year. | The moving lines span roughly 48 km/s peak to peak. The broad lines alone give much smaller, instrument-dependent shifts. We do not remeasure the eclipse times. |
| Faint binary | [Winn & Stefánsson, Fig. 5 and §5.4](https://doi.org/10.3847/PSJ/ae21db) measured roughly 20 km/s relative to one arbitrary night. Their stellar model predicts 27 km/s and about 1.7% of the Kepler light from the pair. | We measure about **24 km/s** in the optical, with an absolute center near −27 km/s. Three observed K-star templates return 24.04–24.37. The independent infrared fit is less precise and prefers **18 km/s**, rising to **22** with a different mask. |
| Small companion | The 61 parts-per-million secondary eclipse suggested 0.19 solar masses. | The velocity alone gives a circular mass function of 0.0056 solar masses in the optical and 0.0025 in the infrared. A model-dependent mass near 0.17 solar masses fits the optical data. |

The contribution is the velocity measurement and its infrared test. The eclipsing-pair explanation and discovery of the optical line motion belong to Winn & Stefánsson. **Priority for an independently measured orbit remains unresolved.** [Search history and failed checks](JOURNAL.md).

## The test that could have failed

Our [recorded design](https://github.com/EricHe98/astronomy-research/commit/12aff751609f32b5a293b1218dafcaefd6e0479b) used the published eclipse clock. In our recorded commit sequence we [fixed the optical prediction](https://github.com/EricHe98/astronomy-research/commit/8a11677db334e5ede280779df3c45152bb8d3373) before retrieving the infrared target visits. This was a targeted test of a known proposal. We already knew the optical result, the observing dates and the earlier blend warning.

| Test | NEID visible · 18 visits | APOGEE infrared · 11 visits |
|---|---:|---:|
| Free orbital amplitude, km/s | 24.09 ± 0.82 | 18.43 ± 4.86 |
| Free central velocity, km/s | −27.14 ± 0.49 | −25.56 ± 2.08 |
| Score at +24.09 / reversed / stationary | 25.44 / 7.24 / 0 | **14.97 / 6.57 / 0** |
| Rearrangements at least as strong, 9,999 trials | 0, descriptive only | **0** |
| Rearranging only within each era, 9,999 trials | 0 | 4 |
| Worst single-night deletion, exceedances in 999 trials | 0 | 1 |

The errors above are **night jackknives only**. The optical year split gives 22.87 and 24.98 km/s. For interpretation allow roughly **±2 km/s** for the optical speed, covering that split, the calibration offsets and the range of plausible line widths. This is a sensitivity scale, not a confidence interval. The infrared speed differs by 5.66 km/s, within our predeclared 9.85 km/s tolerance from the two jackknives. The test supports the direction and approximate speed more strongly than an exact amplitude.

All **86,400** permutations within the two infrared eras give **26** matches as strong as the real assignment, including itself. Alone, the 2011 data rank 20/720 and the five later visits 1/120. The redmost infrared detector is weak and favors a different speed. No individual night is essential. These are conditional ranks for the specified clock and exchangeable phases. They do not measure the probability that a planet exists or that an unrelated pair lies in the aperture.

## How the lines were measured

We used every public extracted NEID spectrum returned at the position (18, compared with 22 velocities in the paper) and all 11 DR17 APOGEE visits. The times are barycentric Julian days in TDB. The trial velocity is γ − K sin[2π(t − 2455005.925555)/3.849363145]. A positive K makes B move toward us just after the primary eclipse.

We shifted spectra to the Solar System barycenter, divided by a smooth local continuum and masked atmospheric, sky and detector defects. At each wavelength we allowed arbitrary stationary light. At each visit we also allowed the broad primary’s line depth, velocity and width to change. We searched for the residual pattern of a rotating 4,800 K dwarf in three wavelength bands per instrument. **Score** means the correlation with that pattern divided by its weighted length after subtracting the same nuisance terms from both. A large positive value means absorption lines fall where predicted. It is not a number of standard deviations.

The infrared prediction held K, phase, period, template and width fixed. We searched a constant velocity offset from −60 to +60 km/s in 2 km/s steps on every reassignment. The exact optical offset falls between grid points and gives an infrared score of 15.07 without refitting. The alternate all-pairs mask uses 8,496 infrared wavelength samples instead of 4,845. It is a retrospective check on the same photons. [Visit ledger](velocities.csv) · [Offline replay](REPRODUCE.md) · [Input manifest](products.csv).

## What the motion implies

| Physical quantity | Estimate and dependence |
|---|---|
| Distance | About 2,600 light-years. Published 788 pc, raw inverse Gaia DR3 parallax 816 pc. |
| A | 6,216 ± 78 K, 1.45 ± 0.06 Suns in mass and 2.89 ± 0.12 solar radii from Chontos et al. |
| B | A cool dwarf is favored. At 0.72 solar radii, synchronous rotation gives 9.5 km/s, close to the 10 km/s template. The model temperature and radius are not independent atmospheric measurements. |
| C | For B = 0.75 Suns and an edge-on circular orbit, 0.167 Suns optically or 0.124 in the infrared. Across B = 0.55–0.95 Suns and speeds 18.43–27 km/s the range is **0.10–0.22 Suns**. This is a model bracket, not a lower confidence bound. |
| Inner orbit | About 10 solar radii between centers (7 million km). At fixed optical K, changing inclination to 85° or eccentricity to 0.1 separately shifts C’s inferred mass by less than 0.001 Suns. A full eccentric fit would also change the velocities. |

For orbital period P and eccentricity e, the mass function is PK³(1−e²)³ᐟ²/(2πG) = M_C³ sin³ i/(M_B + M_C)². This is why a deep eclipse hidden in other light can still reveal a stellar mass. The much weaker infrared-only fits can approach the star/brown-dwarf boundary. We give more weight to the optical result because all three optical bands and both years agree.

## What could overturn it?

1. **A changing line profile on A** is the strongest rival to the moving spectrum. A cool spot replaces hot light and should leave a missing hot spectrum along its track. That simple model has the wrong sign in all three optical bands. A free-phase 5.7-day spot clock and a terrestrial residual also lose in both instruments. More complex stellar variability remains possible.
2. **An unrelated eclipsing pair** could produce the same velocity curve. A and B have similar central velocities, but that alone cannot bind them. We do not see a separate spectrum of C. In a search for opposite motion, 131 of 999 shuffled trials did as well.
3. **The cause of early eclipses is open.** A light-travel delay predicts a change of about −1.5 km/s in B relative to A between infrared eras. We find −3.4 ± 4.3 km/s at fixed K. This admits both the prediction and zero. Line blending makes the apparent velocity of A particularly fragile.

## External Handoff

1. Joshua Winn and Guðmundur Stefánsson’s team could compare their full 22-velocity sample to the 18 public visits here.<br>
2. APOGEE binary specialists could repeat the infrared extraction with fiber-specific line profiles and persistence models.<br>
3. A high-resolution infrared team could observe both quadratures and test for C moving opposite B at roughly 100–110 km/s.<br>
4. Repeated velocities of A and B on one instrument could distinguish steady relative speed from the predicted drift near −0.2 km/s/year.<br>
5. A resolved orbit or consistent opposite accelerations would support a bound triple. A persistent velocity mismatch would reopen the chance-alignment explanation.
