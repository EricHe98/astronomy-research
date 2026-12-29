# A blue supergiant’s 31½-hour wave faded while its 33-day heartbeat kept returning

**Established in TESS · Probable independent support from the ground.** In the Large Magellanic Cloud, two massive stars swing close together every 33 days. Their brightness changes dramatically each time. Between encounters, a much smaller ripple used to repeat about 25 times per orbit. By 2024–26, even the strongest nearby rhythm in TESS had less than one sixth of the early amplitude. The large monthly event retained about **88%** of its earlier contrast.

[Kołaczek-Szymański and colleagues](https://arxiv.org/abs/2109.11508) already saw the ripple weaken through 2021. We followed it through January 2026 with TESS and checked the change with separate ASAS-SN survey cameras through September 2026. A model that simply dims all the variations together cannot explain these data. Models of how tides excite the star now have to account for a weak regular signal years after the initial decline. Closely spaced waves could cancel one another. **Whether the star actually lost oscillation energy is inconclusive.**

We noticed the longer trend while testing a different, published **3.43-hour** wave. That planned search failed to locate a source, even in the original observations. In our recorded commit sequence we specified the ground test of the slower wave before retrieving the light curves. Priority for the extension is unresolved.

![Early TESS variations concentrate at the giant. The strong blue sine wave has no comparable late orange counterpart, even when its period can change. The separate three-hour signal falls far below the response to artificial waves.](waves.png)

*A–C show where the 31½-hour light came from, what a typical cycle looked like and what happens when we let the frequency move. D scales the first amplitude by each season’s measured depth of the monthly event. E uses broader date ranges and two reductions of the same ground images. F compares the fast-wave measurements with artificial signals and nearby frequencies in the original 20 sectors.*

## What was known

| Earlier work | Earlier measurement | This check |
|---|---|---|
| [Jayasinghe et al. 2019](https://arxiv.org/abs/1901.00005), [2021](https://arxiv.org/abs/2104.13925) | Identified the extreme heartbeat. The 2021 study found 0.76207 ± 0.00001 cycles/day, semiamplitude 8.4 ± 0.2 parts per thousand (ppt). | Early TESS peaks near 0.76175/day. The large event and the small wave initially come from the same position within a few arcseconds. |
| [Kołaczek-Szymański et al. 2022](https://doi.org/10.1051/0004-6361/202142171), Tables 1 and 3 | Long history of changes. The 25th oscillation shifted from 0.76174 to 0.76246/day and fell from 9.55 ± 0.20 to 4.52 ± 0.16 ppt. They also reported a wave near the 230th harmonic and its double at 0.59 ± 0.13 and 0.28 ± 0.13 ppt. | Using their two seasonal frequencies and sector sets gives 2.896 and 1.447 in our detector units. Later TESS and ASAS-SN constrain a return to the earlier strength. We could not reproduce the fast pair at that scale. |
| [MacLeod & Loeb 2023](https://doi.org/10.1038/s41550-023-02036-3), [Koenigsberger & Estrella-Trujillo 2024](https://arxiv.org/abs/2404.08774), [Kołaczek-Szymański et al. 2024](https://arxiv.org/abs/2309.16532) | Breaking waves, tidal heating and colliding winds have all been explored for the large orbital event. | The persistent event gives a local comparison. Its amplitude cannot by itself measure the strength of a stellar oscillation. |

## Physical scale

| Quantity | Value and status |
|---|---|
| MACHO 80.7443.1718 (ExtEV), OGLE-LMC-HB-0254, TIC 373840312 | Gaia DR4 4658489067332871552 at 81.601946°, −68.784703°, G = 13.44. Adopted LMC distance 49.59 kpc, about 162,000 light-years. |
| Primary and likely companion | B0 Iae supergiant and probable late O star. The [2024 analysis](https://doi.org/10.1051/0004-6361/202348104) adopts 30,000 K, finds a radius of 30.0 (+2.4/−1.9) Suns and considers a primary mass of 25–45 Suns. |
| Orbit | Reference period 32.83016 days, eccentricity 0.513 ± 0.028. For an illustrative 35 + 13 solar masses, Kepler’s law gives 0.729 AU and a closest separation of 76 solar radii, about 2½ primary radii. |
| Smaller wave | The published 0.762049/day gives 31.494 hours. Exactly 25 cycles per orbit would be 0.761495/day. The shorthand “25th” allows this difference. |

## Measurements and methods

We looked for the part of the light that repeats at the same frequency and phase within each date range. All amplitudes are half the peak-to-peak change of a fitted sine wave. **TESS units are spatially weighted electrons per second**, using a unit-length image template with the mean removed. These units preserve absolute changes without dividing by the light of hundreds of neighbours. They depend on the image profile. The earlier paper used a different flux calibration.

| TESS observations | Sectors | Fixed amplitude ± sector scale | Largest within ±0.006/day | Nearby controls, 95th percentile | Monthly contrast (events) |
|---|---:|---:|---:|---:|---:|
| Jul 2018 – Jul 2019 | 11 | 3.00 ± 0.28 | 3.07 | 0.44 | 54.21 (9) |
| Jul 2020 – Jun 2021 | 11 | 1.23 ± 0.23 | 1.28 | 0.37 | 52.01 (7) |
| Jan – Sep 2023 | 7 | 0.50 ± 0.23 | 0.51 | 0.56 | 46.44 (6) |
| Dec 2024 – Jan 2026 | 9 | 0.15 ± 0.19 | 0.42 | 0.56 | 47.68 (10) |

We used all 43 TESSCut footprints. Five missed the star. After quality, finite-pixel and outer-field noise cuts, 247,908 exposures made 23,872 occupied one-hour bins. We estimated background, slopes across the field and pointing changes outside 5.6 pixels. The remaining central light was weighted by a Gaussian of width 0.8 pixels. We excluded orbital phase −0.05 to +0.20 about the reference minimum, then fitted sector levels and slopes, five orbital harmonics, two eclipsing neighbours and their doubles, and both sine and cosine at the trial frequency. Good observing time sets the weights. Each of 241 frequencies gets a fresh fit. Monthly contrast is the median difference between the shoulders and trough within a sector.

Errors use the larger axis of the leave-one-sector-out covariance. Panel B uses scatter across sectors on the binned mean. The 82 comparison frequencies sample residual variability and aliases. **Neither late fixed amplitude stands out above that background.** There is no measured twentyfold fading factor. A two-pixel-radius aperture, a different phase mask and fitting the entire orbit through harmonic 17 all preserve the large decline. The better separated control binary stays at 2.74–2.77 in the same units.

| ASAS-SN g, BJD minus 2,457,000 | Nights / orbits after masking | Amplitude (mJy) | Difference imaging (mJy) |
|---|---:|---:|---:|
| 1200–1900 | 264 / 21 | 0.139 ± 0.019 | 0.146 ± 0.019 |
| 1900–2700 | 252 / 24 | 0.093 ± 0.025 | 0.053 ± 0.025 |
| 2700–3500 | 243 / 24 | 0.075 ± 0.024 | 0.125 ± 0.078 |
| 3500–4300 | 243 / 24 | 0.045 ± 0.025 | 0.034 ± 0.022 |

For ASAS-SN we averaged by camera and integer BJD day, gave each day equal weight and fitted camera levels and the same orbital terms and frequency outside the event. Per-window errors group residuals by orbit. The early-minus-late difference is **0.094 ± 0.030 mJy** from 1,024 whole-orbit resamples. Three-orbit blocks give **±0.036**, reducing the contrast from 3.17 to 2.59 error scales. Moving the boundaries of two- to four-orbit blocks gives **±0.027–0.060**. A very sparse resample drives the upper end. Four field controls show no comparable decrease. The late frequency scan reaches 0.093 mJy at its upper boundary, 66% of the early fixed amplitude, close to the 70% caution threshold. The ground data support the early-to-late change. Compared with **2020–22 alone**, the difference is only **0.048 ± 0.035 mJy**. TESS carries the evidence for further weakening since the published work. Sparse sampling and discrepant short windows preclude a claim of steady decline.

## What could overturn this?

1. **A wave that changes phase.** One stable wave shifted slightly in frequency cannot restore the early TESS amplitude. Even allowing a fresh phase every sector, the median measured amplitude fell from 2.87 to 0.73. Adding a 1.5-unit wave with scrambled sector phases to the late data gave a median this low in 0/512 trials. Faster changes or interference between unresolved frequencies remain viable. Simultaneous multicolour photometry and photospheric velocities could separate changing visibility in the wind from a change inside the star.
2. **Contamination or a different rhythm.** The early source position and the stable nearby eclipses argue against a common camera effect. A neighbouring frequency near 24 cycles per orbit returned to prominence in 2023. Its sky position agrees with the giant, but the corresponding ground measurement is weak and one control is comparable. No transfer of energy between oscillations is established.
3. **The original 3.43-hour question.** Of 140 comparison frequency pairs searched across the same sky grid, 128 beat or tied the early result and 116 did so in the combined later data. On the original sectors the fitted fundamental gives 0.009 and 0.003 units. A wide aperture picks up a stronger double-frequency signal in the first season, but it fails to repeat or localize. Half-strength injections give 0.090 and 0.092. The original difference-image time series and rejection mask are needed to explain the mismatch. An intermittent signal or a source outside our effective search remains possible.

Gaia DR4 supplies a separate position check. Of 2,919 field stars, 2,251 had at least 24 usable G visits. Testing the half, reported and double frequencies, **34/140** nearby sets of three frequencies produced a larger field maximum. Gaia’s sparse early visits cannot test a sub-ppt wave at the giant or its later evolution.

The [research record](JOURNAL.md) includes the original choices, controls, failed tests, alias and interference checks, and priority limits. [Replay instructions](REPRODUCE.md) distinguish the offline measurements from rebuilding the image reductions.

## External Handoff

1. Piotr Kołaczek-Szymański and Andrzej Pigulski’s team could compare the original pyDIA timestamps, masks and Fourier phases with these 20 sectors.
2. The Warsaw OGLE team could check the two neighbouring periods and the giant’s 2023–26 phases in resolved I-band data.
3. The ASAS-SN team and Tharindu Jayasinghe could test the camera dependence with independent image subtraction.
4. A southern spectroscopy team such as KU Leuven’s massive-star group could track absorption-line velocities and wind emission through consecutive orbits.
5. A strong velocity wave during a weak light cycle would favour changing visibility. A repeatable phase reversal through an amplitude minimum would favour interference.
