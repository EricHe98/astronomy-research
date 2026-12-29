> **Why this stopped** · Correcting a 35 s TAI–UTC offset left Pan-STARRS at 2.60σ, below the pre-registered 3σ threshold. Without a stellar eclipse, a wandering disk pattern or superhump can mimic orbital evolution.<br>
> Multi-season, phase-resolved helium spectroscopy tracing the stars’ radial velocities could test whether the orbit itself is changing.

# A probable change in the 28.56-minute light cycle of ZTF J2228+4949

## What a clock made of light can tell us

A white dwarf is pulling helium from another star. The gas forms a hot disk. Every 28½ minutes the system dims twice, once much more deeply. **A steady cycle misses the earlier dips.** If the change was gradual, the pattern took about 0.6 milliseconds longer to repeat each year. Over a decade that shifts the dips by minutes.

We used observations from Palomar in 2018–25 to predict when this pair should have looked faint years earlier. Gaia in space matched the changing cycle much better than a steady one. But a single sudden change could also fit much of what Gaia saw. Pan-STARRS in Hawaii reaches back to 2010 and could help distinguish the two. **It fell short of the test we set in advance.**

**Why it matters.** If the light follows the orbit, the pair is moving apart unusually fast. In an example with plausible masses the change is about 50 times what a simple model of steady helium transfer predicts. A specialist's first objection would be that we are timing a moving pattern in the gas. A distant third star could also change how long the light takes to reach us. Either could fool three telescopes at once. Repeated measurements of the stars' motion would tell us which clock we have.

[Burdge and colleagues](https://doi.org/10.3847/1538-4357/abc261) discovered the binary and the brightness cycle. The **probable** result here is a change in that cycle. A smooth slowdown extending back to 2010 is **suggestive**. Its orbital origin remains **inconclusive**.

![A schematic of the helium binary, two unequal dips at Palomar, and earlier Gaia and Pan-STARRS brightness measurements against three timing predictions.](timing.png)

Read the two middle panels from left to right. Each dot averages observations that the slowing clock predicted would have similar brightness. A good prediction should follow the dots from faint to bright. The purple alternative comes close in Gaia. The larger error bars in Pan-STARRS make the difference harder to judge. Both alternatives use the same observations in each bin. Formal scores below use individual visits.

The bottom panel asks how early or late each season’s deeper minimum appeared relative to a steady clock (observed minus calculated, O−C). The bend describes the same Palomar observations that set the forecast. We tried hiding each of the eight seasonal points in turn and predicting it from the other seven. The steady clock missed by **34 seconds** on average (root mean square). A smooth slowdown and a single change of speed both missed by **11 seconds**. The bend is real enough to matter for planning. The data do not say how it happened. All eight points share an assumed light pattern.

## What was already known

| Source | Earlier result | What this analysis adds |
|---|---|---|
| [Burdge et al. 2020, Tables 1, 3 and §4.8](https://arxiv.org/pdf/2009.02567) | 1,713.58282(25) s, double-peaked He II, unusually long cycle for a persistently bright helium disk | 1,713.5845 ± 0.0003 s in January 2022, allowing for the two main ZTF fields. Earlier ZTF data overlap, so the difference between these numbers is **not** an independent drift measurement. |
| [VSX 2225252](https://www.aavso.org/vsx/index.php?view=detail.top&oid=2225252) | 0.0198331 d, about 1,713.58 s at the listed precision | Unequal minima explain why a sinusoid search picks 14.28 min. |
| [Green et al. 2025](https://arxiv.org/pdf/2505.10535) and [Galiullin et al. 2026, preprint](https://arxiv.org/abs/2608.04179) | 28.6 min. Green et al. flag a possible superhump, a rhythm produced by a precessing disk. | A changing cycle predicts earlier light. No second stable rhythm is identified near this period. |
| [de Miguel et al. 2018, ES Ceti](https://arxiv.org/abs/1801.01049) | The 10-minute helium binary has an eclipse timing timescale of 6.2 million years. | The analogous **light** timescale here is about 3.0 million years. J2228 lacks an identified stellar eclipse to time. |

## Methods and independent tests

**Discovery.** In a search for fast white dwarf pairs, we screened 4,662 usable ZTF series in this sample. Of 53 competitive waves below 30 minutes, seven predicted omitted years better with curvature under two waveform choices. J2228 stood out because the two humps are unequal and the shift appears in both colors. The [research record](JOURNAL.md) includes blind controls, selection, another comparison sample and the decisions made before inspecting the earlier measurements. This is a selected object. The test scores are conditional on that choice.

**Palomar fit.** From [ZTF DR24](https://irsa.ipac.caltech.edu/data/ZTF/docs/releases/dr24/ztf_release_notes_dr24.pdf) take all eight matched green and red series. Of 3,799 rows, 3,641 have catalog flags zero and unique exposure IDs. Cuts on position, observing conditions and image fits leave 3,471. Convert UTC exposure midpoints to barycentric dynamical time. Fit relative flux with four harmonics, integrate over each exposure, fit one offset per series and observing year, and downweight crowded nights. Compare a steady cycle, constant frequency derivative, one jump in phase and one change of frequency. The final two fits try each gap between years. The smooth and broken clocks are nearly tied on ZTF alone.

**Sealed test.** Save [ZTF forecasts](forecasts.json) before reading the individual Gaia measurements. Use the same forecasts for Pan-STARRS, without updating them from Gaia. Blur each prediction by the uncertainty from omitting entire ZTF years plus a four-second floor. Fit only a baseline and a nonnegative common amplitude in each test, allowing separate baselines for the five Pan-STARRS filters. No phase, lag or period adjustment.

| Untouched measurements used for timing | Visits / groups | Scale ± error | Gain over steady | Over one period change | Over one phase jump |
|---|---:|---:|---:|---:|---:|
| Gaia before ZTF, primary | 71 / 37 | 0.97 ± 0.14 | 32.86 | 7.64 | 36.40 |
| Gaia during ZTF | 37 / 18 | 1.02 ± 0.22 | 0.91 | −0.29 | 0.33 |
| All Gaia, includes both rows | 108 / 54 | 1.00 ± 0.12 | 29.51 | 4.91 | 32.89 |
| Pan-STARRS, 2010–14 | 56 / 28 | 0.93 ± 0.36 | 8.32 | 7.65 | 8.32 |

Gain is the decrease in weighted squared error. Positive values favor smooth lengthening. Groups can straddle the Gaia split. The overlap barely distinguishes the clocks. In Pan-STARRS the steady and phase-jump forecasts prefer a negative scale, so their constrained predictions reduce to a flat line.

**Correction to the first version.** We treated Pan-STARRS times as UTC. [MAST specifies atomic time](https://outerspace.stsci.edu/spaces/PANSTARRS/pages/298812205/PS1%2BFAQ%2B-%2BFrequently%2Basked%2Bquestions). Correcting the 34–35 second offset leaves the independent Gaia result unchanged. The Pan-STARRS scale is now 2.60 errors above zero, below the required 3. Both gains fall below the required 9. The earlier claim that Pan-STARRS passed is withdrawn. The 12 lower-quality measurements would lift the gains to 14.38 and 13.03 if included. They cannot replace the chosen sample.

**Error budget.** Combine ≥5 usable Gaia detectors per visit, add 2% common noise and increase errors 2.10-fold for the early sample to match residuals. Repeating with [ESA's extra CCD errors](https://www.cosmos.esa.int/web/gaia/dr4-coefficients-for-photometric-error-renormalization) gives 32.87 over steady, equal weights give 32.26 and retaining flagged fluxes gives 30.06. Pan-STARRS includes a 4% floor and a further 1.65-fold inflation. Use the largest of formal, group-omission and year-omission scale errors. Removing any year leaves at least 13.74 over steady in early Gaia and 3.31 in Pan-STARRS.

We randomized phase by group 8,192 times per sample. Zero Gaia trials and 112 Pan-STARRS trials matched the changing forecast's gain over flat. With zero matches the smallest reportable permutation fraction is 1 in 8,193. Two sign-flip trials around the steady Gaia forecast matched the observed contrast. These are checks against specific alternatives, not survey-wide false-alarm probabilities. [All prediction tests](prediction.csv)

## How large is the change?

After those tests, refit all three surveys with free offsets by Gaia year, Pan-STARRS filter and ZTF series-year. One common waveform gives **+18.0 × 10⁻¹² seconds per second**. The formal error is 1.2 and omitting whole years gives 1.0 in those units. Omitting Pan-STARRS gives 19.3 ± 2.5. Independent waveforms per survey give 16.7 ± 4.5. Restricting ZTF to deeper exposures alone gives 23.5 ± 3.6. Separate ZTF fields give 17.2 and 19.6. Combining the larger of the two field errors (5.6) with half the 16.7–23.5 spread in quadrature gives **about +0.6 ± 0.2 milliseconds per year**. This working uncertainty assumes a smooth change. It does not measure the chance that the change was smooth.

The second and third harmonics individually give +15.7 and +19.5. The fundamental alone is weak. The fourth alone favors the opposite sign at a different frequency. We cannot claim every component drifts together. After refitting, the steady model loses 106.5 units, the best single frequency change loses 9.8, and adding a cubic improves the fit by just 0.33. [All refits](profiles.csv) · [Competing clocks](models.csv)

## Physical interpretation and strongest objections

| Quantity | Value and status |
|---|---|
| Gaia DR4 1988156068027106304 | G = 19.29, parallax 0.088 ± 0.156 mas. Too uncertain for direct inversion. |
| Distance | Burdge et al. Table 4 gives a prior-dependent 1.79 (+1.48, −0.67) kpc, about 5,800 (+4,800, −2,200) light-years. Their alternative prior gives about 4,300 light-years. |
| Deeper light minimum | BJD TDB 2459593.87432, with 4 s year scatter and a green–red difference of 18 s. Use roughly 10 s uncertainty near that date. |
| Example orbit, **if** 28.56 min is orbital | Assume 0.8 and 0.05 solar masses. Separation 203,000 km, roughly half the Earth–Moon distance. A filling donor would have radius 0.053 Suns, mean density 485 g/cm³. |
| Other conditional scales | Edge-on accretor velocity amplitude 44 km/s, gravitational-wave frequency 1.17 mHz. Masses, temperature and inclination are unmeasured here. A detached merger time would be misleading for this feeding system. |

1. **The disk can move the light pattern.** In [AM CVn itself](https://arxiv.org/abs/astro-ph/0104220) spectroscopy separated a 1,029 s orbit from a 1,051 s signal. A residual search within 0.2–8% of J2228's frequency peaks at 29.39 min. Flipping residual signs by night produced stronger peaks in 58/256 trials. Using the 99th percentile of each scan's maximum as a threshold, at the injected frequency we recover 32/256 sinusoids with 1% semi-amplitude, 225/256 at 1.5% and 256/256 at 2%. A weak or wandering companion signal remains possible.
2. **A steady feeding model struggles.** Following [Copperwheat et al.](https://arxiv.org/abs/1101.3437), conservative transfer gives Ṗ/P = 3 Ĵ/J + 3(1−q) Ṁ/M₂ for donor loss Ṁ > 0. If all the change is orbital, gravitational radiation alone plus transfer requires 6.1 × 10⁻⁹ solar masses per year in the example. Steady contact with donor radius proportional to mass to the power −⅓ predicts Ṗ ≈ +0.35 × 10⁻¹². The observed light change is about 51 times larger. Two other mass examples give factors of 17–106. This tests restrictive assumptions. It does not measure the transfer rate.
3. **A third star could shift every photon.** The implied line-of-sight acceleration is 3.1 × 10⁻⁶ m/s². A 0.3-solar-mass star in a circular 23.8 AU orbit viewed near maximum acceleration gives 305 s of extra light travel over 7.7 years, versus 310 s for the quadratic approximation. No such companion has been detected here. This example would also move the whole binary’s line-of-sight velocity by about **0.10 km/s per year**, much smaller than the 44 km/s orbital motion. A changing light pattern alone would not produce that common acceleration. The test requires stable stellar lines and a long baseline.
4. **Blending is less persuasive.** The only other Gaia source within 15″ is 7.67″ away and 7.4 times brighter. A 10% predicted change moves the ZTF centroid by about 0.003″ in each coordinate, consistent with zero within annual errors. Gaia resolves these sources. An unresolved neighbor remains possible. [Physical calculations](physical.json)

**The interpretation remains ambiguous.** Early Gaia gains Δχ² = 32.86 against a constant light cycle but only 7.64 against one break. Pan-STARRS misses the independent gate. An orbit, drifting gas or a light-travel delay could all produce identical photometric predictions. [Forecast comparisons](scores.csv) · [Assumptions](JOURNAL.md)

## External Handoff
- The ZTF ultracompact-binary team led by the discovery authors is the natural first reader.
- Share [the replay](REPRODUCE.md), the timing figure and the distinction between light and orbit.
- Ask for several consecutive cycles of high-speed multicolor photometry and phase-resolved helium spectroscopy.
- Repeat the measurements in later seasons to track stellar velocities separately from the changing disk.
- A velocity clock that disagrees with the light would rule out using this drift directly for orbital evolution.
