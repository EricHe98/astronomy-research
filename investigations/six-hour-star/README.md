# HD 5980 · A six-hour wave fades when the eruptive star goes behind its companion

Three stars shine in the same point of light. One of them, star A, erupted spectacularly in 1994. Ever since the 1990s astronomers have been trying to explain a small rise and fall in brightness every six hours. The wave survives both eclipses of the 19-day pair, which led some researchers to favor the third star's system. **How much of the wave survives?**

**Established in the TESS record.** When B crosses in front of A, the wave loses **about a third of its strength**. When A crosses in front of B, the wave stays strong. Every one of the ten measurable eclipses with A behind had a weaker wave than any of the seven with A in front. The total light falls by about 13% either way.

**Probable** — the variable light comes from A or gas close to it. That would make the wave a way to probe the star that erupted. **Inconclusive** — whether A itself pulsates. An eclipse can hide part of a wind or change how light passes through it. The original test using arrival times could not uniquely identify the source.

![TESS waveforms, individual eclipses with schematic stars, rival timing curves and an ASAS-SN ground check](eclipses.png)

*Read B first. Each dot represents one eclipse. A value of 1 means the wave keeps its usual strength. Solid dots are the seven events reserved for the 2025 test. In A, the data are averaged by eclipse and the bars show their spread. C shows the timing ambiguity. The signed ground measurement in D tests one predicted phase. A negative value means the variation points the other way.*

## What changed

| Previous work | Measurement or interpretation here |
|---|---|
| [Sterken & Breysacher 1997](https://articles.adsabs.harvard.edu/pdf/1997A%26A...328..269S) reported a 6.06 h oscillation in 1995, with peak-to-peak changes of 0.048 and 0.044 mag in b and y. [Foellmi et al. 2008](https://arxiv.org/abs/0711.4858) describe rapid variability near secondary eclipse. | Recover the known wave. Measure its fundamental separately in the two eclipses and outside them. The TESS semi-amplitude outside is about 0.55–0.75% of the aperture light. The passband, epoch and amplitude definitions differ from 1995. |
| [Hillier et al. 2019](https://doi.org/10.1093/mnras/stz808) discussed tides. [Kołaczek-Szymański et al. 2021, §3.1](https://arxiv.org/abs/2012.11559) measured 0.252527 ± 0.000015 d and considered a hidden 0.505 d binary. | The measured period fits 76.29 times into the orbit. A simple integer harmonic misses. Weak alternating terms do not establish a second binary. |
| [Koenigsberger et al. 2022, Fig. 21](https://doi.org/10.22201/ia.01851101p.2022.58.02.19) saw the wave in both eclipses. [The subsequent IAU analysis, §2](https://doi.org/10.1017/S174392132610581X) uses the same seven sectors for eclipse timing and discusses origin in C's system. | Visibility through a partial eclipse is expected even for a source on A. We find a directional loss of **absolute oscillating flux**. A separate ground survey recovers the wave and the direction of the contrast, with poor agreement on its size. |

This is a targeted reanalysis of one known system. The late sectors were reserved within this analysis and already used in the literature. [The search record](JOURNAL.md) details the chronology and limits on priority.

## What the eclipse test measured

The question about amplitude arose while looking at early TESS data. We recorded a numerical prediction for 2025 before measuring those sectors in our recorded commit sequence. This was a **second test**. The original arrival-time test remains inconclusive.

| TESS sample | A in front, primary | A behind B, secondary | Difference |
|---|---:|---:|---:|
| 2018, 2020, 2023 development | 1.120 (4) | 0.669 (6) | 0.452 |
| [Forecast for 2025](https://github.com/EricHe98/astronomy-research/commit/0c32dcafe01eb017de7af2d8ceee856ac1efb0a1) | about 1.12 | about 0.67, required <0.85 | required >0.20 |
| 2025 measured | 1.104 (3) | 0.629 (4) | 0.475 |
| All [17 qualifying events](events.csv) | 1.113 | 0.653 | 0.461 |
| Across 45 analysis choices, all years | 1.066–1.166 | 0.641–0.751 | minimum 0.373 |

Of 35 possible ways to label three of the seven 2025 events as primary, only the real labels give so large a difference. This passes the recorded one-sided screen. There are just **three complete 2025 orbital pairs**, all in the predicted direction. Three independent sign flips would give only eight outcomes. Events share sector references. Neither the label count nor pooling the early events gives a discovery probability.

**Methods and error budget.** In each TESS sector we measure electron counts per second in a 1.05-pixel radius after local sky subtraction. We fit a smooth background and sine and cosine terms at the six-hour frequency and its next two harmonics together. Outside eclipses we use two-day pieces with cubic backgrounds. Inside, a quartic follows the eclipse over the central 18 hours, almost three waves. The reported ratio divides the fundamental semi-amplitude by the magnitude of the mean complex coefficient outside eclipse in that sector. This avoids amplifying the wave artificially when the combined light dims. Each eclipse gets one vote.

Removing whole sectors, years or orbits in turn gives jackknife scales up to 0.026, 0.017 and 0.025 for the two means and their difference, respectively. The wider range from changing the measurement window, background and aperture is more important. Hence **25–36%** lost with A behind. The weaker wave at twice the frequency also weakens (1.13 versus 0.73). In a retrospective check using adjacent, disjoint 18 h windows, the center is weaker than **both** sides in 9/9 complete secondary eclipses and 1/6 primaries.

## Can another telescope see it?

We used four TESS seasons to predict the phase in ASAS-SN g light. We allowed for missing cycles across years and checked the prediction away from eclipses before evaluating the central windows. The ground data measure how much light varies **in step with** that prediction. Both a phase change and a loss of amplitude can reduce this value.

| ASAS-SN g, 2017–26 | Exposures | Signed semi-amplitude (mJy) |
|---|---:|---:|
| Outside eclipse | 4,574 | +0.66 ± 0.11 |
| A in front | 268 | +0.81 ± 0.27 |
| A behind | 254 | −0.23 ± 0.27 |

Errors take the larger of 20-day and annual cluster estimates. With 60-day camera baselines in place of 40 days the eclipse terms move to +0.53 ± 0.32 and −0.10 ± 0.33 mJy. The sign of the contrast holds. The secondary result falls below the roughly +0.43 mJy expected by simply scaling the TESS ratio. The ground observations corroborate the ordering only. They do not establish a reversal of phase or exactly how much light is lost.

## Physical interpretation and strongest objections

| Physical quantity | Adopted value and role |
|---|---|
| Location | Near NGC 346 in the Small Magellanic Cloud, roughly 62 kpc or 202,000 light-years at the Cloud distance. Gaia G ≈ 11.45. |
| Eclipsing pair | A and B have projected masses of about 61 ± 10 and 66 ± 10 solar masses. Period 19.2654 d, eccentricity 0.27 ± 0.02, projected relative semimajor axis 151 ± 4 solar radii. [Spectroscopy, Tables 3 and 6–7](https://doi.org/10.1088/0004-6256/148/4/62). |
| Light sources | [Historical eclipse model](https://arxiv.org/abs/0906.4629) and [2022 Table 2](https://doi.org/10.22201/ia.01851101p.2022.58.02.19) give effective radii about 24 and 16 solar radii, B's envelope about 41, inclination about 86°, A/B/C continuum fractions 0.398/0.300/0.302. [Hillier et al.](https://doi.org/10.1093/mnras/stz808) place A near 40,000–50,000 K in 2014. |
| Third spectrum | Star C moves around an unseen companion D every 96.56 d, eccentricity 0.815. Whether that pair is bound to A and B remains open. |

**1. Winds can imitate a stellar eclipse.** Projecting the published orbit and using two uniform opaque disks gives an average surviving amplitude of **0.65** if the wave covers A uniformly. If it covers B, the strongest loss would occur at the opposite eclipse. These are retrospective calculations with the minima recentered. They ignore limb darkening, the extended envelope and colliding winds. The observed 11% enhancement with A in front is unexplained. A physical assignment to A's surface would require a model of where the oscillating light forms.

| Model for the oscillating light | RMS error in amplitude ratio, all 17 | 2025 only |
|---|---:|---:|
| Constant wave from an unaffected source | 0.281 | 0.291 |
| Wave follows total brightness | 0.231 | 0.234 |
| Smooth beating trained outside eclipse | 0.282 | 0.305 |
| Uniform disk of A | 0.088 | 0.080 |
| Uniform disk of B | 0.633 | 0.643 |

**2. Measuring a small wave on a curved eclipse could bias the fit.** Adding eclipses to real uneclipsed sections without suppressing the wave produced a central 95% range of −0.100 to +0.132 for the reserve contrast. None of 8,192 resamples reached +0.475. This challenges background leakage using a finite pool of 61 sections. It cannot test every wind shape. Wave and eclipse images peak on the same pixel in all seven sectors. With 21 arcseconds per pixel, nearby unresolved stars remain a concern.

**3. Arrival times leave a rival.** We measured the timing of 66 uneclipsed pieces against the light-travel delays inferred from published velocities. Positive scores below mean a reduction in weighted squared residuals relative to a clock with no orbital delay. The D models reverse C's motion and multiply it by the indicated mass ratio.

| Sample | A | B | C | D × 1 | D × 2 |
|---|---:|---:|---:|---:|---:|
| Early | +7.83 | −18.76 | −5.90 | −4.70 | −20.00 |
| 2025 | +7.32 | −18.26 | −18.21 | +9.67 | +10.79 |
| Joint | +17.32 | −39.29 | −33.32 | +11.15 | +0.15 |

D wins the reserve timing comparison. A leads jointly, but the timing result depends on how much slow drift we allow. A direct fit to flux essentially ties A and D × 1. An unaffected C or D clock would still need to explain why the wave repeatedly weakens just when A goes behind B.

[Replay the analysis](REPRODUCE.md) · [Design, controls and failures](JOURNAL.md) · [Individual measurements](events.csv)

## External Handoff

1. Gloria Koenigsberger's HD 5980 team at UNAM could compare these phases with its wind and orbit solutions.
2. The Las Campanas du Pont/MIKE team could obtain spectra every 15–20 minutes across both types of eclipse and on adjacent nights.
3. Measure the six-hour changes in A's and B's wind lines and C's photospheric absorption against simultaneous continuum photometry.
4. A selective loss in A's lines would favor A. A coherent signal moving with C would reopen the other pair. Changes confined to wind tracers would favor variable transfer.
5. A short archival measurement note is feasible. A physical mode assignment needs repeated, velocity-resolved observations and a wind model.
