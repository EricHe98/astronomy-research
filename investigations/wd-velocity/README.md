# J0831+0013 · A probable 85.68-minute orbit

**A star about 4,200 light-years away appears to circle an unseen companion every 86 minutes.** [Jiang and colleagues](https://arxiv.org/pdf/2509.01933#page=8) showed that this star was moving back and forth and suggested about 63 minutes from seven measurements. They warned that more data were needed. We found those data in two public archives. In the first two Sloan exposures, the star's measured velocity rises by 150 km/s. The best fit near the published period predicts a fall.

The most telling comparison is in **panel A**. We used one telescope in Arizona to work out the orbit. Then we asked where the star's hydrogen lines should have been in six spectra from New Mexico. All six predictions land within the measurement errors after allowing one constant shift between instruments. The orange line shows how well the earlier period can do even when allowed to fit the New Mexico observations directly. This is a retrospective comparison. The New Mexico data first drew our attention to the star. A second check uses Jiang’s own seven velocities alongside Sloan. It gives 85.68 minutes too, so the revision survives without our DESI velocity measurements.

![Two spectrographs favor an 85.68-minute velocity cycle over a published period near 62.6 minutes. The lower panels compare additional hydrogen lines and show which simulated eclipses TESS could find.](orbit.png)

**What changes.** An orbital period and speed together put a lower limit on the companion's mass. For the published estimate of the visible star's mass, the companion must weigh at least about 0.13 Suns. An observer can now test a specific orbit. The [ELM Survey](https://arxiv.org/abs/2207.02998) and other teams studying how stars lose their outer layers can use this period and mass constraint to test which companions could have stripped this star.

**What remains open.** The hydrogen-line motion is **established**. A binary orbit near 85.68 minutes is **probable**. Nights are unevenly spaced, so about 81 and 91 minutes remain the strongest alternatives. The evidence for a second white dwarf is **inconclusive**. Only one star's motion is measured. TESS would probably have seen deep eclipses for the brightness we tested. Shallow eclipses could easily hide in the noise. We found no defensible sub-hour binary in the original search of 1,144 stars. This is a separate, retrospective orbital result for an already known candidate.

## What was known

The target is WDJ083107.92+001331.38, also GALEX J083107.8+001333, at 127.782986°, +0.225366° (Gaia DR3). Gaia source `3076962575704962176`, SDSS ID `74343343`, DESI TARGETID `39627792911958938`. Use the full identifiers since several unrelated objects are called J0831.

| Earlier work | Earlier number or conclusion | This analysis |
|---|---|---|
| [Geier et al. 2019](https://arxiv.org/abs/1810.09321) and [Gentile Fusillo et al. 2021](https://arxiv.org/abs/2106.07669) | Hot subluminous and white dwarf candidate lists. EDR3 white dwarf probability 0.819, parallax 0.906 ± 0.140 mas | Same source. Gaia DR4 gives 0.778 ± 0.088 mas. |
| [Jiang et al. 2025, Fig. 12](https://arxiv.org/pdf/2509.01933#page=8) and [Tables B.1 and B.3](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/A%2BA/699/A212) | Estimated mass ≈ 0.2 Suns. Seven early DESI velocities. The authors discuss the **rank-5** solution at 62.568 min (rounded to 0.0435 d), with explicit uncertainty. | We reproduce K = 126.95 km/s and R² = 0.9850 using their time convention. Adding Sloan favors 85.68 min. |
| [Adamane Pallathadka et al. 2026](https://arxiv.org/pdf/2509.02906#page=6) | SDSS-V DR19 velocity variability statistic η = 37.75, subdwarf or pre-ELM candidate, mass estimate 0.18 Suns | The largest swing within 90 minutes is 221 km/s. Across the entire Sloan night it is 235 km/s. The DR20 extraction shares the Sloan photons. |
| [Kilic et al. 2026, Table 3](https://arxiv.org/pdf/2602.07246) | Photometric 14,197 ± 183 K, log g 5.93 ± 0.16. Spectroscopic 15,028 K, log g 5.76, mass 0.188 Suns | Adopt their mass and bracket the size using both gravities. The evolutionary state remains uncertain. |
| [Swan et al. 2026](https://arxiv.org/abs/2609.04314) and [velocity files](https://zenodo.org/records/23453342) | 13 DESI DR1 exposures. Fitting their arm velocities together with Sloan gives 85.67883 min | Remeasuring the 26 blue and red spectra gives 85.67927 min with Sloan. Same DESI photons in both reductions. |

The proposed contribution is a revised orbit. Priority is provisional. The [search record](JOURNAL.md) lists the identifier checks and the five early solutions. The most relevant earlier paper was absent from the object's SIMBAD bibliography when checked.

## How the measurements decide it

A star moving away shifts the same hydrogen absorption lines toward longer wavelengths. We fit Hα through Hδ in individual exposures. The observations cover 365 days. Sloan provides six 15-minute integrations on one night. DESI supplies 13 integrations of 300–1,582 seconds on seven other nights. These instruments, observing runs and photons are independent. Seven of the eight early DESI exposures are in Jiang’s sample. Exposure 82477 lasted 1,059 s in DR1, longer than the 900 s maximum described in the paper.

Fit one circular orbit to both, allowing a constant velocity offset for each instrument. Average the motion over each actual exposure. Search periods from 18 minutes to 48 hours, refining each leading peak. **χ²** adds the squared misses in units of each measurement's uncertainty. Smaller values mean a closer fit. Errors include a 15 km/s floor in quadrature. The 19-point fit has 14 residual degrees of freedom. Its low χ² gives no reason to shrink the errors.

| Data or challenge | χ² near 85.68 min | Best 18–60 min | Best 62.568–62.712 min |
|---|---:|---:|---:|
| Sloan alone, 6 | 0.72 | 0.76 | 75.93 |
| DESI alone, 13 | 5.51 | 34.47 | 120.23 |
| Six Sloan plus six DESI exposures outside Jiang’s seven | 1.72 | 8.65 | 134.81 |
| Six Sloan plus Jiang’s seven published velocities | 6.10 | 38.54 | 117.36 |
| Sloan and the 5 later DESI exposures, excluding all survey validation data | 0.92 | 3.25 | 112.49 |
| All 19 | 6.28 | 80.31 | 228.96 |
| All 19, floor doubled to 30 km/s | 2.44 | 27.55 | 92.00 |

**Why the wrong clocks look plausible.** Sloan's spacing lets a 19-minute orbit slip almost a full extra cycle between measurements. Each exposure would also smear most of that motion away. The 19-minute fit needs a speed near 820 km/s on Sloan alone. DESI's different spacings and exposure lengths break that tie. For the older 62.6-minute proposal, even the Sloan sequence alone gives a poor fit. The published value was rounded. We searched its whole rounding interval and wider neighborhoods around [all five archived fits](https://zenodo.org/records/15517675).

**The independent check.** With only DESI setting period, amplitude and phase, propagating their local covariance to the six Sloan times gives χ² = 0.77 for five residual degrees of freedom. The corresponding 80.85- and 91.12-minute solutions give 11.44 and 14.77. We fit only the Sloan offset in each transfer. No unique cycle count was predictable from Sloan alone.

**Why seven measurements left room for doubt.** With all eight early DESI integrations alone, the best local fits near 137.96, 85.68 and 62.64 minutes give χ² of 2.37, 3.33 and 12.05. With Jiang’s exact seven published velocities alone, the earlier period window still fits well (2.38). The eighth exposure matters. We used the actual exposure lengths and corrected midpoints for these orbit tests.

**Two ways to avoid circular reasoning.** Remove exactly Jiang’s seven exposures and the remaining twelve favor 85.67924 minutes, though 86.93047 is almost tied (χ² 1.94). Alternatively, discard all our DESI velocities and combine Jiang’s seven with Sloan. That gives 85.67937 minutes. The tests share Sloan, so their strengths cannot be multiplied. Both support revising the earlier period. Neither makes the last decimal secure.

**Can the fit predict a missing night?** We removed each night in turn and predicted its measurements from all the others. The 1–6 hour family beat both sub-hour orbits and random extra velocity scatter on **all eight nights**, even after doubling the error floor and adding a shared 20 km/s uncertainty per night. This tests the period range. The eight training sets overlap, so these are not eight independent confirmations of 85.68 minutes.

**Do other lines move the same way?** Pooling both telescopes, Hε and H9 each favor 85.68 minutes. H8 is effectively tied, slightly favoring 91.12 (12.237 versus 12.294 at 85.68). Together the three extra lines favor 85.68 (panel E). Their total mismatch is 48.0 versus 58.2 at 91.12, 64.8 at 80.85 and 215.9 for the earlier proposal. They share the original nights and wavelength calibration. Allowing an eccentric orbit changes the main fit’s χ² from 6.28 to 6.22, too little to require the extra parameters.

## Scale and uncertainty

| Quantity | Result and assumptions |
|---|---|
| Period | 85.67927 ± 0.00023 min **within the favored peak**. The floor doubled gives ±0.00041 min. Alternative line fits give 85.67879–85.67936 min. The nearby peaks below dominate the risk of scheduling on the wrong cycle. |
| Line-of-sight speed about the mean | 155 ± 8 km/s semi-amplitude, ±13 with the doubled floor. Line and pipeline choices span about 152–165 km/s. |
| Brightness and distance | Gaia DR4 G = 17.95, BP−RP = −0.069, absolute G ≈ 7.40 before extinction. Direct parallax inversion gives 4,190 light-years (3,770–4,720 at ±1σ). Subtracting the tentative −0.051 mas parallax bias gives 3,930. |
| Visible star | Extremely low-mass white dwarf or contracting precursor favored by earlier work. 0.078–0.095 solar radii at 0.188 solar masses from the two surface gravities. |
| Mass function | 0.0228 solar masses, 0.0195–0.0265 varying the local fit by one error. This measures a combination of the two masses and the tilt. |
| Companion | Minimum 0.133 solar masses for an edge-on orbit. The **minimum** ranges from 0.102 to 0.174 solar masses in a stress test, allowing 0.15–0.24 Suns for the primary, wider velocity errors and both daily aliases. No measured upper bound. |
| Separation | About 306,000 km in the minimum-mass case. A 0.30-solar-mass companion gives 351,000 km, slightly less than Earth to Moon, and a tilt of 36° from face-on. A 0.60-solar-mass companion gives 412,000 km and 24°. |

One illustration of why the difference matters is the predicted gravitational-wave frequency. Two bodies in a circular orbit radiate most strongly twice per turn. That gives 0.389 millihertz here, down from 0.532 at 62.64 minutes. For the illustrative 0.30-solar-mass companion, the face-on strain scale at 4,190 light-years is 3.5 × 10⁻²³ and the point-mass inspiral time about 355 million years. The stars would interact before that limit. We have measured neither waves nor orbital decay.

**Error budget and rival models.** The preferred period wins all eight leave-one-night-out searches, spanning 85.67915–85.67932 min. The night jackknife errors are 0.00014 min and 4.4 km/s, below the adopted local errors. Removing Hα from both telescopes gives 85.67936 min. Hα alone gives 85.67879 with much weaker separation from 80.85. A common instrumental offset gives 85.67931 min. The two daily aliases have joint χ² = 21.72 and 24.21. The best period above six hours gives 190.82.

**What if each night starts at a different velocity?** We repeated the search while allowing the wavelength calibration to shift all measurements on the same night together. Even if every night has a completely unknown offset, the motion *within* nights still favors about 86 minutes and strongly rejects 63 minutes. The exact number of turns between seasons is less secure.

| Zero-point assumption | χ² near 85.68 min | One fewer turn, 85.69 min | Near 80.85 min | Near 91.12 min | Near 62.6 min |
|---|---:|---:|---:|---:|---:|
| One constant per telescope | 6.28 | 180.74 | 21.72 | 24.21 | 228.96 |
| Plus a common 20 km/s error each night | 5.22 | 80.13 | 19.20 | 17.53 | 189.65 |
| Independent constant for every night | 4.26 | 6.12 | 13.80 | 9.91 | 149.42 |

Read across each row. Extra free offsets reduce the information in the data. In the last row the rival at 85.69412 minutes needs DESI offsets spanning 266 km/s versus 33 for the best fit. Excluding the one single-exposure night from the span gives 86 versus 30 km/s. These are required shifts, not measured calibration errors. The [original prior sensitivity analysis](REPRODUCE.md) assigned 40% weight to the 18–60 minute range in its skeptical variant. No model weight identifies the companion.

## Could the companion be an ordinary star?

**A second white dwarf is plausible.** The visible star alone constrains the period. At 0.188 solar masses and 0.078–0.095 solar radii, it would spill through its gravitational boundary below about 26–35 minutes for a 0.30-solar-mass companion. Across the companion masses tested the range is 24–36 minutes. This rules out a detached 19-minute orbit under those size assumptions, independently of the velocity fit.

An ordinary companion of 0.133 solar masses would have a radius of 0.159 Suns, a few percent larger than its own 0.153-solar-radius boundary. Lowering the primary mass and speed allows a minimum companion mass of 0.104 Suns at **85.68 minutes**, or 0.102 at **80.85 minutes**. A faint star can then fit the available space and the infrared measurements.

**The missing glow weighs against a cool star.** At 85.68 minutes the fitted Gaia semi-amplitude is 2.46 millimagnitudes, consistent with noise. Its approximate 95% upper bound is 6.25 millimagnitudes, below the 6.7 needed for 90% recovery in our single-frequency test. Efficient heating of an edge-on red dwarf could give roughly 50–100 millimagnitudes (55–92 in our illustrative models). Heat redistribution and atmospheric physics matter. A [recent formation study](https://arxiv.org/abs/2612.03980) also argues that ordinary low-mass companions struggle to eject the progenitor’s envelope. This is a model-dependent argument. The companion’s identity remains inconclusive.

An ordinary star could briefly block much of the visible star if we see the orbit nearly edge-on. We tested the three leading clocks at every phase in three usable TESS sectors. None passed the search threshold. In panel F we added artificial ten-minute eclipses at random times in the cycle. With **4 electrons per second from J0831 in the aperture**, all 256 total eclipses per sector were recoverable. Only 0, 65 and 32 of 256 shallow ones were recovered. The injected depths of 16%, 60% and 100% test ordinary-star eclipses. They do not constrain a small white dwarf blocking only about 2–3% of the light. A fainter primary or a grazing orbit weakens the constraint.

TESS is much less useful for tiny variations outside eclipse. The nearby star is about 26 times brighter in Gaia G and shares a TESS pixel. The 21,119 usable readings give an estimated sensitivity of 28 thousandths of a magnitude for the tidal signal at an assumed TESS magnitude of 18. We expect only 3–6. The independent brightness test is **inconclusive**.

## What could overturn it?

1. **Wrong cycle count.** The leading alternatives differ by roughly one extra or missing turn per day. A second night starting **27 hours** after the first separates them much better than one starting 24 hours later. We simulated each of five periods as true, with 4,096 random phases each, independent 40 km/s errors and four-minute integrations every five minutes. Success means beating all four rivals by at least 12 in χ². These fixed-period comparisons are unsuitable as an eclipse timetable.

   | Injected period | Two 2-hour runs, 27 h apart | Same, 24 h apart | One 4-hour run |
   |---|---:|---:|---:|
   | 85.68 min | 99.78% | 0% | 90.45% |
   | 80.85 min | 99.88% | 25.22% | 95.00% |
   | 91.12 min | 99.95% | 24.95% | 95.34% |
   | 62.57 min | 100% | 100% | 100% |
   | 19.50 min | 100% | 100% | 100% |

   A 100% entry means all simulated trials passed. This design tests daily aliases. The 85.67914 and 85.69412 minute fits with free nightly offsets differ by only 0.003 cycles after 27 hours. A repeat sequence about 90 days later separates them by 0.26 cycles. The 19.50-minute case is a timing control. A persistent phase drift or coherent non-sinusoidal signal would require a new fit.

2. **Line distortion instead of motion.** A spot on a rotating star of the estimated size would have only 66–80 km/s of equatorial speed at this period. A simple radial pulsation producing 155 km/s would require a 127,000 km excursion, larger than the star. Magnetic line changes, nonradial modes and unresolved composite spectra need phase-resolved line shapes. Gaia's nearest other source is 9.2″ away, with a brighter one 10.1″ away. RUWE is 0.96 with zero multi-peak fraction. A static blend cannot explain the reversals by itself. A moving unresolved contaminant or close pair in a triple remains possible.
3. **Wrong companion.** A cool spectrum, irradiation or a second set of lines could change the interpretation. A 0.30-solar-mass compact companion would induce a plausible tidal brightness variation of about 3–6 thousandths of a magnitude. The exact value depends on stellar structure and dilution.
4. **Weak light-curve evidence.** In 67 Gaia visits the twice-per-orbit amplitude is 4.53 thousandths of a magnitude (single-test p = 0.012). In 518 usable ZTF measurements it is 4.15 (p = 0.33). Gaia’s family p is 0.193 across 18 free-phase trials. A phase-constrained Gaia check is suggestive, sensitive to the fitted clock and unconfirmed by ZTF. The expected Doppler brightness effect of about one thousandth of a magnitude is below our sensitivity. No brightness measurement entered the orbit.

## How we found it

The [pre-search plan and complete rejection record](JOURNAL.md) distinguish detection from timing. Of 1,144 selected Sloan stars, 923 had a local sequence we could test. Four triggered. One was a known system, one had contaminated Hα, one showed a different slow brightness cycle and this one had ambiguous velocities. Of 240 simulated 30–50 minute systems, 165 triggered, only 69 recovered the correct clock to 5%, and only 35 survived all automated timing cuts with the right clock. The search misses faint, low-amplitude and poorly sampled pairs. It sets no population limit.

The repeat search found 903 stars with potential coverage in both archives. Of 634 eligible stars, 80 overlapped the original hunt. **Four of seven original secondary movers received new DESI checks.** J0831 had already been checked. The four-object review budget left J0913 and J1123 untested at that stage.

Correcting the errors for the three blue lines changes the secondary list to four including J0831. J1236 and J1442 remain, J1123 enters the follow-up set, and J0455, J0439 and J0913 fail the revised cut. J1123 was already a published magnetic white dwarf and binary candidate. Its DESI arms disagree. The only clear additional two-arm recovery remains the **known** 16.5-hour J1236−0444. The [journal](JOURNAL.md) records every disposition. [PR #26](https://github.com/EricHe98/astronomy-research/pull/26) covers MGAB-V1222 separately. Neither search establishes a new sub-hour binary.

[Reproduce the analysis](REPRODUCE.md) · [Measurements, fits, failed checks and hashes](evidence.json)

## External Handoff

- For the maintainer only, the [ELM Survey](https://arxiv.org/abs/2207.02998) team, including Warren Brown and Mukremin Kilic, is a natural specialist audience.
- Include Ziyue Jiang and the DESI EDR binary team as the authors of the earlier orbit proposal.
- Share the 19 velocities, exposure durations, time convention and all three leading periods.
- Request short, phase-resolved spectroscopy on separated nights and a search for the companion's lines.
- No outreach or submission has been made. A follow-up research note would need independent timing and classification.
