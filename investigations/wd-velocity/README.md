# J0831+0013 · A probable 85.68-minute orbit

**A star about 4,200 light-years away appears to circle an unseen companion every 86 minutes.** [Jiang and colleagues](https://arxiv.org/pdf/2509.01933#page=8) showed that this star was moving back and forth and suggested about 63 minutes from seven measurements. They warned that more data were needed. We found those data in two public archives. In the first two Sloan exposures, the star's measured velocity rises by 150 km/s. The best fit near the published period predicts a fall.

The most telling comparison is in **panel A**. We used one telescope in Arizona to work out the orbit. Then we asked where the star's hydrogen lines should have been in six spectra from New Mexico. All six predictions land within the measurement errors after allowing one constant shift between instruments. The orange line shows how well the earlier period can do even when allowed to fit the New Mexico observations directly. This is a retrospective comparison. The New Mexico data first drew our attention to the star.

![Two spectrographs favor an 85.68-minute velocity cycle over a published period near 62.6 minutes. The lower panels compare additional hydrogen lines and show which simulated eclipses TESS could find.](orbit.png)

**What changes.** An orbital period and speed together put a lower limit on the companion's mass. For the published estimate of the visible star's mass, the companion must weigh at least about 0.13 Suns. An observer can now test a specific orbit. The [ELM Survey](https://arxiv.org/abs/2207.02998) and other teams studying how stars lose their outer layers can use this period and mass constraint to test which companions could have stripped this star.

**What remains open.** The hydrogen-line motion is **established**. A binary orbit near 85.68 minutes is **probable**. Nights are unevenly spaced, so about 81 and 91 minutes remain the strongest alternatives. The evidence for a second white dwarf is **inconclusive**. Only one star's motion is measured. TESS would probably have seen deep eclipses for the brightness we tested. Shallow eclipses could easily hide in the noise. We found no defensible sub-hour binary in the original search of 1,144 stars. This is a separate, retrospective orbital result for an already known candidate.

## What was known

The target is WDJ083107.92+001331.38, also GALEX J083107.8+001333, at 127.782986°, +0.225366° (Gaia DR3). Gaia source `3076962575704962176`, SDSS ID `74343343`, DESI TARGETID `39627792911958938`. Use the full identifiers since several unrelated objects are called J0831.

| Earlier work | Earlier number or conclusion | This analysis |
|---|---|---|
| [Geier et al. 2019](https://arxiv.org/abs/1810.09321) and [Gentile Fusillo et al. 2021](https://arxiv.org/abs/2106.07669) | Hot subluminous and white dwarf candidate lists. EDR3 white dwarf probability 0.819, parallax 0.906 ± 0.140 mas | Same source. Gaia DR4 gives 0.778 ± 0.088 mas. |
| [Jiang et al. 2025, §6.2 and Fig. 12](https://arxiv.org/pdf/2509.01933#page=8) | About 0.2 solar masses. Seven early DESI velocities, preferred 0.0435 days, with explicit uncertainty about the period | The best fit anywhere in the rounding interval gives χ² ≈ 229 on 19 measurements, versus 6.28 near 85.68 min. |
| [Adamane Pallathadka et al. 2026](https://arxiv.org/pdf/2509.02906#page=6) | SDSS-V DR19 velocity variability statistic η = 37.75, subdwarf or pre-ELM candidate, mass estimate 0.18 Suns | We see a 221 km/s change. The DR20 extraction shares the Sloan photons. |
| [Kilic et al. 2026, Table 3](https://arxiv.org/pdf/2602.07246) | Photometric 14,197 ± 183 K, log g 5.93 ± 0.16. Spectroscopic 15,028 K, log g 5.76, mass 0.188 Suns | Adopt their mass and bracket the size using both gravities. The evolutionary state remains uncertain. |
| [Swan et al. 2026](https://arxiv.org/abs/2609.04314) and [velocity files](https://zenodo.org/records/23453342) | 13 DESI DR1 exposures. Fitting their arm velocities together with Sloan gives 85.67883 min | Remeasuring the 26 blue and red spectra gives 85.67927 min with Sloan. Same DESI photons in both reductions. |

The proposed contribution is a revised orbit. Priority is provisional. The [search record](JOURNAL.md) lists the identifier checks and the five early solutions. The most relevant earlier paper was absent from the object's SIMBAD bibliography when checked.

## How the measurements decide it

A star moving away shifts the same hydrogen absorption lines toward longer wavelengths. We fit Hα through Hδ in individual exposures. The observations cover 365 days. Sloan provides six 15-minute integrations on one night. DESI supplies 13 integrations of 300–1,582 seconds on seven other nights. These instruments, observing runs and photons are independent. Some early DESI exposures overlap Jiang's work.

Fit one circular orbit to both, allowing a constant velocity offset for each instrument. Average the motion over each actual exposure. Search periods from 18 minutes to 48 hours, refining each leading peak. **χ²** adds the squared misses in units of each measurement's uncertainty. Smaller values mean a closer fit. Errors include a 15 km/s floor in quadrature. The 19-point fit has 14 residual degrees of freedom. Its low χ² gives no reason to shrink the errors.

| Data or challenge | χ² near 85.68 min | Best 18–60 min | Best 62.568–62.712 min |
|---|---:|---:|---:|
| Sloan alone, 6 | 0.72 | 0.76 | 75.93 |
| DESI alone, 13 | 5.51 | 34.47 | 120.23 |
| Sloan and the 5 later DESI exposures, excluding all survey validation data | 0.92 | 3.25 | 112.49 |
| All 19 | 6.28 | 80.31 | 228.96 |
| All 19, floor doubled to 30 km/s | 2.44 | 27.55 | 92.00 |

**Why the wrong clocks look plausible.** Sloan's spacing lets a 19-minute orbit slip almost a full extra cycle between measurements. Each exposure would also smear most of that motion away. The 19-minute fit needs a speed near 820 km/s on Sloan alone. DESI's different spacings and exposure lengths break that tie. For the older 62.6-minute proposal, even the Sloan sequence alone gives a poor fit. The published value was rounded. We searched its whole rounding interval and wider neighborhoods around [all five archived fits](https://zenodo.org/records/15517675).

**The independent check.** With only DESI setting period, amplitude and phase, propagating their local covariance to the six Sloan times gives χ² = 0.77 for five residual degrees of freedom. The corresponding 80.85- and 91.12-minute solutions give 11.44 and 14.77. We fit only the Sloan offset in each transfer. No unique cycle count was predictable from Sloan alone. Excluding all eight early DESI observations safeguards against reuse of Jiang's sample. The remaining eleven strongly distinguish 85.68 from 62.6 minutes but cannot by themselves exclude a short alias.

**Can the fit predict a missing night?** We removed each night in turn and predicted its measurements from all the others. The 1–6 hour family beat both sub-hour orbits and random extra velocity scatter on **all eight nights**, even after doubling the error floor and adding a shared 20 km/s uncertainty per night. This tests the period range. The eight training sets overlap, so these are not eight independent confirmations of 85.68 minutes.

**Do other lines move the same way?** Three more hydrogen lines outside the original fit each favor 85.68 minutes when combined across both telescopes (panel E). Their total mismatch is 48.0 versus 58.2 at 91.12, 64.8 at 80.85 and 215.9 for the earlier proposal. They share the original nights and wavelength calibration. Allowing an eccentric orbit changes the main fit’s χ² from 6.28 to 6.22, too little to require the extra parameters.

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

| Assumptions | Weight on 60–360 min among five models | Within that family, weights near 80.85 / 85.68 / 91.12 min |
|---|---:|---:|
| Equal family priors, 15 km/s floor | >99.9% | 0.04 / 99.94 / 0.01% |
| Skeptical priors, 30 km/s floor | 99.86% | 3.43 / 92.63 / 3.94% |
| Skeptical priors, 15 km/s floor plus 20 km/s shared per night | 99.99% | 0.09 / 99.69 / 0.22% |
| Skeptical priors, 30 km/s floor plus 20 km/s shared per night | 99.53% | 4.27 / 89.36 / 6.34% |
| DESI alone, skeptical priors, 15 km/s floor | 92.27% | 7.01 / 80.30 / 12.17% |

These are conditional sensitivity calculations. The five models are three period ranges, constant velocity and independent extra scatter. The skeptical prior puts just 1% on 60–360 minutes. We integrate over the frequencies searched. The three narrow windows need not sum to 100%. These numbers cannot identify the companion, distinguish all physical causes of a periodic signal or measure the survey-wide false-discovery rate. [Calculation details and full results](REPRODUCE.md).

## Could the companion be an ordinary star?

Possibly. In the central model a normal star of 0.133 solar masses would be about 0.159 solar radii in size, just larger than the 0.153 it could occupy without spilling gas. The difference is only 3–4%. Lowering the visible star’s mass and speed within our stress test lets a 0.104-solar-mass companion fit. Resolved UKIDSS infrared measurements also allow a faint companion. The result depends on how much infrared light we assign to the visible star.

Such a companion could briefly block much of the visible star if we see the orbit nearly edge-on. We tested the three leading clocks at every phase in three usable TESS sectors. None passed the search threshold. In panel F we added artificial ten-minute eclipses at random times in the cycle. With **4 electrons per second from J0831 in the aperture**, all 256 total eclipses per sector were recoverable. Only 0, 65 and 32 of 256 shallow ones were recovered. These are tests of repeating patterns at the favored period. A fainter primary or a grazing orbit weakens the constraint.

TESS is much less useful for tiny variations outside eclipse. The nearby star is about 26 times brighter in Gaia G and shares a TESS pixel. The 21,119 usable readings give an estimated sensitivity of 28 thousandths of a magnitude for the tidal signal at an assumed TESS magnitude of 18. We expect only 3–6. The independent brightness test is **inconclusive**.

## What could overturn it?

1. **Wrong cycle count.** This is the biggest threat to the exact period. The daily aliases differ by roughly one extra or missing turn per day. The start time of a second night matters. In a simulation with 40 km/s errors, two two-hour runs starting 27 hours apart separated the five tested periods in 99.8% of trials. Exactly 24 hours apart, none cleared the same margin. Four hours in one night worked in 90%. These figures assume one of five fixed clocks and independent errors. A persistent phase drift or coherent non-sinusoidal residuals would require a new orbit fit. These results are unsuitable as an eclipse timetable.
2. **Line distortion instead of motion.** A spot on a rotating star of the estimated size would have only 66–80 km/s of equatorial speed at this period. A simple radial pulsation producing 155 km/s would require a 127,000 km excursion, larger than the star. Magnetic line changes, nonradial modes and unresolved composite spectra need phase-resolved line shapes. Gaia's nearest other source is 9.2″ away, with a brighter one 10.1″ away. RUWE is 0.96 with zero multi-peak fraction. A static blend cannot explain the reversals by itself. A moving unresolved contaminant or close pair in a triple remains possible.
3. **Wrong companion.** A cool spectrum, irradiation or a second set of lines could change the interpretation. A 0.30-solar-mass compact companion would induce a plausible tidal brightness variation of about 3–6 thousandths of a magnitude. The exact value depends on stellar structure and dilution.
4. **Weak light-curve evidence.** In 67 Gaia visits the twice-per-orbit amplitude is 4.53 thousandths of a magnitude (single-test p = 0.012). In 518 usable ZTF measurements it is 4.15 (p = 0.33). We tested several clocks and both harmonics. A phase-constrained Gaia check is suggestive, sensitive to the fitted clock and unconfirmed by ZTF. The expected Doppler brightness effect of about one thousandth of a magnitude is below our sensitivity. No brightness measurement entered the orbit.

## How we found it

The [pre-search plan and complete rejection record](JOURNAL.md) distinguish detection from timing. Of 1,144 selected Sloan stars, 923 had a local sequence we could test. Four triggered. One was a known system, one had contaminated Hα, one showed a different slow brightness cycle and this one had ambiguous velocities. Of 240 simulated 30–50 minute systems, 165 triggered, only 69 recovered the correct clock to 5%, and only 35 survived all automated timing cuts with the right clock. The search misses faint, low-amplitude and poorly sampled pairs. It sets no population limit.

We then checked 903 stars with potential repeat coverage in both archives. Of the 634 that passed the exposure-count cuts, 80 overlapped the original hunt. Of four additional strong Sloan movers checked against DESI, the only one with clear motion in both DESI arms was the **known** 16.5-hour binary J1236−0444. The [journal](JOURNAL.md) accounts for the others and the separate 3.12-hour brightness signal of MGAB-V1222. Neither search establishes a new sub-hour pair.

[Reproduce the analysis](REPRODUCE.md) · [Measurements, fits, failed checks and hashes](evidence.json)

## External Handoff

- For the maintainer only, the [ELM Survey](https://arxiv.org/abs/2207.02998) team, including Warren Brown and Mukremin Kilic, is a natural specialist audience.
- Include Ziyue Jiang and the DESI EDR binary team as the authors of the earlier orbit proposal.
- Share the 19 velocities, exposure durations, time convention and all three leading periods.
- Request short, phase-resolved spectroscopy on separated nights and a search for the companion's lines.
- No outreach or submission has been made. A follow-up research note would need independent timing and classification.
