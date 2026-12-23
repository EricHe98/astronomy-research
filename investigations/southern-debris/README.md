# Three southern white dwarfs that faded for months — likely dust from disintegrating rocky bodies

**Probable · A metal-polluted white dwarf at declination −55° lost about 45% of its light in May 2018 and took months to recover.** Two telescopes saw it independently. SkyMapper in Australia measured the star 0.37–0.65 mag faint on four nights from 4 to 19 May, and Gaia measured 0.44 mag faint on 6 May, then a slow recovery through August and a second, shallower dip in April 2019. The star had been steady to a few hundredths of a magnitude for the previous three years. A second search channel, described below, turned up two more southern white dwarfs with the same signature: one faded by 1.35 mag over the first half of 2017, and one stayed roughly 0.3 mag faint from July 2018 into 2019.

These are candidates, not confirmed discoveries. Nobody has taken a spectrum during a fade, and nobody has resolved minute-scale transits that would prove debris is crossing the star. What the archives do establish is that the fades are real, they lasted months, and the usual impostors fit poorly. The September 2026 ZTF paper by [van Roestel and colleagues](https://arxiv.org/abs/2609.08923) brought confirmed debris-transit white dwarfs to 20, but ZTF stops around declination −30°, so none of these three could have appeared in it.

![Gaia and SkyMapper light curves for the three candidates, with a bright neighbour on the same axes](debris.png)

Dark points are Gaia DR4 visit photometry, pale squares its blue photometer, and red diamonds SkyMapper. The grey points are a bright neighbour measured in the very same Gaia transits, shifted for legibility. That neighbour never moves while the target fades, which is the single most useful check in the figure. SkyMapper blue points with wild outliers aren't plotted; Gaia's blue and red photometry is noisy at these magnitudes and occasionally contaminated, so we use it only to ask whether the fade is present at all.

## The three candidates

| | WD J2352−5459 | WD J0646−7107 | WD J0954−4540 |
|---|---|---|---|
| Gaia DR3/DR4 | 6497287883844626688 | 5266565932888683904 | 5411745104625657344 |
| Position (ICRS) | 358.01354, −54.98346 | 101.64410, −71.13109 | 148.69484, −45.67687 |
| G, absolute G | 18.47, 12.3 | 18.83, 12.0 | 19.27, 13.1 |
| Distance | ~175 pc (570 ly) | ~235 pc (770 ly) | ~170 pc (550 ly) |
| Atmosphere (Gaia XP) | **DZ, metal-polluted**, ~9,800 K | DA, ~10,000 K | DA, ~8,000 K |
| Deepest fade | 0.65 mag SkyMapper, 0.44 mag Gaia | 1.35 mag Gaia | 0.70 mag Gaia |
| Event | May–Aug 2018, again Apr 2019 | Jan–Aug 2017 | Jul 2018–mid 2019 |
| Independent check | SkyMapper caught the same event | SkyMapper only brackets it | SkyMapper 0.31 mag faint during the tail |
| Debris probability, nominal / skeptical | 90% / 75% | 85% / 65% | 85% / 70% |

Distances invert the Gaia DR4 parallax, so they're approximate. Temperatures and spectral types come from [Vincent and colleagues' XP classification](https://doi.org/10.1051/0004-6361/202347694); the DZ call for J2352−5459 carries probability 0.95 in that catalogue, with log Ca/He = −9.5. Probabilities in the last row are calibrated judgments from the impostor analysis below, not fitted posteriors, and we've rounded them hard on purpose.

**J2352−5459 is the strongest case** because it's metal-polluted and two instruments caught the event. Calcium in a helium atmosphere at 9,800 K doesn't survive long without supply, so something rocky has been accreting onto this star in the recent past by geological standards. SkyMapper's four faint nights sit in different images and mostly on one detector, but the other stars on that detector are normal to 0.01–0.02 mag, and the bright neighbour 20″ away is unchanged in both SkyMapper and Gaia. The fade isn't grey or strongly reddened at our precision: Gaia's blue photometer dropped 0.42 mag when G dropped 0.44.

**J0646−7107 faded deepest.** Gaia watched it slide from baseline in December 2016 to 0.27 mag faint in January, 0.72 in February, 1.35 mag — 71% of the light gone — on 27 February 2017, still 1.05–1.17 mag faint in May, then back to baseline by October. Eleven visits sit more than 0.1 mag below baseline, and the blue photometer tracks the fade, reaching 1.2 mag faint. The weakness is honest and simple: SkyMapper didn't observe it between 2015 and 2019, ASAS-SN doesn't carry it, and WISE can't separate it from neighbours. One instrument, however well behaved its controls, is one instrument.

**J0954−4540 stayed faint longest.** After four steady years it dropped in July 2018 and remained 0.17–0.50 mag faint at essentially every visit until mid-2019, with one visit at 0.70 mag. SkyMapper caught the tail: g = 19.72 on two nights in May 2019 against 19.41 the following January. That's a thin independent check — two nights against one — but it points the right way with the right size.

## How we searched

The sample is every [Gentile Fusillo et al. (2021)](https://doi.org/10.1093/mnras/stab2672) white dwarf with probability above 0.75, G < 19.5, and declination below +5°: 69,496 stars, of which 35,080 lie south of −30°, where ZTF couldn't look. We ran two channels over that southern sample and treated each as the other's reserved check.

1. **SkyMapper DR4.** We downloaded all photometry for 62,052 matched stars (1.55 million rows), kept clean g/r/i/v points, subtracted each star's median in each filter, and ranked nightly means by the deepest 30-day window and the second-deepest night. The screened denominator is 15,707 southern stars with at least five usable nights, not the full 35,080, and any sensitivity claim has to use that smaller number.
2. **Gaia DR4 variability summaries.** We queried `vari_summary` for all 35,080 southern stars; 7,806 are catalogued variables. Deep fades against a quiet baseline — maximum minus median above 0.25 mag, small median absolute deviation, no comparable brightening — left 56 candidates whose visit photometry we then inspected.

J2352−5459 came from the first channel and Gaia confirmed it. The other two came from the second, which is why SkyMapper's role for them is a check rather than the discovery. We didn't screen Gaia per-detector photometry or look for binaries; another investigation owns that ground, and narrow eclipsing systems that surfaced here were set aside as impostors rather than pursued.

### Benchmarks, injections, and what we can't claim

SkyMapper's cadence is sparse, and the benchmarks say so plainly. Of known debris systems in its footprint, ZTF J0347−1802 ranked 11th of 34,322 screened stars by 30-day dimming and ZTF J0328−1219 ranked 220th, while WD 1145+017, WD 1054−226, and WD J1013−0427 were unremarkable, and ZTF J1944−2451's event happened in 2024, after SkyMapper DR4 ends. [SBSS 1232+563](https://arxiv.org/abs/2501.02050) and ZTF J0923+4236 are too far north. So the SkyMapper channel recovers deep, long events and misses most shallow or brief activity.

Injections put numbers on that. Adding trapezoidal fades to real southern SkyMapper light curves, a 0.6 mag event is recovered 10% of the time at 30 days, 24% at 100 days, and 55% at 300 days; the median 100-day event contains no SkyMapper night at all. Gaia does far better: the same experiment on 117 randomly drawn southern controls recovers 85–91% of 100-day events deeper than 0.3 mag and about 98% at 300 days, while none of the 117 controls passed the candidate cuts on its own. That control result bounds the false-alarm rate from ordinary noise at roughly 1 in 120, which is a weak bound in absolute terms — the real filter is the astrophysical vetting below, not the cuts.

For scale, van Roestel and colleagues estimate events deeper than 25% at about 8×10⁻⁵ per white dwarf per year. Over Gaia's baseline and 35,080 southern stars that's of order ten deep events, of which our cuts and vetting would keep a handful. Finding three strong ones is unremarkable under that rate, which cuts both ways: the candidates don't need an exotic explanation, and we haven't exhausted the south.

## Impostors

- **Cataclysmic variables in a low state** are the serious rival, and the funnel was full of them — ASASSN-19ct, ASASSN-17ma, BW Scl, CP Tuc and others ranked alongside our candidates. The three survivors look different. Their absolute magnitudes (12.0–13.1) sit on the white dwarf cooling sequence rather than with accretion discs, their XP spectra classify as DA or DZ, and neither Gaia nor SkyMapper ever caught an outburst; the brightest excursions are 0.09–0.14 mag. A VY Scl-style low state also usually recovers to a flickering high state, not to years of millimagnitude quiet. We can't exclude a very low accretion-rate system without a spectrum, and that's most of the gap between our nominal and skeptical probabilities.
- **Eclipsing binaries** can't produce a fade that deepens over two months and recovers over five. The funnel contained genuine narrow eclipses — one star dropped 2.27 mag in a single Gaia visit and 0.89 mag on one SkyMapper night, with normal nights either side — and they look nothing like these events.
- **Instrumental artefacts** killed several otherwise good leads, which is why we trust the check. In three rejected cases Gaia's G band faded repeatedly while its blue photometer, measuring the same star seconds apart, stayed flat. Our three candidates fade in blue as well, and a bright neighbour in the same transits stays constant to a few millimagnitudes.
- **Blends and neighbours.** J2352−5459 has a G = 13.4 star 20″ away, which ruins ASAS-SN, TESS, and WISE for it but sits well outside Gaia's window and SkyMapper's PSF fit; both instruments measure that neighbour as constant during the event. The other two have no comparably bright close neighbour, and their RUWE values (1.00 and 1.03) show no astrometric trouble.
- **Spots, pulsation, and rotation** don't reach 0.7–1.35 mag for months in a cool white dwarf, and none of the three shows a period in the visit photometry.

Prior work is thin for all three, in a helpful way. SIMBAD lists only white dwarf catalogue papers for each, VSX has no entry at any of the three positions, and exact-identifier literature searches found nothing about variability or debris. Gaia DR4 does flag J2352−5459 as a variable white dwarf, which isn't surprising given the light curve. Priority is provisional, as always; catalogues can miss things.

## What would settle it

A single optical spectrum of each star would do most of the work: metal lines and the absence of emission would confirm the debris picture and kill the cataclysmic-variable alternative, while emission would kill ours. High-speed photometry is the other decisive test, but only if a star fades again — the known systems show minute-scale structure during events and often nothing between them. Cheap monitoring to catch the next event is therefore worth more than one deep look now. J0646−7107 additionally needs any independent photometry of its 2017 event; DECam archival frames may hold it, and NOIRLab's data lab was unreachable during this work, so that check remains open.

We aren't claiming composition, dust temperature, or an orbital scale for any of the three. WISE can't isolate these stars from their neighbours, so we have no infrared measurement worth quoting, and a fade depth by itself constrains almost nothing about the dust.

## External handoff

Send the three positions and this figure to the ZTF debris-transit team (van Roestel and colleagues, Caltech), whose southern boundary these stars sit below.
The Warwick white dwarf group (Gänsicke and colleagues) is the natural home for the spectroscopy, given their metal-polluted samples.
Ask first for one classification spectrum each; that's the cheapest decisive observation.
Mention that J0646−7107's 2017 event still lacks independent photometry and may sit in DECam frames.
We haven't contacted anyone, and nothing here should be read as a confirmed discovery.
