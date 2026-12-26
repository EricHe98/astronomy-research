# A reported southern dipper, and two provisionally novel fading white dwarfs

Philip P. Devine got to the best of these three stars first. In [*Closing Gaia DR4 Compact-Star Variability Blind Spots*](https://doi.org/10.5281/zenodo.24904919) (6 December 2026, `doi:10.5281/zenodo.24904919`), Devine publicly reported WD J2352−5459 — `GALEX J235203.2−545859`, Gaia `6497287883844626688` — as a southern episodic-dipping white dwarf with a 33.2% dip. My search found the same star independently, so this report isn't a discovery claim for it. What I can add is a multi-survey characterization of Devine's dipper, plus two provisionally novel southern fading white dwarfs, J0954−4540 and J0646−7107. I checked all 48 tables in Devine's supplement (`doi:10.5281/zenodo.24903799`) by Gaia identifier and found neither star there.

A white dwarf is the dense remnant left when a star like the Sun runs out of fuel. The leading explanation for these months-long fades is rocky material breaking up in orbit, with clouds of dust and rubble blocking part of the star as they pass in front of it. The northern context comes from [van Roestel and colleagues (2026, arXiv:2609.08923)](https://arxiv.org/abs/2609.08923), whose ZTF search brought confirmed debris-transit white dwarfs to 20 but stops around declination −30°, leaving the far south to other surveys. Their rate, about 8×10⁻⁵ events per white dwarf per year, applies to stars with `G < 19.5` and depths above 25%, so it isn't a blanket rate for every white dwarf or every shallow fade.

Two of their findings should temper my reading rather than decorate it. ZTF events generally redden as they fade, while J2352−5459's best-measured fade looks grey, and their events generally didn't recur over eight years, whereas J2352−5459 faded again, more shallowly, in 2019. Neither difference rules debris out — depth thresholds, cadence, and grain sizes all matter — but these candidates don't look exactly like the typical ZTF event, and I've kept that tension visible.

These are candidates, not confirmed debris systems. Nobody has taken a spectrum during a fade or resolved minute-scale transits. I use calibrated qualitative tiers below rather than headline percentages, because the optical likelihoods behind any percentage would be hand-assigned judgments, not measurements. A subjective sensitivity table lives in `JOURNAL.md` for readers who want to see how those judgments move; it doesn't carry the conclusions here.

Astronomers describe brightness in magnitudes, a backwards logarithmic scale on which larger numbers mean fainter objects. J2352−5459 lost about 45% of its light at the deepest SkyMapper measurement, and J0646−7107 lost nearly three quarters of its light in DECam. J0954−4540 needs more care: one low signal-to-noise Gaia visit reached 0.70 magnitudes, but its typical fade was 0.25 to 0.35 magnitudes. An ordinary eclipse, which would last hours, can't deepen and recover over months.

![Gaia, SkyMapper, and DECam light curves in J2352, J0954, J0646 order, with event insets and eROSITA limits](debris.png)

The figure doesn't plot Gaia BP at all. Fourteen BP readings sit more than 0.6 magnitudes brighter than baseline, the wildest at −6.24 magnitudes, so the previous version clipped them by its axis limits without saying so. Every BP point stays in `lightcurves.csv`; the other series aren't clipped by magnitude, open green stars mark DECam frames with calibration errors above 0.10 magnitudes, and the lower panel puts the eROSITA limits beside Rodriguez and colleagues' nearby cataclysmic variables.

## Three stars, three levels of confidence

**WD J2352−5459 is Probable debris, and it's Devine's star.** It's about 570 light-years away and around 9,800 kelvin. Gaia XP classifies it as a DZ with `P_DZ = 0.95` alongside `P_DC = 0.40`, which suggests metal pollution without making it a spectroscopic fact. Different telescopes saw the same 2018 fade independently: SkyMapper found the star 0.37 to 0.65 magnitudes faint over four nights, Gaia measured 0.44 magnitudes on 6 May 2018 and then watched a slow recovery and a shallower repeat in 2019, and DECam shows a flat baseline from 2013 through 2017 with the star recovered by November 2018. Outside the events it's quiet.

The fade also looks grey. Blue and red light dimmed by 0.65 and 0.65 magnitudes on 13 May, giving `Δ(g−r) = +0.001`, as an opaque debris cloud should produce but a typical reddening ZTF event wouldn't. The star jumped within a few hours twice during the event, which points to clumps rather than a smooth veil. If the XP metal classification holds up, calcium sinking out of sight within roughly 0.3 to 1 million years would mean comparatively recent rocky accretion. That still wouldn't prove dust remains in orbit today; the fade supplies that present-day piece.

**WD J0954−4540 is Suggestive.** This cooler star, around 8,000 kelvin and 550 light-years away, stayed faint for about a year, typically by 0.25 to 0.35 magnitudes. I shouldn't lean on its single 0.70-magnitude Gaia visit, because that visit has signal-to-noise of only 21 and a flat BP measurement. DECam caught the star faint in January 2019 and again that April and May, then back at baseline in July, and SkyMapper agrees. Both telescopes saw rapid shifts during the fade. Clumpy debris fits, but flickering from gas falling onto the star remains the honest alternative, and its crowded field near the Milky Way's plane adds uncertainty even though its own extinction is low.

**WD J0646−7107 is also Suggestive, and it really did fade.** Gaia watched ten visits run from 0.27 magnitudes faint in December 2016 to 1.35 magnitudes in February 2017, followed by recovery by August, and DECam measured it 1.37 to 1.60 magnitudes faint on two February nights. Its baseline is far noisier than the other two, most Gaia transits carry crowding flags, and one survey calls it extended. CatWISE detects W1 just 1.1 arcseconds away but doesn't detect W2 at all (`W1−W2 < −0.83`), so the infrared colour can't favour a cool star or galaxy over warm dust.

I also shouldn't make the blend story sound easier than it is. Gaia's astrometry shows no multiple peak (`ipd_frac_multi_peak = 0`, `RUWE = 1.00`), and cutout inspection showed no visible DECam centroid shift during a 1.6-magnitude fade. A contaminant 1.1 arcseconds away that supplied more than 70% of the baseline light should have moved that centroid. The noisy baseline (`χ²/dof = 10.3`) may instead reflect ZZ Ceti pulsation near 10–11 kK, unresolved crowding, or both. A blend remains a rival, but it isn't a comfortable one.

| | J2352−5459 | J0954−4540 | J0646−7107 |
|---|---|---|---|
| Gaia DR4 | 6497287883844626688 | 5411745104625657344 | 5266565932888683904 |
| Position | 358.01354, −54.98346 | 148.69484, −45.67687 | 101.64410, −71.13109 |
| G (DR4), distance | 18.52, ~175 pc (570 ly) | 19.32, ~170 pc (550 ly) | 18.87, ~235 pc (770 ly) |
| Type, temperature | XP DZ, ~9,800 K | DA, ~8,000 K | DA, ~10,000 K |
| Mass, radius | 0.53±0.04 M☉, ~1.45 R⊕ | 0.68±0.07 M☉, ~1.27 R⊕ | 0.55±0.06 M☉, ~1.48 R⊕ |
| Event | May–Aug 2018; again 2019 | Jul 2018–Jul 2019 | Dec 2016–Aug 2017 |
| Deepest | 0.65 mag (SkyMapper) | 0.70 mag, one weak Gaia visit | 1.60 mag (DECam g) |
| Tier | **Probable** (Devine 2026) | **Suggestive** | **Suggestive** |

Parameters come from Gaia DR4 and [Vincent and colleagues' XP classification](https://doi.org/10.1051/0004-6361/202347694); selection used the older Gentile Fusillo catalogue, and those columns aren't mixed into this table.

## The rival that mattered most, and the empty X-ray apertures

The serious overall alternative was a cataclysmic variable in a low state: a white dwarf pulling gas from a close companion, so a drop in the flow can dim the system for months. All three stars sit where ordinary cooling white dwarfs belong, and Gaia's spectra show no strong, broad hydrogen emission. Those spectra can't exclude a faint binary, however, so I looked in X-rays, where crashing gas usually gives itself away.

eROSITA counted zero soft photons from J2352−5459 in 127 seconds in May 2020 and zero from J0954−4540 in 138 seconds that June. A cataclysmic variable shining at 10³⁰ erg per second in X-rays would have left about 28 counts on the first star and 32 on the second, and only three of 23 known nearby systems sit below either limit (2.4×10²⁹ and 2.1×10²⁹ erg/s). J0646−7107 has the deepest eROSITA coverage, with seven counts in 1,458 seconds where the background alone predicts 6.5, for a limit of 7.5×10²⁸ erg/s. A catalogue source, `1eRASS J064618.3−710638`, sits 107.5 arcseconds away; it doesn't contaminate the aperture, but an earlier stale cache hid it and I'm not hiding that here.

I've demoted Chandra to qualitative corroboration. Its October 2023 pointing found no soft photons within 12 arcseconds of J2352−5459, with a rough limit of 1.35×10²⁹ erg/s — not below 1.3×10²⁹ — but each pointing has only one 10–11 count eROSITA calibrator, which doesn't establish a same-CCD transfer — J2352−5459 has zero Chandra counts, so its detector can't even be read from events — and I didn't apply exposure maps or off-axis enclosed-energy corrections. J0954−4540 sits 11.94 arcminutes off axis in its 2014 pointing, where an 8-arcsecond aperture misses roughly 40–50% of the point-spread function. Chandra therefore carries no quantitative weight anywhere in this report.

The eROSITA limits rule out persistent X-ray-bright accretion, at roughly 10³⁰ erg/s or more, at the 2020 epochs, and Chandra qualitatively says J2352−5459 still wasn't bright in 2023. They don't kill the impostor. A binary that never outbursts was always going to be a feeble accretor, and period bouncers and wind accretors hide below these limits comfortably. I also no longer charge J0954−4540 for full-Galaxy absorption: at 170 pc its extinction is `A_V ≈ 0.02`, so soft X-rays don't get a factor-of-a-few escape.

## Checks that came back empty, mixed, or unusable

SPHEREx didn't find warm dust around J2352−5459 in 536 usable images from 2025 and 2026; dust at 700 to 1,100 kelvin carries less than about 2% of its luminosity. That costs the debris case little, since confirmed systems often show no infrared excess. What it removes is a comfortable stellar or M-dwarf companion, not a brown-dwarf period-bouncer donor, which would shine at only about 2–10 µJy at 175 pc and isn't excluded. Known faint galaxies a few arcseconds away are sufficient to produce the earlier CatWISE excess once they're included in the fit, although SPHEREx can't cleanly separate a source 2.6 arcseconds away inside its roughly 6-arcsecond beam. The other two fields were too crowded to measure cleanly.

DECam's data-quality masks are clean under all 17 passing fade frames — 14 with `dm > 0.12` plus three J0954−4540 g frames without a DECam baseline. An earlier count of 18 wrongly included rejected frames. One normal 2013 baseline frame has flags in its aperture, and three baseline frames have flagged sky annuli. Gaia reads each star with a row of individual detectors over about 39 seconds, and J2352−5459's deepest visit is faint in all eight readings, just as J0646−7107's deepest visit is faint in all nine. J0954−4540 shows two single-detector dips of about +0.65 magnitudes during its fade; I can't dismiss those by pointing at baseline outliers, because the wild baseline outliers are mostly bright spikes, so they stay unresolved rather than claimed or discarded.

DECam did catch J2352−5459 misbehaving again over three nights in January 2022, when it was 0.088 magnitudes fainter on the third night than the second and brightened by 0.07 magnitudes in seven minutes. Nearby reference stars didn't move in the same way, so the variability looks real. It isn't proof of debris, though, because calibrating its absolute depth is uncertain and binary flickering can produce minute-scale changes too. Mosaic-2 shows a normal star in six usable frames from 2006 to 2010, which only says it wasn't sitting faint for four years.

ASAS-SN failed its own recovery test. Its 11,858 epochs for J2352−5459 sound decisive until you look for the fades we know happened and don't find them, largely because a neighbour sixty times brighter shares the beam. Its brightest nights don't agree between fields either, so I haven't used it to exclude outbursts. Gaia's astrometry is clean and shows no wide or massive companion, but a close, low-mass donor would barely move a white dwarf.

## What would settle it

A spectrum during another fade would settle more than any of these archival checks. Even an ordinary classification spectrum of each star is the cheapest next step, since metal lines without emission would strengthen the debris case while emission from accreting gas would kill it. Cheap monitoring should come alongside that work, because high-speed photometry only pays off when a star is actually fading. No archive holds a real spectrum of any of the three.

## How the search found them

These stars weren't cherry-picked. The sample began with 69,496 probable, sufficiently bright white dwarfs south of +5°, 35,080 of them south of −30° and beyond ZTF. SkyMapper screened 15,911 southern stars with enough nights and produced 74 candidates, while Gaia's variability summaries held 8,234 southern variables after identifier recovery and produced 76. Relaxed thresholds, recovered identifier changes, and controls brought the triage to 308 rows, with a reason for every multi-visit lead. The van Roestel rate makes one probable system and two weaker leads plausible at these depths, but their reddening and non-recurrence results mean I shouldn't treat that agreement as confirmation.

The specialist record lives in `JOURNAL.md`, with every number behind it in `followup.json`, `candidates.csv`, `lightcurves.csv`, `decam.csv`, and `triage.csv`. `REPRODUCE.md` explains how to rerun the search and every archival check.

## External handoff

Send the three positions and this figure to van Roestel and colleagues (ISTA / Amsterdam) and the Caltech-based ZTF debris-transit team, whose southern boundary these stars sit below, and cite Devine's prior report of J2352−5459 in that message.
The Warwick white dwarf group (Gänsicke and colleagues) is the natural home for the spectroscopy.
Ask first for one classification spectrum each, starting with J2352−5459.
Flag J0646−7107's W1 source and W2 non-detection explicitly; it may be a companion, dust, or crowding, and the colour can't choose.
I haven't contacted anyone, and nothing here is a confirmed discovery.
