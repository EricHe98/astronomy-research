# Three southern stars that faded for months

A systematic search of the southern sky has turned up three white dwarfs that lost a large share of their light for months at a time, then recovered. A white dwarf is the dense remnant left when a star like the Sun runs out of fuel, with much of the star's mass packed into a body roughly Earth's size. The leading explanation for at least the best of these fades is rocky material breaking up in orbit around the star. As clouds of dust and rubble pass in front of it, they block part of its light; astronomers call that passage a debris transit, much as a planet transits when it crosses its star.

These are candidates, not confirmed discoveries. One star makes a strong case, a second favours debris without settling it, and a third unquestionably faded for unclear reasons. Nobody has taken a spectrum during a fade or resolved minute-scale dips.

Astronomers describe brightness in magnitudes, a backwards scale on which larger numbers mean fainter objects. The scale is logarithmic, so these changes aren't subtle: J2352−5459 lost about 45% of its light at the deepest SkyMapper measurement, while Gaia's deepest visits imply something blocked about half of J0954−4540's light and nearly three quarters of J0646−7107's. An ordinary eclipse, which would last hours, can't deepen and recover over months.

![Gaia, SkyMapper, and DECam light curves, with event insets and a Gaia neighbour](debris.png)

Nothing in the figure gets clipped by magnitude. The grey neighbour, measured in the same Gaia transits, doesn't move while the targets fade, and the narrow grey marker in each event panel shows how brief an ordinary eclipse would look by comparison.

## Three stars, three levels of confidence

The odds below weigh debris against a binary, a blend with another source, an artefact, and an eclipse. "Skeptical" isn't a different measurement; it's the same evidence with deliberately unfavourable starting assumptions, halving the prior chance of debris while tripling every rival.

**WD J2352−5459 carries the case, at 99% nominal and 93% skeptical.** It's about 570 light-years away, around 9,800 kelvin, and metal-polluted, meaning its atmosphere contains calcium and similar elements that shouldn't survive there for long. Different telescopes saw the same 2018 fade independently. SkyMapper found the star 0.37 to 0.65 magnitudes faint over four nights, Gaia measured 0.44 magnitudes on 6 May 2018 and then watched a slow recovery and a shallower repeat in 2019, and DECam shows a flat baseline from 2013 through 2017 with the star recovered by November 2018. Outside the events it's quiet.

The fade also looks grey: blue and red light dimmed by nearly the same amount (0.65 and 0.66 magnitudes on 13 May), as an opaque debris cloud should produce. The star jumped within a few hours twice during the event, which points to clumps rather than a smooth veil. Its metals are separate evidence: calcium sinks out of sight within roughly 0.3 to 1 million years, so the star has swallowed rocky material comparatively recently. That doesn't prove dust remains in orbit today, though. The fade supplies that present-day piece.

**WD J0954−4540 is plausible but less secure, at 90% nominal and 60% skeptical.** This cooler star, around 8,000 kelvin and 550 light-years away, stayed faint for about a year, from July 2018 to July 2019, reaching 0.70 magnitudes in Gaia. DECam caught it faint in January 2019 and again that April and May, then back at baseline in July, and SkyMapper agrees with that picture. Both telescopes saw rapid shifts during the fade, including a Gaia visit where the star briefly returned near normal before dropping again within hours. Clumpy debris fits well, but flickering from gas falling onto the star remains the honest alternative. Its crowded field near the Milky Way's plane adds uncertainty.

**WD J0646−7107 really did fade, but it falls to 63% nominal and 22% skeptical.** The event itself isn't in doubt. Gaia watched ten visits run from 0.27 magnitudes faint in December 2016 to 1.35 magnitudes in February 2017, followed by recovery by August, and DECam measured it 1.37 to 1.60 magnitudes faint on two February nights. The problem is everything around the event. Its baseline is far noisier than the other two, most Gaia transits carry crowding flags, and one survey calls it extended rather than point-like. An infrared source just 1.1 arcseconds away — an arcsecond is a tiny angle on the sky — has colours favouring a cool star or galaxy over warm dust. Pulsation may add baseline scatter, but it can't explain a 1.5-magnitude fade. The investigator therefore no longer calls this one probable debris; a blend, rather than a binary, is its main rival.

| | J2352−5459 | J0954−4540 | J0646−7107 |
|---|---|---|---|
| Gaia DR4 | 6497287883844626688 | 5411745104625657344 | 5266565932888683904 |
| Position | 358.01354, −54.98346 | 148.69484, −45.67687 | 101.64410, −71.13109 |
| G (DR4), distance | 18.52, ~175 pc (570 ly) | 19.32, ~170 pc (550 ly) | 18.87, ~235 pc (770 ly) |
| Type, temperature | **DZ**, ~9,800 K | DA, ~8,000 K | DA, ~10,000 K |
| Mass, radius | 0.53±0.04 M☉, ~1.45 R⊕ | 0.68±0.07 M☉, ~1.27 R⊕ | 0.55±0.06 M☉, ~1.48 R⊕ |
| Event | May–Aug 2018; again 2019 | Jul 2018–Jul 2019 | Dec 2016–Aug 2017 |
| Deepest | 0.65 mag (SkyMapper) | 0.70 mag (Gaia) | 1.60 mag (DECam g) |
| Debris probability | 99% / 93% | 90% / 60% | 63% / 22% |

Parameters come from Gaia DR4 and [Vincent and colleagues' XP classification](https://doi.org/10.1051/0004-6361/202347694); selection used the older Gentile Fusillo catalogue, and those columns aren't mixed into this table. Probabilities are nominal and skeptical, from the explicit odds model in `JOURNAL.md`.

## The rival that mattered most, and the empty X-ray apertures

The serious overall alternative was a cataclysmic variable in a low state: a white dwarf pulling gas from a close companion. Accretion is that matter falling in and releasing energy as it lands, so a drop in the flow can dim the system for months. All three stars sit where ordinary cooling white dwarfs belong, none has shown an outburst, and Gaia's spectra show no strong, broad hydrogen emission. Those spectra can't exclude a faint binary, however, so the investigator looked in X-rays, where crashing gas usually gives itself away.

An aperture is the small circle on the sky within which X-ray photons get counted. eROSITA counted zero soft photons from J2352−5459 in 127 seconds in May 2020 and zero from J0954−4540 in 138 seconds that June. A cataclysmic variable shining at 10³⁰ erg per second in X-rays would have left about 28 counts on the first star and 32 on the second, and only three of 23 known nearby systems in that dataset sit below either limit. A Chandra pointing in October 2023 then found no soft photons within 12 arcseconds of J2352−5459 either, pushing its limit below 1.3×10²⁹ erg per second, while an older Chandra observation of J0954−4540 gave a comparable limit in a more crowded field whose background is trusted less. J0646−7107 actually has the deepest eROSITA coverage, with seven counts in 1,458 seconds where the background alone predicts 6.5; a typical cataclysmic variable would have left well over a hundred.

That rules out ordinary accretion for all three, but it doesn't kill the impostor. A binary that never outbursts was always going to be a feeble accretor, and genuinely low-flow systems — period bouncers and wind accretors — hide below these limits comfortably. The X-ray observations also weren't taken during the fades, so they constrain the stars' usual state. Material along J0954−4540's crowded line of sight can absorb soft X-rays, while J2352−5459 doesn't get that escape.

## Checks that came back empty, mixed, or unusable

SPHEREx didn't find warm dust around J2352−5459 in 536 usable images from 2025 and 2026; dust at 700 to 1,100 kelvin carries less than about 2% of its luminosity. That costs the debris case little, since confirmed systems often show no infrared excess, but it removes a comfortable red companion. It also explains an earlier CatWISE infrared source 2.6 arcseconds away: known faint galaxies a few arcseconds from the star are sufficient to produce the apparent excess once they're included in the fit. SPHEREx can't cleanly separate a source 2.6 arcseconds away inside its roughly 6-arcsecond beam, though, so "the neighbours are sufficient" is the honest claim, not "the source has been resolved away." The other two fields were too crowded to measure cleanly.

DECam's data-quality masks, which flag bad pixels, are clean under all 18 fade frames; the only flagged frame among 145 is a normal 2013 baseline image. Gaia reads each star with a row of individual detectors over about 39 seconds, and J2352−5459's deepest visit is faint in all eight readings, just as J0646−7107's deepest visit is faint in all nine. One bad detector therefore didn't invent a fade, although snapshots that brief were unlikely to catch a minute-scale transit. Two tempting single-detector dips for J0954−4540 were set aside because its baseline produces even wilder outliers.

DECam did catch J2352−5459 misbehaving again over three nights in January 2022, when it was 0.088 magnitudes fainter on the third night than the second and brightened by 0.07 magnitudes in seven minutes. Nearby reference stars didn't move in the same way, so the variability looks real. It isn't proof of debris, though, because calibrating its absolute depth is uncertain and binary flickering can produce minute-scale changes too; the odds model counts it for neither side. Mosaic-2 shows a normal star in six usable frames from 2006 to 2010, which only says it wasn't sitting faint for four years.

ASAS-SN failed its own recovery test. Its 11,855 epochs for J2352−5459 sound decisive until you look for the fades we know happened and don't find them, largely because a neighbour sixty times brighter shares the same beam. It therefore isn't evidence about fades at all, though a large outburst probably wouldn't have hidden. Gaia's astrometry — the precise tracking of each star's position — is clean and shows no wide or massive companion. A close, low-mass donor would barely move a white dwarf, however, so this doesn't close the relevant binary case.

## What would settle it

A spectrum during another fade would settle more than any of these archival checks. Even an ordinary classification spectrum of each star is the cheapest next step, since metal lines without emission would strengthen the debris case while emission from accreting gas would kill it. Cheap monitoring should come alongside that work, because high-speed photometry — rapid-fire brightness measurements — only pays off when a star is actually fading and can reveal the minute-scale structure of individual clumps. No archive holds a real spectrum of any of the three.

## How the search found them

These stars weren't cherry-picked. The sample began with 69,496 probable, sufficiently bright white dwarfs south of +5°, 35,080 of them south of −30° and beyond the northern ZTF survey. SkyMapper screened 15,911 southern stars with enough nights and produced 74 candidates, while Gaia's variability summaries held 7,806 southern variables and produced 56. Relaxed thresholds, recovered identifier changes, and controls brought the triage to 308 rows, with a reason for every multi-visit lead. At least 18 known variables in that funnel helped anchor the odds against optimism, while known debris systems tested what the cuts could and couldn't recover. Finding one probable system and two weaker leads fits the known rate of deep events and leaves plenty of sky still to check.

The specialist record lives in `JOURNAL.md`, with every number behind it in `followup.json`, `candidates.csv`, `lightcurves.csv`, `decam.csv`, and `triage.csv`. `REPRODUCE.md` explains how to rerun the search and every archival check.

## External handoff

Send the three positions and this figure to the ZTF debris-transit team (van Roestel and colleagues, Caltech), whose southern boundary these stars sit below.
The Warwick white dwarf group (Gänsicke and colleagues) is the natural home for the spectroscopy.
Ask first for one classification spectrum each, starting with J2352−5459.
Flag J0646−7107's infrared excess explicitly; it may be a companion rather than dust.
I haven't contacted anyone, and nothing here is a confirmed discovery.
