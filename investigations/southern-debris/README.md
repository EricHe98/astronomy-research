# Southern white dwarfs that faded for months — one probable debris system, two weaker leads

**Probable · A metal-polluted white dwarf at declination −55° lost about 45% of its light in May 2018, and two telescopes saw it.** SkyMapper measured WD J2352−5459 0.37–0.65 mag faint over four nights, Gaia saw 0.44 mag on 6 May with a slow recovery and a shallower repeat in 2019, and archival DECam pins a flat baseline from 2013 through 2017 and a recovered star by November 2018. A second white dwarf, J0954−4540, stayed faint for a year in Gaia, SkyMapper, and DECam. A third, J0646−7107, really did fade by about 1.5 mag — DECam settles that — but its infrared excess and noisy baseline mean I no longer call it probable debris.

These aren't confirmed discoveries. Nobody has resolved minute-scale transits or taken a spectrum during a fade, although DECam did catch the main target changing by 0.07 mag in seven minutes in 2022. ZTF's September 2026 paper ([van Roestel and colleagues](https://arxiv.org/abs/2609.08923)) brought confirmed debris-transit white dwarfs to 20, but ZTF stops around −30°, so it couldn't have seen any of these.

![Gaia, SkyMapper, and DECam light curves, with event insets and a Gaia neighbour](debris.png)

Nothing in the figure gets clipped by magnitude. Gaia's blue photometer is cut only on signal-to-noise, SkyMapper bands without a baseline aren't self-subtracted, and DECam stars are forced photometry calibrated on the same detector in each frame. The grey neighbour, measured in the same Gaia transits, doesn't move while the targets fade. A narrow eclipse would look like one faint visit between normal ones; these events deepen and recover over months, which is the comparison the grey one-hour eclipse marker in each event panel is there to make.

| | J2352−5459 | J0954−4540 | J0646−7107 |
|---|---|---|---|
| Gaia DR4 | 6497287883844626688 | 5411745104625657344 | 5266565932888683904 |
| Position | 358.01354, −54.98346 | 148.69484, −45.67687 | 101.64410, −71.13109 |
| G (DR4), distance | 18.52, ~175 pc (570 ly) | 19.32, ~170 pc (550 ly) | 18.87, ~235 pc (770 ly) |
| Type, temperature | **DZ**, ~9,800 K | DA, ~8,000 K | DA, ~10,000 K |
| Mass, radius | 0.53±0.04 M☉, ~1.45 R⊕ | 0.68±0.07 M☉, ~1.27 R⊕ | 0.55±0.06 M☉, ~1.48 R⊕ |
| Event | May–Aug 2018; again 2019 | Jul 2018–Jul 2019 | Dec 2016–Aug 2017 |
| Deepest | 0.65 mag (SkyMapper) | 0.70 mag (Gaia) | 1.60 mag (DECam g) |
| Debris probability | 96% / 78% | 80% / 41% | 40% / 10% |

Parameters come from Gaia DR4 and [Vincent and colleagues' XP classification](https://doi.org/10.1051/0004-6361/202347694); selection used the older Gentile Fusillo catalogue, and those columns aren't mixed into this table. Probabilities are nominal and skeptical, from the explicit odds model in `JOURNAL.md`.

## What each star actually shows

**J2352−5459 carries the case.** It's metal-polluted, with a DZ probability of 0.95 and strong ultraviolet blanketing in GALEX (FUV 21.05, NUV 20.14). Calcium settling in a 9,800 K helium atmosphere takes roughly 0.3–1 Myr, so the metals prove accretion within the last million years or so, not dust in orbit today. The fade supplies the second, separate piece. It's consistent with grey extinction: on 13 May 2018 SkyMapper gave Δg = +0.65±0.02 and Δr = +0.66±0.04, while Gaia's blue band tracked G almost exactly. Two hour-scale jumps during the event (7.5σ and 9.3σ in 1.8–4.2 hours) suggest clumpy structure rather than a smooth veil. Outside the event the star is quiet (χ²/dof 1.23 outside MJD 58200–58750), and 72 usable DECam frames from 2013 to 2021 show baseline scatter of 0.02–0.04 mag per band.

Four later archival checks tightened this considerably, and two of them are nulls. eROSITA recorded no soft X-ray counts at all from either main star, which limits J2352−5459 below 2.4×10²⁹ erg/s — a typical cataclysmic variable would have left about 28 counts there. SPHEREx images from 2025 and 2026 don't show warm dust once the galaxies a few arcseconds away are fitted, and those galaxies turn out to explain the suspicious CatWISE source. DECam's data-quality masks are clean under every fade frame, and Gaia's individual detectors see the deepest visit faint in all eight readings rather than in one bad one. None of that excludes a very low-accretion binary, which is why the skeptical probability stays well short of certainty.

**J0954−4540 is now well covered, not thinly checked.** DECam caught it 0.25 mag faint in r in January 2019, 0.13–0.34 mag faint across r/i/z/Y in April and May, and back at baseline in July, against flat 2016 and 2018 frames calibrated the same way. SkyMapper agrees: g = 19.72 on two May 2019 nights against 19.41 on 20 December 2019, plus an r point 0.33 mag below its synthetic XP baseline. DECam independently sees the rapid structure: r jumped from +0.26 to +0.12 mag in a day in January with g moving in lockstep, and i moved 0.11 mag in a day that May on the same detector. Five Gaia intra-day jumps occur only during the fade, and one visit briefly returned near baseline before dropping again within hours. That behaviour fits clumpy debris, though flickering remains the honest alternative. eROSITA found no soft counts here either, below 2.1×10²⁹ erg/s received, but this star's low Galactic latitude means absorption could be hiding some of it, and no DECam pointing since 2021 has actually put it on a detector. The star sits at Galactic latitude +6.9° with line-of-sight E(B−V) = 0.17, so its temperature carries extra uncertainty, and VHS classifies it as extended, as it often does for faint crowded stars.

**J0646−7107 faded, but I can't cleanly say why.** Gaia watched ten visits — not eleven; an eleventh faint point in 2015 is a common-mode glitch shared with its neighbour — run from +0.27 mag on 2 December 2016 to +1.35 mag on 27 February 2017, recovering by August. DECam removes any doubt about the event itself: 1.37–1.60 mag faint in g and r on 21 and 23 February 2017, 0.73 mag faint in i that May, flat in 2015, 2016, and 2019–2021. The centroid doesn't shift in the faint frames and no neighbour appears within 5″, so the fading source is the target. The problems sit elsewhere. Its baseline scatter gives χ²/dof = 10.3 with five intra-day jumps, most Gaia transits carry crowding flags, CatWISE detects a W1 excess at 1.1″ with a colour that favours a cool star or galaxy over warm dust, and VHS calls it extended. At ~10,000 K it also sits near the cool edge of the DAV instability strip, which could explain baseline scatter without explaining a 1.5 mag fade. A faint red companion, and therefore a low-state cataclysmic variable, can't be excluded. It's a lead worth a spectrum, not a probable debris system.

## Search, benchmarks, and completeness

The sample is every Gentile Fusillo white dwarf with probability above 0.75, G < 19.5, and declination below +5°: 69,496 stars, 35,080 of them south of −30°. SkyMapper DR4 screened 15,911 southern stars with at least five usable nights and gave 74 candidates. Gaia DR4 variability summaries held 7,806 southern variables and gave 56, with relaxed thresholds, recovered identifier changes, and controls taking the documented triage to 308 rows in `triage.csv`. Every multi-visit lead has a reason there; shallow recurrent faders stay listed as a lower tier instead of disappearing.

Gaia's cuts pass WD 1145+017, ZTF J0328−1219, ZTF J0923+4236, and ZTF J0347−1802. They miss SBSS 1232+563 by 0.003 mag, miss WD J1013−0427 on baseline scatter, and miss WD 1054−226 because its Gaia fade is only 0.07 mag. SkyMapper ranked ZTF J0347−1802 11th and J0328−1219 220th, and saw little of the rest. Corrected injections — per-exposure, medians re-subtracted, events drawn over the full survey, with detection-limit dropout — recover a 0.6 mag SkyMapper event 6%, 18%, and 38% of the time at 30, 100, and 300 days among screened stars, roughly half that across the full south. Gaia recovers 90% of 100-day and 97% of 300-day events at that depth, but only conditional on a star entering `vari_summary`, which holds 22% of the south and 18% at the faint end. I don't quote that as survey completeness.

At van Roestel's rate of about 8×10⁻⁵ deep events per white dwarf per year, the southern sample and Gaia's baseline expect roughly 15 events before completeness. Finding one probable system and two weaker leads is consistent with that rate and with much of the south still unexamined.

## Impostors

- **Low-state cataclysmic variables** still dominate the skeptical probabilities, just less comfortably than before. All three stars sit on the cooling sequence, never outburst, and their Gaia XP spectra exclude only strong broad Hα emission, while eROSITA now excludes ordinary accretion rates for the two main stars. What's left is a genuinely low-accretion system — a period bouncer or wind accretor — and that can't be ruled out without a spectrum. The funnel contained at least 18 known variables among 308 triaged leads, so the odds model anchors the CV prior to that experience rather than to optimism.
- **Eclipses** can't deepen over two months and recover over five. The triage contains genuine isolated dips, and they look different.
- **Artefacts** would need to fool Gaia and DECam, and for two stars SkyMapper as well, while sparing same-transit neighbours, same-detector check stars, every DECam data-quality mask, and each of Gaia's detectors separately.
- **Blends** remain real for J0646−7107, possible for J0954−4540, and unlikely for J2352−5459. Its VHS colours show no red excess, and SPHEREx attributes the infrared flux around it to known DES galaxies rather than to a companion, though a 6″ beam can't fully separate a source 2.6″ away.
- **Pulsation, spots, and rotation** don't reach these depths for months, although DAV pulsation may well add J0646−7107's baseline scatter. Scan-angle proxies at 63 and 182.6 days show no meaningful correlation for any of the three.

No archival spectrum exists for any of them in the ESO archive, CRTS has no counterpart, and SIMBAD and VSX list nothing about variability. ATLAS forced photometry wasn't checked because it needs an account.

A classification spectrum of each star is the cheapest decisive step: metal lines without emission would strengthen the debris case, while emission would kill it. Cheap monitoring matters next, because high-speed photometry only pays off during another fade, and the 2022 DECam sequence suggests shallow events may be more common than the deep ones.

## External handoff

Send the three positions and this figure to the ZTF debris-transit team (van Roestel and colleagues, Caltech), whose southern boundary these stars sit below.
The Warwick white dwarf group (Gänsicke and colleagues) is the natural home for the spectroscopy.
Ask first for one classification spectrum each, starting with J2352−5459.
Flag J0646−7107's infrared excess explicitly; it may be a companion rather than dust.
I haven't contacted anyone, and nothing here is a confirmed discovery.
