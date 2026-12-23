# Journal

## Boundaries and choices

The expanded Gaia search for white dwarf binaries belongs to another investigation, so this work never screened per-detector Gaia photometry and never claimed a binary candidate. Narrow eclipsing systems that surfaced in visit photometry were recorded as impostors and left alone. The niche chose itself once we read the recent literature: [Bhattacharjee et al. (2025)](https://arxiv.org/abs/2502.05502) and [van Roestel et al. (2026)](https://arxiv.org/abs/2609.08923) both used ZTF, which covers declination above about −30°, so a southern search with SkyMapper and Gaia wasn't repeating anyone.

Thresholds weren't pre-registered. The SkyMapper ranking came first and its cuts were adjusted once, from a stricter version that screened only 11,199 southern stars to the version that screens 15,707; J2352−5459 led the non-variable ranking in both. Gaia visit photometry hadn't been opened for any candidate before that ranking existed, and SkyMapper photometry for the Gaia-channel candidates wasn't examined until their Gaia events were in hand. That's the sense in which each channel checked the other, and it's weaker than a frozen protocol.

## Funnel

| Stage | SkyMapper channel | Gaia summary channel |
|---|---|---|
| Southern sample | 35,080 | 35,080 |
| With usable data | 15,707 screened (≥5 nights) | 7,806 catalogued variables |
| Candidates inspected | 73 | 56 |
| Visit photometry fetched | all 73 | all 56 |
| Survivors | 1 | 2 |

Known cataclysmic variables dominated the top of the SkyMapper ranking, as expected. VSX identified most of them, and Gaia's classifier caught others. Three Gaia-channel leads with repeated G-band fades (6505553879119892352, 4658683444691395328, 5635270286631842560) died when their blue photometry turned out to be flat during the fades; one of them is a high-proper-motion star, which may explain lost G flux. One long-fading lead (5421775884784078976) isn't a white dwarf at all on closer inspection — absolute G of 7.4 and a white dwarf probability of 0.76 — and another (6067949385138664832) carries a cataclysmic-variable classifier probability of 0.91, so we didn't carry it forward despite a DZ-leaning XP type.

## Checks that didn't work

- ASAS-SN Sky Patrol V3 doesn't carry J0646−7107 or J0954−4540, and its J2352−5459 light curve is dominated by the G = 13.4 neighbour 20″ away; nightly scatter reaches a factor of two in flux.
- TESS is 99% contaminated at J2352−5459 and has no indexed source within 10″ of the other two.
- NEOWISE single exposures at all three positions return neighbour-dominated detections around W1 = 16, several magnitudes brighter than the white dwarfs. We quote no infrared result.
- NOIRLab's Astro Data Lab TAP and SIA services returned database connection errors throughout, so NSC/DECam photometry — the obvious independent check for J0646−7107's 2017 event — remains open. The Astro Data Archive shows Legacy Survey coadds at two positions but no calibrated single exposures in a simple cone search.
- Gaia XP sampled spectra wouldn't download through DataLink (server errors on every attempt), so spectral types rest on the published Vincent et al. classification rather than our own look at the spectra.

## Benchmarks in detail

SkyMapper 30-day dimming ranks among 34,322 screened stars south of +5°: ZTF J0347−1802 11th (0.31 mag), ZTF J0328−1219 220th (0.13), WD J1013−0427 501st (0.11), WD 1145+017 and WD 1054−226 unremarkable, ZTF J1944−2451 flat because its event postdates the data. ASAS-SN benchmark light curves for WD 1054−226, ZTF J0328−1219, and WD 1145+017 showed the expected modest windowed dimming, with formal errors that are clearly optimistic; we didn't build a search channel on it because anonymous access allows 500 source requests a day.

## Dates

Literature and catalogue checks (SIMBAD TAP at IDIA, VSX, VizieR XP classification, exact-identifier web searches) were run on 23 December 2026. SkyMapper DR4, Gaia DR4, ASAS-SN V3, and NEOWISE data were downloaded the same day.
