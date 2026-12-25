# Journal

## Boundaries and review history

The expanded Gaia white-dwarf binary search belongs to another investigation, so this work never screened per-detector Gaia photometry for candidates and never claimed a binary. The December follow-up does read J2352−5459's own per-detector visits, because that tests this fade rather than searching for another one. Thresholds weren't pre-registered. An independent review of the first version found shifted dates, silent data loss, a clipped figure, flawed injections, and unexamined red flags on J0646−7107; this version fixes what the data can fix and demotes that star where it can't.

## Repairs to the search

Three SkyMapper master batches (1,200 stars, 608 southern) had returned XML error pages with HTTP 200 and vanished into a column named after the XML declaration. `search.py` now validates every TAP response, and the rerun gives 63,153 matches, 1.57 million photometry rows, and 15,911 screened southern stars. The one new candidate is a cataclysmic variable with clear outbursts. Gaia identifier churn dropped 768 southern EDR3 IDs; `dr3_neighbourhood` probable matches recovered 754, of which 429 are variables and 38 passed relaxed cuts. None produced a strong lead, and the two uninspected SkyMapper candidates turned out flat and nearly unobserved respectively.

| Stage | SkyMapper | Gaia |
|---|---|---|
| Southern sample | 35,080 | 35,080 |
| Usable | 15,911 screened | 7,806 variables (22%) |
| Candidates | 74 | 56, plus 143 relaxed and 38 recovered |
| Documented triage | 308 rows in `triage.csv`, shared across channels | |

Threshold sensitivity is unremarkable. Gaia candidates run 94/106/113 at dim > 0.20 for MAD cuts of 0.06/0.08/0.10, against 44/56/63 at 0.25 and 27/38/45 at 0.30; relaxing to 0.20 would recover SBSS 1232+563 and produced no new strong southern lead among the 143 inspected. SkyMapper gives 94/74/64 candidates at 30-day thresholds of 0.15/0.17/0.20. No survivor sits near a boundary.

## DECam forced photometry

`decam.csv` lists all 145 frames, including 15 rejected for fewer than 20 reference stars, errors above 0.2 mag, or failure. Calibration uses a robust colour fit to same-detector Gaia stars at G 15–18.5 — typically 150–1,000 references for the two crowded fields, 24–47 for J2352−5459 — never the header zero point. Coordinates carry proper motions to each frame, and faint check stars at G 18.3–19.6 measured identically show median per-star scatter of 0.01–0.04 mag by band. Cutout inspection found point-like targets, no cosmic-ray or bleed contamination, and no centroid shift between baseline and fade for J0646−7107. Errors carry a 0.03 mag inter-CCD and colour-extrapolation floor, because same-night chip pairs differ by about 0.09 mag in z and 0.045 mag in g/r; that floor can't touch fades of 0.25–1.6 mag, but chip-crossed colours carry 0.05–0.10 mag systematics. J0954−4540's three g frames have no out-of-event DECam baseline, so 29 of its 32 passing frames are plotted. The SkyMapper injection dropout is logistic at 19.9 mag with width 0.15, matched to the observed magnitude drop-off and applied conditionally to the faded flux only. The follow-up below retrieves every data-quality mask, which closes what had been the main weakness of this check.

Multi-band colour during the fades is near-grey within errors. J0646−7107 gives Δg − Δr of −0.09 and +0.20 mag on the two February nights, J0954−4540 stays within 0.1 mag across r/i/z, and J2352−5459's SkyMapper Δ(g−r) is −0.003±0.045.

## Spectral energy distributions and archival checks

| | GALEX | VHS | CatWISE | E(B−V) |
|---|---|---|---|---|
| J2352 | FUV 21.05, NUV 20.14 | J 18.64, H 18.91, Ks 18.61, stellar | W1 17.81 at 2.6″, likely contaminated | 0.009 |
| J0954 | none | J 19.90±0.63, extended class | none | 0.174 |
| J0646 | none | J 18.72, extended, pGal 0.90 | W1 18.135±0.066 at 1.1″, W1−W2 = −0.83 | 0.120 |

Gaia XP mean and epoch spectra downloaded correctly once I used `MEAN_SPECTRUM_XP`; the earlier journal entry blaming server errors was wrong, because sampled XP simply doesn't exist at these magnitudes. An earlier draft claimed Hα absorption in all three; that was a basis-truncation wiggle, and I retract it. Untruncated spectra show no significant lines at these magnitudes — J2352−5459 has a roughly 2σ Ca II dip and a flat Balmer region, as a DZ should, while the two DAs rest on continuum shape and the Vincent classification. The spectra exclude only strong broad Hα emission, not a weak cataclysmic variable. ESO holds no spectrum or cube within 10″, CRTS has no source, ASAS-SN is absent or neighbour-dominated, TESS is contaminated or unindexed, and NEOWISE single exposures are noise near the frame limit rather than measurements. DES DR2 gives J2352−5459 clean g–Y photometry with only faint galaxies beyond 5″.

Baseline diagnostics separate the stars. Out-of-event χ²/dof runs 1.23, 1.05, and 10.29 for J2352, J0954, and J0646, outside MJD (58200, 58750), (58300, 58700), and (57700, 58000) respectively, matching `figure.py`; crowding flags touch 14%, 11%, and 94% of blue/red transits. Intra-day jumps occur only during fades for the first two and throughout for the third.

## Four archival follow-up checks

`followup.py` runs all four and writes every number here to `followup.json`. Two of them came back null, one closed a known weakness, and one found the star misbehaving again in 2022. I've kept the nulls at full size, because they're what moves the odds.

### Neither star accretes enough for eROSITA to see

Both stars sit in the public eRASS1 western Galactic hemisphere — J2352−5459 at Galactic longitude 320.1°, J0954−4540 at 273.6° — and I extracted them the way `investigations/gaia-j0952/` does, from the HEASARC upper-limit tables for tiles 358144 and 147135. The catalogue cones hold no source within 2′ of either star in either band, so nothing contaminates the apertures. Rebuilding [Tubín-Arenas and colleagues'](https://arxiv.org/abs/2401.17305) Bayesian limits from the counts reproduces the table, and counting photons in the images agrees with it: the nearest soft count to J2352−5459 is 54″ away.

| 99.87% limits received | J2352−5459 | J0954−4540 |
|---|---|---|
| Scans | 15–16 May 2020, 7 crossings | 4–5 Jun 2020, 9 crossings |
| Soft 0.2–2.3 keV | 0 counts, 0.65 expected, 127 s | 0 counts, 0.87 expected, 138 s |
| Soft flux / luminosity | <6.5×10⁻¹⁴, <2.4×10²⁹ erg/s | <6.0×10⁻¹⁴, <2.1×10²⁹ erg/s |
| Hard 2.3–5 keV | 1 count, 0.38 expected | 2 counts, 0.41 expected |
| Hard luminosity | <3.9×10³⁰ erg/s | <4.0×10³⁰ erg/s |
| Accretion rate, fiducial | <6.6×10⁻¹² M☉/yr | <3.9×10⁻¹² M☉/yr |

The hard counts aren't detections; they sit 31–37″ out, and the apertures grow with energy. What the soft limits exclude is easier to say against real systems than against a model. [Rodriguez and colleagues](https://arxiv.org/abs/2408.16053) found 23 cataclysmic variables and AM CVn systems within 150 pc in this same data, with luminosities from 1.4×10²⁹ to 2.2×10³¹ erg/s. A source at 10³⁰ erg/s would have put about 28 counts on J2352−5459 and 32 on J0954−4540. Only three of those 23 systems sit below either limit, and none of them would reliably produce an empty aperture.

That doesn't kill the impostor, though, and the odds model shouldn't pretend otherwise. A cataclysmic variable that lands on the cooling sequence, never outbursts, and fades by half a magnitude for months is already an unusual, low-accretion object, so it isn't a random draw from a measured sample. Period bouncers and wind accretors live below these limits quite comfortably. What *is* excluded is the easy version of the story: a novalike or VY Scl system in a normal high state, a magnetic system, or an ordinary quiescent dwarf nova accreting at typical rates. The scans also aren't simultaneous with optical data — they fall months after Gaia's last visits — so they constrain the stars' usual state rather than the fades themselves. J0954−4540 sits at low Galactic latitude with E(B−V) = 0.17, so absorption could hide a factor of a few in the soft band, and I charge the odds model a factor of two for it. J2352−5459, at E(B−V) = 0.009, doesn't get that escape.

### SPHEREx doesn't find warm dust, and it explains CatWISE

I fitted 536 usable SPHEREx images from four seasons in 2025 and 2026, adapting the neighbour-fitted photometry from `j0413-debris/gas_spx.py`. The scene comes from Gaia and DES rather than from an infrared catalogue: the target, three bright controls, six other Gaia stars, 36 DES galaxies including the six within 16″, and eight blank positions. Sources keep one flux per wavelength channel, since the galaxies 5–9″ away are far too faint to constrain in a single image, while each image keeps its own sky plane and a registration shift measured from the controls.

The target follows a bare photosphere. A 9,786 K blackbody anchored on DES i/z/Y and VHS J/H/Ks gives χ² = 9.0 across ten channels from 0.90 to 4.64 µm, and the mean excess beyond 2.45 µm is 7.3±4.8 µJy — one and a half sigma, which isn't a detection. Dust at 700–1,100 K carries less than about 2% of the star's luminosity at 95% confidence. Errors take the largest of the formal value, the blank-position scatter, and a season jackknife, then add the shift from broadening the point-spread function by 8%, so they aren't flattered. The bright neighbour 21″ away comes out at 3,323 µJy near 4.6 µm against CatWISE's 3,393, which says the calibration is behaving.

The CatWISE source 2.6″ north now has an explanation that doesn't need dust. Leaving the close DES galaxies out of the fit inflates the target's red fluxes to 23–44 µJy, which is roughly the apparent excess CatWISE reported, and putting them back removes it. I shouldn't overstate the separation, though: a point source placed exactly at the CatWISE position correlates with the target at about −0.86, because 2.6″ is well inside a 6″ beam. SPHEREx doesn't cleanly resolve that pair, and no amount of fitting changes that. It shows the known optical neighbours are sufficient, which is the weaker and honest claim. Transiting debris often carries no detectable infrared excess, so the null costs the debris reading essentially nothing; what it removes is a red companion or blend as a comfortable alternative.

### DECam masks are clean where it matters, and 2022 shows new variability

Every one of the 145 existing frames now has its InstCal data-quality mask checked under the same 6-pixel aperture and 11–17 pixel annulus the photometry used, with the results in `decam.csv`. All 18 fade frames have completely clean apertures, and so does every rejected frame that landed on a detector. Exactly one frame is flagged at all: a 2013 baseline r frame for J2352−5459 with 37 of 113 aperture pixels carrying difference-detection code 7. Its magnitude looks normal, and dropping it moves the r baseline by 1.5 millimagnitudes, so I've recorded the flags and left the frame in. One rejected frame turns out to have the target on no detector at all.

Newer coverage is thinner than the pointing counts suggest, because a pointing within the focal plane's radius isn't coverage. Detector footprints put J2352−5459 on chip for 31 of 122 pointings from 2022 onward, J0646−7107 for two, and J0954−4540 for none of 62 — every 2023 r and i pointing misses it by at least 3.7′. What's left for the main target is thirty 20-second VR exposures over three January 2022 nights, ten a night inside eight minutes, plus one narrow N395 frame in August 2023.

Those VR frames weren't flat. Ensemble photometry, which solves one magnitude per star and one zero point per frame rather than extrapolating a colour term past the bluest reference, puts the target 0.088 mag fainter on the third night than the second, with the first night in between. Reference stars on the same detector move by 0.005 mag on the same comparison,, including the bluest ones and those near the same detector edge, so seeing and colour extinction don't obviously explain it. Inside the third night the star brightened by 0.07 mag in seven minutes, the second-largest trend among 72 stars measured the same way.

I'd like to call that a shallow fade caught on its way out, but the absolute VR level won't support a depth. The colour calibration has to extrapolate about half a magnitude in BP−RP beyond its references, so whether the second night was normal and the third was faint, or the reverse, rests on a zero point I don't trust to better than a few hundredths. Cataclysmic-variable flickering also produces minute-scale changes of this size. The variability is real and it's worth monitoring, but I haven't counted it for either side in the odds. The N395 frames detect both stars with clean masks; a 10 nm band on calcium H and K, calibrated off ordinary stars, can't say whether a metal-polluted white dwarf had faded.

### Gaia's detectors see a smooth fade, not a dip

J2352−5459 has 121 transits in `EPOCH_PHOTOMETRY_CCD`, and 120 visits keep at least four usable detectors after DPAC's added errors. Bit 7 of the processing flags matters here: it marks readings rejected as outliers from the mean source photometry, so a genuine fade sets it by itself, and the usual strict cut deletes the deepest visit entirely.

That visit, on 6 May 2018, is faint in every detector that read it — eight readings between +0.37 and +0.51 mag over 39 seconds, averaging +0.442±0.017. The April 2019 pair behaves the same way at +0.25 and +0.26 mag. Across all 14 fade visits the pooled intra-transit χ² is 98 for 104 degrees of freedom, with no contiguous pair or triple of detectors standing out above 2.6σ, and extra scatter inside a transit is below 0.022 mag at 99% confidence. Baseline visits actually contain the wilder outliers, which is what cosmic rays look like.

So there's no sub-minute transit here, and I shouldn't have expected one. A 39-second snapshot catches an edge only if the edge happens to be crossing, and debris that dims a star for months is under no obligation to perform on cue. The measurements do rule out a single-detector or visit-level calibration artefact as the origin of the fades, and they sit awkwardly with strong minute-scale flickering, although a low-state system dominated by the white dwarf wouldn't necessarily flicker much either. It's supporting evidence, not the decisive kind.

## Odds model

Priors per southern white dwarf over Gaia's baseline: debris 4.4×10⁻⁴ (van Roestel's rate), low-state CV 10⁻³ (at least 18 known variables entered a 308-lead funnel, so this isn't generous), blend 5×10⁻⁴, artefact 10⁻³, months-long eclipse 10⁻⁴. The original likelihoods of the observed pattern were debris 0.5/0.4/0.3, CV 0.04/0.10/0.15, blend 0.005/0.02/0.10, artefact 0.001/0.002/0.002, and eclipse 0.001 throughout, for J2352/J0954/J0646. They reflect cooling-sequence position, no outburst, baseline χ², infrared excess, and multi-telescope confirmation, with no credit for XP lines that aren't there.

The follow-up multiplies only what it can quantify. An empty soft aperture costs the CV reading a factor of 0.21 for J2352−5459 and 0.31 for J0954−4540, where the impostor population is a quarter Rodriguez and colleagues' measured systems and three quarters a low-luminosity tail from 10²⁸ to 3×10²⁹ erg/s, with absorption charged against the second star. Drawing the impostor from the measured sample alone would give factors near 0.002 and probabilities I wouldn't believe, since the relevant object is low-accreting by construction. SPHEREx halves J2352−5459's blend likelihood, and clean masks plus smooth per-detector fades halve its artefact likelihood; J0954−4540 gets 0.7 on artefacts from the masks alone. J0646−7107 doesn't move, because a clean mask was never its problem. Neither does anything for the 2022 VR variability, which debris and flickering can both produce. The skeptical case halves the debris prior and triples every rival.

| | Debris | CV | Blend | Artefact |
|---|---|---|---|---|
| J2352 nominal / skeptical | 96 / 78% | 4 / 18% | 1 / 3% | <2% |
| J0954 nominal / skeptical | 80 / 41% | 14 / 43% | 5 / 14% | <2% |
| J0646 nominal / skeptical | 40 / 10% | 45 / 67% | 15 / 22% | <1% |

The X-ray limits do most of that work, and their strength rests on how much of the impostor population you think hides below 10²⁹ erg/s. I'd rather show that dependence than bury it in a likelihood. J2352−5459 now survives skeptical priors comfortably, J0954−4540 is roughly even money under them, and a spectrum still matters more than another archive for both.

## Dates

The search checks ran on 23 December 2026 and the four follow-up checks on 25 December 2026. SkyMapper DR4, Gaia DR4 including per-detector epoch photometry, NOIRLab DECam InstCal with its data-quality masks, eROSITA eRASS1 through HEASARC, SPHEREx DR1 and QR3 through IRSA, GALEX, VHS DR5, DES DR2, CatWISE2020, ESO, CRTS, SIMBAD, and VSX were the sources. NOIRLab coverage means public InstCal data; anything still proprietary in 2025 or 2026 wouldn't appear.
