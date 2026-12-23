# Journal

## Boundaries and review history

The expanded Gaia white-dwarf binary search belongs to another investigation, so this work never screened per-detector Gaia photometry and never claimed a binary. Thresholds weren't pre-registered. An independent review of the first version found shifted dates, silent data loss, a clipped figure, flawed injections, and unexamined red flags on J0646−7107; this version fixes what the data can fix and demotes that star where it can't.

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

`decam.csv` lists all 145 frames, including 15 rejected for fewer than 20 reference stars, errors above 0.2 mag, or failure. Calibration uses a robust colour fit to same-detector Gaia stars at G 15–18.5 — typically 150–1,000 references for the two crowded fields, 24–47 for J2352−5459 — never the header zero point. Coordinates carry proper motions to each frame, and faint check stars at G 18.3–19.6 measured identically show median per-star scatter of 0.01–0.04 mag by band. Cutout inspection found point-like targets, no cosmic-ray or bleed contamination, and no centroid shift between baseline and fade for J0646−7107. Errors carry a 0.03 mag inter-CCD and colour-extrapolation floor, because same-night chip pairs differ by about 0.09 mag in z and 0.045 mag in g/r; that floor can't touch fades of 0.25–1.6 mag, but chip-crossed colours carry 0.05–0.10 mag systematics. J0954−4540's three g frames have no out-of-event DECam baseline, so 29 of its 32 passing frames are plotted. The SkyMapper injection dropout is logistic at 19.9 mag with width 0.15, matched to the observed magnitude drop-off and applied conditionally to the faded flux only. Data-quality masks weren't retrieved separately; rejected frames and stamp inspection carry that risk, and it's the main remaining weakness of the DECam check.

Multi-band colour during the fades is near-grey within errors. J0646−7107 gives Δg − Δr of −0.09 and +0.20 mag on the two February nights, J0954−4540 stays within 0.1 mag across r/i/z, and J2352−5459's SkyMapper Δ(g−r) is −0.003±0.045.

## Spectral energy distributions and archival checks

| | GALEX | VHS | CatWISE | E(B−V) |
|---|---|---|---|---|
| J2352 | FUV 21.05, NUV 20.14 | J 18.64, H 18.91, Ks 18.61, stellar | W1 17.81 at 2.6″, likely contaminated | 0.009 |
| J0954 | none | J 19.90±0.63, extended class | none | 0.174 |
| J0646 | none | J 18.72, extended, pGal 0.90 | W1 18.135±0.066 at 1.1″, W1−W2 = −0.83 | 0.120 |

Gaia XP mean and epoch spectra downloaded correctly once I used `MEAN_SPECTRUM_XP`; the earlier journal entry blaming server errors was wrong, because sampled XP simply doesn't exist at these magnitudes. An earlier draft claimed Hα absorption in all three; that was a basis-truncation wiggle, and I retract it. Untruncated spectra show no significant lines at these magnitudes — J2352−5459 has a roughly 2σ Ca II dip and a flat Balmer region, as a DZ should, while the two DAs rest on continuum shape and the Vincent classification. The spectra exclude only strong broad Hα emission, not a weak cataclysmic variable. ESO holds no spectrum or cube within 10″, CRTS has no source, ASAS-SN is absent or neighbour-dominated, TESS is contaminated or unindexed, and NEOWISE single exposures are noise near the frame limit rather than measurements. DES DR2 gives J2352−5459 clean g–Y photometry with only faint galaxies beyond 5″.

Baseline diagnostics separate the stars. Out-of-event χ²/dof runs 1.23, 1.05, and 10.29 for J2352, J0954, and J0646, outside MJD (58200, 58750), (58300, 58700), and (57700, 58000) respectively, matching `figure.py`; crowding flags touch 14%, 11%, and 94% of blue/red transits. Intra-day jumps occur only during fades for the first two and throughout for the third.

## Odds model

Priors per southern white dwarf over Gaia's baseline: debris 4.4×10⁻⁴ (van Roestel's rate), low-state CV 10⁻³ (at least 18 known variables entered a 308-lead funnel, so this isn't generous), blend 5×10⁻⁴, artefact 10⁻³, months-long eclipse 10⁻⁴. Likelihoods of the observed pattern, in full: debris 0.5/0.4/0.3, CV 0.04/0.10/0.15, blend 0.005/0.02/0.10, artefact 0.001/0.002/0.002, eclipse 0.001 throughout, for J2352/J0954/J0646. They reflect cooling-sequence position, no outburst, baseline χ², infrared excess, and multi-telescope confirmation, with no credit for XP lines that aren't there. The skeptical case halves the debris prior and triples every rival. Posteriors:

| | Debris | CV | Blend | Artefact |
|---|---|---|---|---|
| J2352 nominal / skeptical | 84 / 46% | 15 / 50% | 1 / 3% | <2% |
| J0954 nominal / skeptical | 61 / 21% | 35 / 71% | 3 / 7% | <2% |
| J0646 nominal / skeptical | 40 / 10% | 45 / 67% | 15 / 22% | <1% |

The spread is the honest message. Even J2352−5459 is only about even money under skeptical priors, which is exactly why a spectrum matters more than another archive.

## Dates

All catalogue, archive, and literature checks ran on 23 December 2026. SkyMapper DR4, Gaia DR4, NOIRLab DECam InstCal, GALEX, VHS DR5, DES DR2, CatWISE2020, ESO, CRTS, SIMBAD, and VSX were the sources.
