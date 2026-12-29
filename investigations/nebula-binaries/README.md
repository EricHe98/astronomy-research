# The bright star beside the Southern Ring’s white dwarf probably has a companion

The star that lit up the Southern Ring Nebula has a bright neighbour. **It is that neighbour, HD 87892, that wobbles every 992 days.** Gaia DR4 published the orbit. We recovered it without giving our solver the period, checked which star was moving and asked whether its motion along our line of sight tells the same story.

**Probable inner binary.** The sky motion is convincing. The velocity check is weak, so either of two orbit orientations remains possible. The revised distance makes this star about 28% more luminous at the same observed brightness. That matters because astronomers used this star to estimate the system’s age. Whether its companion helped shape the shell is still open.

We examined 2,389 catalogue entries for stars associated with planetary nebulae. Gaia chose the orbit candidates and observations used in the fit. The blind solver had no published parameters. The analyst knew the targets, and we reuse Gaia’s measurements. The sampling recovered only one of two benchmark orbital periods to within 10%. Priority beyond Gaia’s catalogue remains unresolved.

![Gaia transits for WeBo 1 and NGC 3132, nebula alignment, and PTB 19 in Gaia and TESS](nebula-binaries.png)

The top panels compare each Gaia measurement with two predictions at its own scan angle. Crosses show motion without an orbit. Red marks add the orbit. The angles change from visit to visit, so the points do not trace a single path on the sky. Lower left, the arrow marks the angle favoured by velocities and nebular kinematics. Lower right, TESS is scaled to the Gaia waveform. Bars on its means omit one two-day block at a time and refit the trends at fixed display scale.

## What the evidence supports

**Established catalogue signals, probable binaries.** WeBo 1 (1,406 d) and Pa 27 (1,529 d) were known composite systems. At the astrometric phase, Gaia velocities give signed amplitudes about four standard errors from zero. Allowing extra velocity scatter and fitting the known stellar rotation leaves 3.4 and 3.3 standard errors. The amplitudes disagree with simple companion models. LoTr 1 has a probable long orbit with a much less certain period of order 2,500 days.

**Southern Ring distance.** HD 87892 lies 1.7 arcsec from the ionizing white dwarf. Gaia’s 992.46 ± 4.35 d orbit gives a parallax of 1.177 ± 0.010 mas, or about 850 pc. Our refit gives 855 pc (about 2,800 light-years). Relative to 754 pc from the DR3 single-star solution, these imply 27–29% more luminosity by the inverse-square law. The two orbital estimates use the same Gaia transits. The revised age and progenitor mass need a fresh stellar-evolution fit including any companion light. De Marco et al. (2022) already inferred at least four stars, and Sahai et al. (2023) discussed the A star’s dynamical role.

**Probable binaries with weaker identity or prior notes.** Hen 2-187 (1,208 d) is the cleanest, since the moving source is probably the hot ionizing star itself. PHR J0755-3346 has strong velocity support, although it had an earlier candidate note and its link to the nebula was already doubtful. M 3-4 was known to vary, Fr 2-15 was already called a binary in the unrefereed AS-026 list, and FP J1912-0331's exploratory 17.3-day orbit stays suggestive.

**PTB 19 has a repeatable 1.68805-day light cycle.** TESS recovers Gaia’s waveform across three sectors at 9.9 two-day-block standard errors. A neighbour 30 times brighter shares the pixel. Same-image Pan-STARRS photometry favours PTB 19, with weaker evidence under tighter quality cuts. An orbital period of twice the light cycle remains possible. Gaia published the frequency, and Skydex already tested these TESS and Pan-STARRS observations.

## The census

The frozen sample is the union of Chornay & Walton (2021) with reliability at
least 0.5 and González-Santamaría et al. (2021) Groups A and B: 2,389 sources,
of which 2,306 map to a unique probable DR4 match. The other 83 stay in the
denominator, and the 39 that kept their old identifier form a labelled
sensitivity set that produced no orbit, acceleration or eclipsing solution.

DR4 gives this sample 21 two-body-orbit rows for 19 sources, seven
accelerations, 19 eclipsing binaries, three RVS two-body rows, one variability-induced mover and 58
resolved-pair rows. There are no multiple orbits, no non-linear spectroscopic
solutions, no compact companions and nothing in the supplementary tables. DR3
had two orbits and 32 eclipsing binaries for the same stars, so most of the
astrometric census is genuinely new in DR4. The resolved pairs are mostly
close-pair bookkeeping rather than physical companions, and we don't claim them.

| Nebula | DR4 type | Catalogue P (d) | Blind refit P (d) | e | i | Node | Photocentre (AU) | Prior status |
|---|---|---:|---:|---:|---:|---:|---:|---|
| Fr 2-15 | Orbital | 431 | 432 (426–436) | 0.05 | 85 | 73 | 1.04 | binary in unrefereed AS-026 |
| Pa 27 | Orbital | 1540 | 1529 (1486–1597) | 0.39 | 122 | 3 | 0.28 | known binary, new period |
| Fr 2-2 | Orbital | 1317 | 1316 (1312–1319) | 0.21 | 53 | 9 | 0.67 | no prior binary evidence found |
| LoTr 1 | Orbital | 2555 | 2463 (2171–3139) | 0.16 | 24 | 145 | 1.78 | known binary, new period |
| LoTr 5 | Orbital | 2763 | 2739 (2478–3164) | 0.29 | 137 | 353 | 1.47 | known binary, known period |
| FP J1912-0331 | Orbital | 17 | 17.285 (17.270–17.298) | 0.31 | 82 | 51 | 0.04 | no prior binary evidence found |
| WeBo 1 | Orbital | 1411 | 1406 (1389–1424) | 0.00 | 105 | 7 | 1.27 | known binary, new period |
| NGC 3132 | Orbital | 992 | 992 (987–997) | 0.07 | 155 | 295 | 0.41 | known wide binary, new inner period |
| PHRJ0755-3346 | Orbital | 778 | 778 (772–784) | 0.22 | 91 | 43 | 0.51 | earlier candidate note, new period |
| M 3-4 | Orbital | 1314 | 1309 (1280–1343) | 0.24 | 155 | 352 | 1.73 | variable, no period claimed |
| SuWt 2 | OrbitalPoorlyConstrained | 3253 | 2799 (2151–6527) | 0.58 | 101 | 347 | 1.89 | known binary, known period |
| MPA J1508-6455 | Orbital | 2882 | 2503 (2044–3733) | 0.65 | 82 | 315 | 2.45 | known binary, known period |
| Hen 2-187 | Orbital | 1201 | 1208 (1187–1232) | 0.19 | 90 | 212 | 1.14 | no prior binary evidence found |

Parentheses give local profile intervals in days. At each edge we refit eccentricity, phase and the linear terms until χ² rises by the larger of one and the minimum reduced χ². These conditional errors exclude alias uncertainty and unmodelled systematics. “New period” refers to DR4 relative to the cited earlier literature. Nodes are the blind astrometric branch, before velocities choose an ascending node. SuWt 2's bright star is a
proven field binary rather than the central star, so its poorly constrained
outer solution says nothing about the nebula.

## Calibration came first, and it wasn't flattering

Only two of the three named benchmarks can test a period. LoTr 5 passes: DR4 gives 2,763 days against 2,689 ± 52 from two spectroscopic cycles, and our blind refit gives 2,739. MPA J1508-6455 fails the frozen 10% test, because DR4 gives 2,882 ± 899 days and our refit 2,503, while SALT spectroscopy measured 2,024 ± 22 days. The spectroscopic period costs only Δχ² = 1.84 on direct refitting and gives an inclination of 83.0 degrees, so the surface is flat rather than contradictory. LoTr 1 has no measured orbital period; Martínez et al. (2022) found an 11.28 ± 0.95 year magnetic cycle, and Bhattacharjee et al. (2025) speculated that it might be orbital.

Injections on the real cadences explain the pattern. Periods of 300–800 days usually come back, 1,800 days is marginal, and 3,000 days rarely returns within 10% because DR4 astrometry spans only about 1,900 days. We therefore treat long periods as scales rather than measurements. Inclinations hold up better than periods, which matters for the alignment test.

## Which star is moving?

This question decided several results. In the barium and composite systems the cool giant owns most of the optical light, so Gaia watches the giant wobble around a hot companion. NGC 3132 is the opposite trap: the ionizing white dwarf changed identifier in DR4, has RUWE near 14 and only 21 flagged transits, and Gaia's classifier gives it a 0.84-day period we haven't tested. `nss_multiplicity` links the A star to a nearby source and the white dwarf. We claim no white-dwarf orbit.

Gaia measures the centre of light. Two bright stars can orbit widely while their combined image hardly moves. Each column assumes a companion-to-primary G-band flux ratio and gives the mass range in solar masses on the branch where the companion’s mass ratio exceeds its light ratio. Each range spans both assumed primary masses and the 16th–84th percentiles of the bootstrapped astrometric mass function. The endpoints are model envelopes, without a probability assigned to either primary mass or flux ratio.

| System | Distance | Primary | Dark | Flux ratio 0.1 | Flux ratio 0.3 |
|---|---:|---:|---:|---:|---:|
| WeBo 1 | 6,000 ly | 1–1.5 | 0.72–0.97 | 0.97–1.31 | 1.50–2.06 |
| LoTr 1 | 6,300 ly | 1–1.5 | 0.66–1.02 | 0.89–1.38 | 1.40–2.15 |
| LoTr 5 | 1,500 ly | 0.9–1.3 | 0.47–0.63 | 0.65–0.88 | 1.03–1.42 |
| Pa 27 | 5,200 ly | 1–1.5 | 0.10–0.17 | 0.22–0.35 | 0.46–0.71 |
| NGC 3132 A star | 2,800 ly | 2.25–2.55 | 0.40–0.45 | 0.69–0.79 | 1.30–1.48 |
| Hen 2-187 | 9,800 ly | 0.53–0.66 | 0.49–0.65 | 0.64–0.86 | 0.98–1.31 |
| FP J1912-0331 | 410 ly | 0.53–0.66 | 0.18–0.36 | 0.27–0.50 | 0.45–0.80 |

**Pa 27 exposes the ambiguity.** At a trial flux ratio of 0.14 motivated by the [two-component spectrum](https://arxiv.org/abs/2404.07152), the same wobble permits either 0.271–0.418 or 0.005–0.060 solar masses. In the latter case the centre of light moves opposite the primary. These mathematical roots do not establish that either object could emit that much light. Pa 27’s Gaia orbit has a poor goodness-of-fit statistic of 9.66.

Gaia’s own mass estimate for HD 87892’s companion is 0.375 [0.241, 0.529] solar masses at nearly zero companion light. The mass rises substantially if the companion contributes light. The quoted dark mass alone cannot identify a white dwarf.

At 855 pc the NGC 3132 wide separation becomes about 1,450 AU, with a period scale near 30,000 years for plausible total mass. That's a scale from a sky-plane separation, not a fitted orbit, and the inner companion could in principle have affected Kozai dynamics. We won't claim it shaped the shell, but we also won't claim it couldn't have mattered.

## Orbit against nebula

Only three systems have a surviving orbit and a published nebula axis we can test, so the registration forbids a headline p-value. Astrometry gives two acute angles for each, because shifting the node by 180 degrees mirrors only the sky components of the orbital normal. Signed velocities choose the ascending node, and a known receding lobe finishes the job.

| System | Astrometric branches | Velocities and kinematics | Result |
|---|---|---|---|
| WeBo 1 | 35° or 13° | RVS z = −4.1 on the mass-dominant branch, but Tyndall’s slit caption and overlay disagree | open |
| LoTr 5 | 59° or 29° | RVS z = +6.2; southwest lobe approaches | about 29° |
| MPA J1508-6455 | 13° or 15° | no Gaia velocities | aligned either way |
| NGC 3132, bystander | 52° or 17° | RVS z = +2.0 and Ring 1 kinematics favour one branch | 17° mildly favoured, 52° open |

Branch spreads propagate bootstrap orbits, the published nebula range and a five-degree position-angle sensitivity error. LoTr 5 therefore isn't a dramatic misalignment. Its folded inclination still sits at least 26 degrees from Graham et al.'s non-unique 17-degree model, which removes the super-Chandrasekhar problem while leaving a real tilt or model error. NGC 3132 stays out of the formal test because the A star didn't throw off the shell, and Kastner's second ring is nearly orthogonal in projection and edge-on near 78 degrees inclination.

## Accelerations and velocities

Lo 8 deserves follow-up. It's a hot O(H)3 central star with no binary claim, an uncrowded field and the strongest acceleration in the sample, although no closed orbit fits the baseline. Sh 2-216 and We 1-6 are weak in the flagged transits. K 1-6 isn't a planetary nebula any more, since Merc et al. (2026) showed it's interstellar gas ionized by a white dwarf in a triple system.

The velocity test fixes the orbit from astrometry and fits a signed amplitude and a mean. Its sign can distinguish mirror images **if we know which star supplies the lines and which way the centre of light moves**. The original fits give WeBo 1 −4.1, Pa 27 −4.1, LoTr 5 +6.2 and PHR J0755-3346 +8.7 standard errors. The free velocity searches for WeBo 1 and Pa 27 instead peak at 3.44 and 2.30 days. The signed fits test a prediction about phase, without recovering the long periods independently.

| Retrospective check | Signed speed (km/s) | Extra scatter (km/s) | Weakest absolute score after dropping one group |
|---|---:|---:|---:|
| LoTr 5 | +6.78 ± 1.14 | 3.47 | 4.44 |
| NGC 3132 | +2.40 ± 1.19 | 0.00 | 1.34 |
| PHRJ0755-3346 | +7.86 ± 0.96 | 3.47 | 7.65 |
| Pa 27 | -12.15 ± 3.27 | 11.79 | 3.21 |
| WeBo 1 | -17.16 ± 4.63 | 22.68 | 2.75 |

We fit extra scatter by maximum likelihood and use the larger of formal and group-based errors. Groups split at gaps over a day. HD 87892 has only 18 velocities. Gaia’s flags 49, 54 and 55 indicate a joint astrometric and spectroscopic fit was tried and failed the goodness-of-fit test. An independent velocity orbit is still needed to resolve the node.

**Amplitude is a warning.** For Pa 27 at flux ratio 0.14 the astrometric point fit predicts only 4.02–4.33 km/s on the higher-mass branch. Taking the original 10.82 ± 2.66 km/s at face value would require 1.00–1.24 solar masses and flux ratio 0.61–0.73 across the same primary range. For WeBo 1 the analogous inversion gives 2.13–2.51 solar masses and 0.43–0.49, hard to reconcile with a [small hot companion](https://doi.org/10.1088/0004-6256/144/2/65). Those are conditional point-fit diagnostics. Giant-star variability, line blending and astrometric error can all bias the inference.

Gaia also publishes three `rvs_two_body_orbit` rows here: HD 87892 at 995.24 ± 5.41 days, PHR J0755-3346 at 781.94 ± 4.00 and SuWt 2 at 2,098 ± 229. Those solutions inherit preliminary astrometric elements, so they corroborate velocities without independently discovering periods. Hen 3-1312's DR4 long SB1 replaces a DR3 solution near 15 days. Me 1-1 appears in Gaia's DR4 symbiotic paper, and its 3.2-day SB1 still rests on 13 velocities whose blind peak sits near 39 days.

## Short periods in the raw light curves

The search screened 1,891 light curves with at least 40 visits, of which 1,706 weren't in DR4 or DR3 eclipsing tables or David Jones's catalogue. It masked Gaia's six-hour spin harmonics, used 32 observing-group sign flips for each search, and recovered all 19 catalogued eclipsing periods, usually at half the orbital period. Only two of those 19 were exact matches. These benchmarks use the same Gaia photons and count harmonics. With 32 flips the smallest attainable p-value is 1/33. Under an all-null model with valid flips, 1,706/33 ≈ 52 is a rough count before further cuts. It does **not** estimate how many of the 105 nominations or the 25 TESS tests are false. Retrospectively, transplanting the other 24 templates into each TESS field gave two scores ≥4 in 600 comparisons, with a maximum of 4.23. The comparisons share stars and templates, so they cannot calibrate an extreme tail.

**Could the brighter neighbour be varying?** PTB 19 ranks sixth by Gaia power. Its neighbour is only 5.58 arcsec away, about 0.28 TESS pixels. The sector scores are 6.2, 7.5 and 4.2. The centroid falls within 0.15 pixels of PTB 19, but keeping positive pixels in a target-centred aperture can pull the result toward the target. A second test uses Pan-STARRS images that resolve both stars. We compare each star with its own mean in each filter, then measure the Gaia-shaped variation in their same-exposure flux ratio. A scale of one means Gaia’s fractional amplitude and zero means no matching variation.

| Retrospective Pan-STARRS cuts | Pairs / nights | PTB 19 alone | Neighbour alone | Paired ratio |
|---|---:|---:|---:|---:|
| Positive flux within 1″ | 51 / 28 | +0.70 ± 0.18 | −0.02 ± 0.06 | +0.71 ± 0.18 |
| Better positions and image quality | 19 / 12 | +0.52 ± 0.27 | −0.003 ± 0.051 | +0.47 ± 0.21 |
| Strictest | 10 / 7 | +0.64 ± 0.86 | +0.002 ± 0.074 | +0.49 ± 1.25 |

Individual fits use all qualifying detections of that star. The paired ratio uses only common images and cancels a shared multiplicative zero point. We recompute it leaving out each night, including both stars and all filters, to estimate its uncertainty. A detection catalogue can omit faint phases. Crowding and unequal colours can leave residual errors. These are sensitivity checks on observations already used by Skydex.

**Could the orbit last 3.376 days?** Gaia favours twice the period (χ² 269.5 at P against 133.2 at 2P). We projected out the repeating part of the wave in TESS and tested the alternating part alone. Its fitted scale is −3.34 ± 15.80 in the TESS flux units, consistent with zero and with the repeating component’s scale of about 11. The data cannot distinguish heating once per orbit from two similar maxima per orbit.

| Nebula | Period (d) | Gaia power | Gaia classifier match | Skydex | TESS z | Confirmed here |
|---|---:|---:|---|---|---:|---|
| PHR J1007-5304 | 1.18082 | 0.983 | yes | claimed | 18.2 | **yes** |
| M 1-23 | 1.49265 | 0.982 | yes | follow-up #1647 | 1.6 | no |
| Hen 2-112 | 1.05020 | 0.978 | yes | claimed | 16.7 | **yes** |
| Wray 17-59 | 16.05180 | 0.955 | yes | unclaimed table | 0.5 | no |
| PTB 31 | 0.97547 | 0.951 | yes | claimed | 4.5 | **yes** |
| PTB 19 | 1.68805 | 0.935 | yes | unclaimed table | 9.9 | **yes** |
| Pa 50 | 0.22495 | 0.906 | yes | claimed | 1.7 | no |
| MPA J0913-5445 | 1.94439 | 0.893 | yes | unclaimed table | 3.5 | no |
| SuWt 3 | 6.46105 | 0.891 | yes | unclaimed table | -0.0 | no |
| M 2-42 | 5.89887 | 0.876 | yes | unclaimed table | 2.7 | no |
| MPA J1240-5347 | 4.48117 | 0.855 | yes | unclaimed table | 0.5 | no |
| Hen 2-262 | 1.61745 | 0.855 | yes | unclaimed table | -1.7 | no |
| M 1-22 | 0.35907 | 0.837 | yes | unclaimed table | 3.4 | no |
| SaSt 3-166 | 0.39076 | 0.794 | yes | claimed | 3.7 | no |
| Mul 13 | 0.22949 | 0.765 | yes | follow-up #1647 | -0.7 | no |
| Th 4-10 | 2.55559 | 0.739 | no | follow-up #1647 | 0.6 | no |
| NGC 6439 | 3.66418 | 0.729 | yes | follow-up #1647 | 0.2 | no |
| Terz N 7 | 0.36070 | 0.726 | yes | unclaimed table | -0.0 | no |
| PHRJ1551-5653 | 0.36975 | 0.716 | yes | not listed | 2.1 | no |
| MB4001 | 1.11420 | 0.691 | no | not listed | 2.6 | no |
| FBP2 | 15.57857 | 0.672 | no | not listed | -1.4 | no |
| PHRJ1826-0953 | 1.99873 | 0.667 | yes | not listed | 0.1 | no |
| PPA1835-3324 | 11.43156 | 0.667 | no | not listed | 0.9 | no |
| BMP J1128-6121 | 4.31894 | 0.659 | no | not listed | 1.4 | no |
| MPA J1656-3841 | 0.15890 | 0.658 | yes | not listed | 0.7 | no |

Skydex PR #1641 overlaps 14 nominations by source id, and its follow-up #1647 adds four. Their amendment4 TESS table already tested PTB 19 in sectors 80/91/92 with small phase offsets, and Pan-STARRS gave p = 0.0045. A failed TESS test doesn't kill a strong Gaia period, since these stars are faint and the nebula shares the pixel. It does mean we won't promote it.

## Methods in brief

The registration in [JOURNAL.md](JOURNAL.md) was committed before any outcome
table or epoch was downloaded, with dated amendments, including the peer-review corrections. The analyst wasn't
blind, because the commission named several objects, but no published period or
inclination reaches the blind solver. A separate seeded comparison uses the catalogue solution.

Astrometry uses transit medians of the CCDs Gaia's non-single-star pipeline
flagged, falling back to AGIS only where no solution exists. A 0.05 mas floor
stops formal centroid errors from claiming unsupported precision. Each fit carries five
astrometric offsets plus a Keplerian orbit, searched blind from a circular
periodogram and again from the catalogue solution. We record the strongest rival
peak, the scanning-law scales at 63, 183, 365 and 731 days, and refits with the
parallax free, fixed and zero. Fr 2-15 and M 3-4 survive those tests as signals,
but their small parallaxes make the masses fragile.

Companion masses use `a_phot^3 / P^2 = M_total * |q/(1+q) - l/(1+l)|^3`, with
bootstrap draws keeping semimajor axis, parallax and period correlated. Infrared
fluxes in a planetary nebula usually belong to the nebula, so we didn't let WISE
pretend to measure a flux ratio. Alignment keeps both mirror branches, then
uses signed velocities and receding-lobe kinematics where both exist.

Priority searches covered arXiv, Zenodo, OpenAlex, VizieR mirrors, SIMBAD mirrors
and VSX, including the last 30 days. CDS was unavailable for much of the work, so
some negatives rest on mirrors and full texts rather than authoritative
bibliographies. Sainty et al. (arXiv:2612.34184) had already published a DR4
orbit for a newly found nebula, and an unrefereed AS-026 list named Fr 2-15.
OpenOrbit's generic DR4 catalogue may contain some of these sources unidentified;
we didn't check membership, so priority is unresolved.

## Reproduce it

[REPRODUCE.md](REPRODUCE.md) has the commands. The short version is that
`python3 verify.py` runs offline in a clean clone, while `obtain.py` rebuilds the
committed tables from the archives and takes a while doing it.

## External Handoff

David Jones at the IAC could check the census and arrange resolved photometry over successive PTB 19 cycles.
Orsola De Marco’s group could refit the Southern Ring age including the companion’s light.
Henri Boffin’s group could test HD 87892’s 992-day orbit with independent spectroscopy.
The Mousley team should see the MPA J1508-6455 astrometric profile.
We haven't contacted anyone, and nothing goes to a registry without you.
