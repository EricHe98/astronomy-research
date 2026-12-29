# Hidden binary orbits inside planetary nebulae

Some dying stars don't fade alone. A companion can pull the glowing shell a star throws off into a ring, and Gaia DR4 can now watch that companion move in three dimensions. Astrometry alone can't tell which node ascends, though, so every orbit-versus-nebula comparison has two branches. Signed velocities and nebular kinematics choose between them where both exist: LoTr 5 sits about 29 degrees from its nebula axis, NGC 3132's wide A star favours about 17 degrees, and WeBo 1 remains 13 or 35 degrees.

Gaia's pipeline extracted the catalogue orbits, so we won't present them as our discoveries. Our work starts after that. We refit every orbit blind from the transits Gaia's non-single-star pipeline flagged, worked out which star is actually moving, turned the photocentre wobble into companion masses without assuming the companion is dark, and searched the raw light curves for short periods.

Independent peer review found the alignment bug behind an earlier version of this page, which folded the node modulo 180 degrees and thereby invented a 62-degree LoTr 5 misalignment. The journal records that correction and the rest.

![Gaia transits for WeBo 1 and NGC 3132, nebula alignment, and PTB 19 in Gaia and TESS](nebula-binaries.png)

## What we'd claim, and how strongly

**Established as Gaia orbits, with new periods for known binaries.** WeBo 1 (1,406 d) and Pa 27 (1,529 d) were known composite systems without orbital periods, and Gaia's spectrograph detects both at the astrometric phase, at -4.1 and -4.1 sigma in our signed template fit. Their scores beat the strongest null injection by 122 and 8 times respectively. LoTr 1, near 2,463 days with a profile running to 3,139, is probable rather than established because its period runs well past the baseline.

**Probable inner companion in NGC 3132, and a moved distance anchor.** The catalogue entry isn't the ionizing white dwarf. It's HD 87892, the bright A star 1.7 arcsec away, and that star has a 992-day companion. De Marco et al. (2022) already inferred at least a quartet around the white dwarf, while Sahai et al. (2023) gave the A star a possible Kozai role, so this companion deepens an already hierarchical system rather than adding a simple third body. DR4's orbital parallax also moves HD 87892 from the DR3 single-star distance of 754 pc to 813–818 pc after Gaia's parallax zero-point correction. That's about 8% farther and 17% brighter, and it directly affects the isochrone age and progenitor-mass anchor built on that star.

**Probable binaries with weaker identity or prior notes.** Hen 2-187 (1,208 d) is the cleanest, since the moving source is probably the hot ionizing star itself. PHR J0755-3346 has strong velocity support, although it had an earlier candidate note and its link to the nebula was already doubtful. M 3-4 was known to vary, Fr 2-15 was already called a binary in the unrefereed AS-026 list, and FP J1912-0331's exploratory 17.3-day orbit stays suggestive.

**PTB 19, confirmed jointly rather than discovered here.** Its 1.68805-day Gaia waveform appears in phase across TESS sectors 80, 91 and 92 at 9.9 block-calibrated standard errors, and the in-phase centroid sits within 0.15 pixels of PTB 19 despite a star 30 times brighter in the same pixel. Skydex had already tested those sectors and Pan-STARRS; PTB 19 failed their stricter per-sector rule. Our contribution is the combined-sector, centroided confirmation.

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
| Fr 2-15 | Orbital | 431 | 432 (426–436) | 0.05 | 85 | 73 | 0.90 | binary in unrefereed AS-026 |
| Pa 27 | Orbital | 1540 | 1529 (1486–1597) | 0.39 | 122 | 3 | 0.26 | known binary, new period |
| Fr 2-2 | Orbital | 1317 | 1316 (1312–1319) | 0.21 | 53 | 9 | 0.66 | no prior binary evidence found |
| LoTr 1 | Orbital | 2555 | 2463 (2171–3139) | 0.16 | 24 | 145 | 1.58 | known binary, new period |
| LoTr 5 | Orbital | 2763 | 2739 (2478–3164) | 0.29 | 137 | 353 | 1.43 | known binary, known period |
| FP J1912-0331 | Orbital | 17 | 17 (17–17) | 0.31 | 82 | 51 | 0.03 | no prior binary evidence found |
| WeBo 1 | Orbital | 1411 | 1406 (1389–1424) | 0.00 | 105 | 7 | 1.14 | known binary, new period |
| NGC 3132 | Orbital | 992 | 992 (987–997) | 0.07 | 155 | 295 | 0.39 | known wide binary, new inner period |
| PHRJ0755-3346 | Orbital | 778 | 778 (772–784) | 0.22 | 91 | 43 | 0.46 | earlier candidate note, new period |
| M 3-4 | Orbital | 1314 | 1309 (1280–1343) | 0.24 | 155 | 352 | 1.34 | variable, no period claimed |
| SuWt 2 | OrbitalPoorlyConstrained | 3253 | 2799 (2151–6527) | 0.58 | 101 | 347 | 1.65 | known binary, known period |
| MPA J1508-6455 | Orbital | 2882 | 2503 (2044–3733) | 0.65 | 82 | 315 | 1.82 | known binary, known period |
| Hen 2-187 | Orbital | 1201 | 1208 (1187–1232) | 0.19 | 90 | 212 | 0.97 | no prior binary evidence found |

Intervals come from bracketed roots of the profile chi-squared, because coarse-grid interpolation and transit resampling both understated widths. Distances and masses use Gaia's tentative parallax bias, from -0.053 to -0.067 mas here; raw values stay in evidence.json. OpenOrbit (arXiv:2612.30798) already contains 11 of these 13 orbits in a generic DR4 catalogue, all except FP J1912-0331 and SuWt 2, so it independently confirms the periods without planetary-nebula context. DR3 accelerations already flagged LoTr 1 and PHR J0755-3346. Nodes are the blind astrometric branch, before velocities choose an ascending node. SuWt 2's bright star is a
proven field binary rather than the central star, so its poorly constrained
outer solution says nothing about the nebula.

## Calibration came first, and it wasn't flattering

Only two of the three named benchmarks can test a period. LoTr 5 passes: DR4 gives 2,763 days against 2,689 ± 52 from two spectroscopic cycles, and our blind refit gives 2,739. MPA J1508-6455 fails the frozen 10% test, because DR4 gives 2,882 ± 899 days and our refit 2,503, while SALT spectroscopy measured 2,024 ± 22 days. The spectroscopic period costs only Δχ² = 1.8 when period alone is fixed and eccentricity and phase refit, giving an inclination of 83 degrees; it isn't a full spectroscopic (P, e, T_p) fit, so the surface is flat rather than contradictory. LoTr 1 has no measured orbital period; Martínez et al. (2022) found an 11.28 ± 0.95 year magnetic cycle, and Bhattacharjee et al. (2025) speculated that it might be orbital.

Injections on the real cadences explain the pattern. Periods of 300–800 days usually come back, 1,800 days is marginal, and 3,000 days rarely returns within 10% because DR4 astrometry spans only about 1,900 days. We therefore treat long periods as scales rather than measurements. Inclinations hold up better than periods, which matters for the alignment test.

## Which star is moving?

This question decided several results. In the barium and composite systems the cool giant owns most of the optical light, so Gaia watches the giant wobble around a hot companion. NGC 3132 is the opposite trap: the ionizing white dwarf changed identifier in DR4, has RUWE near 14 and only 21 flagged transits, and Gaia's classifier gives it a 0.84-day period we haven't tested. `nss_multiplicity` links the A star to a nearby source and the white dwarf. We claim no white-dwarf orbit.

The photocentre isn't either star, so companion masses depend on how much G-band light the companion contributes, and the equation has two branches because the wobble vanishes when the mass and flux ratios match. Pa 27 shows this best. Integrating Bond & Zeimann's two SED components over G gives a hot-to-cool flux ratio near 0.14, where the main branch needs roughly half a solar mass and the low branch about 0.15–0.25. The signed velocities are also far larger than the dark-companion photocentre predicts, which independently points to strong flux dilution.

| System | Corrected distance | Dark, 16–84% | Flux ratio 0.1 | Flux ratio 0.3 |
|---|---:|---:|---:|---:|
| WeBo 1 | 1,646 pc | 0.62–0.84 | 0.85–1.16 | 1.33–1.83 |
| LoTr 1 | 1,709 pc | 0.56–0.87 | 0.77–1.19 | 1.22–1.88 |
| LoTr 5 | 444 pc | 0.45–0.61 | 0.63–0.85 | 1.01–1.38 |
| Pa 27 | 1,465 pc | 0.10–0.15 | 0.21–0.33 | 0.45–0.69 |
| NGC 3132 A star | 818 pc | 0.38–0.43 | 0.67–0.76 | 1.27–1.45 |
| Hen 2-187 | 2,552 pc | 0.39–0.51 | 0.52–0.68 | 0.80–1.05 |
| M 3-4 | 3,431 pc | 0.55–0.81 | 0.71–1.05 | 1.09–1.60 |
| MPA J1508-6455 | 4,078 pc | 0.47–0.68 | 0.61–0.89 | 0.94–1.36 |
| FP J1912-0331 | 124 pc | 0.17–0.36 | 0.25–0.49 | 0.43–0.78 |

Mass spreads combine bootstrap uncertainty with the stated primary-mass range. Gaia's own `nss_masses` row for HD 87892 gives 0.375 [0.241, 0.529] solar masses at a flux ratio near zero, close to our dark branch; a low branch appears only at larger flux ratios, and it would flip which node the velocities select. M 3-4 doesn't require more than a solar mass. Mousley et al. state a dynamical-versus-Kiel tension for MPA J1508-6455, although their own elements give about 0.88 rather than 1.2 solar masses, so the tension is nearer 2.4 sigma.

At 818 pc the NGC 3132 wide separation becomes about 1,390 AU, with a period scale near 28,000 years for plausible total mass. That's a scale from a sky-plane separation, not a fitted orbit, and the inner companion could in principle have affected Kozai dynamics. We won't claim it shaped the shell, but we also won't claim it couldn't have mattered.

## Orbit against nebula

Only three systems have a surviving orbit and a published nebula axis we can test, so the registration forbids a headline p-value. Astrometry gives two acute angles for each, because shifting the node by 180 degrees mirrors only the sky components of the orbital normal. Signed velocities choose the ascending node, and a known receding lobe finishes the job.

| System | Astrometric branches | Velocities and kinematics | Result |
|---|---|---|---|
| WeBo 1 | Orbital | 1411 | 1406 (1389–1424) | 0.00 | 105 | 7 | 1.14 | known binary, new period |
| LoTr 5 | Orbital | 2763 | 2739 (2478–3164) | 0.29 | 137 | 353 | 1.43 | known binary, known period |
| MPA J1508-6455 | Orbital | 2882 | 2503 (2044–3733) | 0.65 | 82 | 315 | 1.82 | known binary, known period |
| NGC 3132, bystander | 52° (40–61) or 17° (12–27) | RVS z = +2.0 and Ring 1 kinematics favour one branch | about 17°, favoured |

Branch spreads propagate bootstrap orbits, the published nebula range and a five-degree position-angle sensitivity error. LoTr 5 therefore isn't a dramatic misalignment. Its folded inclination still sits at least 26 degrees from Graham et al.'s non-unique 17-degree model, which removes the super-Chandrasekhar problem while leaving a real tilt or model error. NGC 3132 stays out of the formal test because the A star didn't throw off the shell, and Kastner's section 3.1 wording conflicts with section 3.2, but Figures 4–5 match our sign; their second ring is nearly orthogonal in projection and edge-on near 78 degrees inclination. Tyndall's WeBo 1 text gives a 263-degree slit while Figure 11 draws roughly 97–99 degrees.

## Accelerations and velocities

LoTr 1's suggested 11.28-year period costs only Δχ² = 2.5 on the astrometric profile, so Gaia doesn't exclude it. Lo 8 deserves follow-up. It's a hot O(H)3 central star with no binary claim, an uncrowded field and the strongest acceleration in the sample, although no closed orbit fits the baseline. Sh 2-216 and We 1-6 are weak in the flagged transits. K 1-6 isn't a planetary nebula any more, since Merc et al. (2026) showed it's interstellar gas ionized by a white dwarf in a triple system.

The signed Keplerian template fixes period, eccentricity and phase from astrometry, so only amplitude and mean are free. WeBo 1 and Pa 27 give noisy phase and sign support rather than clean amplitudes: Pa 27 falls to 3.0 sigma when velocities are grouped by gaps over a day, its 10.8 km/s amplitude exceeds the l=0.14 photocentre scale, and WeBo 1's residual MAD is 26.7 km/s. NGC 3132 falls from 2.0 to 1.3 sigma under leave-one-out, although DR4's RVS orbit at 1.63 ± 0.49 km/s agrees in phase. LoTr 5 and PHR J0755-3346 are the clean detections. Aller et al.'s plotted LoTr 5 curve shows the steep periastron rise near BJD 2457170, matching Gaia, while their tabulated T0 lies near apastron; both stars reach periastron together, so a companion-versus-primary omega convention can't explain that offset.

Gaia also publishes three `rvs_two_body_orbit` rows here: HD 87892 at 995.24 ± 5.41 days, PHR J0755-3346 at 781.94 ± 4.00 and SuWt 2 at 2,098 ± 229. Those solutions inherit preliminary astrometric elements, so they corroborate velocities without independently discovering periods. Hen 3-1312's DR4 long SB1 replaces a DR3 solution near 15 days. Me 1-1 appears in Gaia's DR4 symbiotic paper, and its 3.2-day SB1 still rests on 13 velocities whose blind peak sits near 39 days.

## Short periods in the raw light curves

The search screened 1,891 light curves with at least 40 visits, of which 1,706 weren't in DR4 or DR3 eclipsing tables or David Jones's catalogue. It masked Gaia's six-hour spin harmonics, calibrated every star with 32 observing-group sign flips, and recovered all 19 catalogued eclipsing periods, usually at half the orbital period. Thirty-two flips can't resolve a p-value below about 0.03, so roughly 52 of the 105 nominations are expected null false positives before independent testing. K 1-6 sits in that discovery denominator because the frozen catalogues still list it, even though newer work demoted it.

PTB 19 is crowded enough to deserve suspicion. A G=14.59 star sits 5.58 arcseconds away, well inside a TESS pixel and about 30 times brighter there, with 42 stars brighter than RP 17.5 within the cone. The bright neighbour is flat in Gaia and the combined TESS waveform reaches 9.9 sigma with two-day block errors, at 6.2, 7.5 and 4.2 sigma by sector. Pixel centroiding is supporting evidence only: it has no formal uncertainty and the neighbour is just 0.27 pixels away. Gaia alone prefers twice the period for the harmonic content (χ² 269.5 at P against 133.2 at 2P, which spends four extra parameters), so 1.688 days may be irradiation or half an ellipsoidal orbit; we don't settle that here.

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
inclination reaches a solver.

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
OpenOrbit already contains 11 of the 13 astrometric orbits without nebula context. Bhattacharjee et al. (2026, arXiv:2603.23756) confirm no prior periods for WeBo 1, Pa 27 or LoTr 1. The December barium-star DR4 paper (arXiv:2612.42178) doesn't name WeBo 1 in its text, though its machine-readable table wasn't in the source we checked.

## Reproduce it

[REPRODUCE.md](REPRODUCE.md) has the commands. The short version is that
`python3 verify.py` runs offline in a clean clone, while `obtain.py` rebuilds the
committed tables from the archives and takes a while doing it.

## External Handoff

David Jones at the IAC should get the full census first, especially PTB 19.
Orsola De Marco's group can judge what HD 87892's companion and new distance change.
Henri Boffin and collaborators work on wide binaries like WeBo 1 and LoTr 5.
The Mousley team should see the MPA J1508-6455 astrometric profile.
We haven't contacted anyone, and nothing goes to a registry without you.
