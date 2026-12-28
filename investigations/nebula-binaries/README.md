# Hidden binary orbits inside planetary nebulae

Some dying stars don't fade alone. A companion can pull the glowing shell a
star throws off into a ring, and Gaia DR4 can now watch that companion move in
three dimensions. WeBo 1 is the clearest case here: its binary takes **1,415
days** to complete an orbit, and the orbit sits within about 14 degrees of the
plane of the nebula's thin ring. LoTr 5 doesn't cooperate. Its orbit is 62
degrees away from the published nebula axis, which means either the nebula
model is wrong, the system really is tilted, or a third star is involved.

Gaia's pipeline extracted the catalogue orbits, so we won't present them as
our discoveries. Our work starts after that. We refit every orbit blind from
the raw transits, worked out which star is actually moving, turned the
photocentre wobble into companion masses without assuming the companion is
dark, compared each orbit with its nebula in three dimensions, and searched
the raw light curves for short periods nobody had catalogued as binaries.

![Gaia transits for WeBo 1 and NGC 3132, nebula alignment, and PTB 19 in Gaia and TESS](nebula-binaries.png)

## What we'd claim, and how strongly

**Established as Gaia orbits, with new periods for known binaries.** WeBo 1
(1,415 d), LoTr 1 (about 2,380 d) and Pa 27 (1,516 d) were known composite
systems without orbital periods. Their blind refits land on the catalogue peaks,
no scanning-law alias comes close, and the signals are hundreds to thousands of
times stronger than anything our null injections produced. LoTr 1's period runs
past the 1,900-day DR4 baseline, though, so its exact value stays provisional.

**Probable new inner binary in NGC 3132.** The catalogue entry isn't the famous
ionizing white dwarf. It's HD 87892, the bright A star 1.7 arcsec away, and that
star has a 996-day companion. The wide pair takes roughly 25,500 years, so this
has to be a third body around the A star. It couldn't have shaped the nebula,
and its inclination only looks aligned until you include the node angle.

**Probable binaries with no prior evidence found.** Hen 2-187 (1,195 d) is the
cleanest, since the moving source is probably the hot ionizing star itself.
PHR J0755-3346 has independent support from Gaia's spectrograph, which found
750 days where astrometry found 779, but the star's link to the nebula was
already doubtful. M 3-4, Fr 2-2 and Fr 2-15 carry real-looking orbits attached
to less secure identities, and FP J1912-0331's 17.3-day orbit is weak enough
that we'd call it suggestive.

**One new independent confirmation at short period.** PTB 19's 1.68805-day
Gaia waveform appears in phase in TESS at 15 grouped standard errors, well
ahead of its control apertures. An unrefereed Skydex survey had already listed
that period in a Gaia-only table on 15 December 2026 without confirming it, so
priority for the period isn't ours. The TESS confirmation is.

## The census

The frozen sample is the union of Chornay & Walton (2021) with reliability at
least 0.5 and González-Santamaría et al. (2021) Groups A and B: 2,389 sources,
of which 2,306 map to a unique probable DR4 match. The other 83 stay in the
denominator, and the 39 that kept their old identifier form a labelled
sensitivity set that produced no orbit, acceleration or eclipsing solution.

DR4 gives this sample 21 two-body-orbit rows for 19 sources, seven
accelerations, 19 eclipsing binaries, one variability-induced mover and 58
resolved-pair rows. There are no multiple orbits, no non-linear spectroscopic
solutions, no compact companions and nothing in the supplementary tables. DR3
had two orbits and 32 eclipsing binaries for the same stars, so most of the
astrometric census is genuinely new in DR4. The resolved pairs are mostly
close-pair bookkeeping rather than physical companions, and we don't claim them.

| Nebula | DR4 type | Catalogue P (d) | Blind refit P (d) | e | i | Node | Photocentre (AU) | Prior status |
|---|---|---:|---:|---:|---:|---:|---:|---|
| Fr 2-15 | Orbital | 431 | 432 (426–438) | 0.05 | 85 | 74 | 1.06 | no prior binary evidence found |
| Pa 27 | Orbital | 1540 | 1515 (1469–1596) | 0.40 | 121 | 5 | 0.28 | known binary, new period |
| Fr 2-2 | Orbital | 1317 | 1317 (1315–1321) | 0.21 | 53 | 9 | 0.67 | no prior binary evidence found |
| LoTr 1 | Orbital | 2555 | 2380 (2251–2577) | 0.17 | 30 | 147 | 1.72 | known binary, new period |
| LoTr 5 | Orbital | 2763 | 2755 (2538–2982) | 0.27 | 133 | 171 | 1.49 | known binary, known period |
| FP J1912-0331 | Orbital | 17 | 17 (17–17) | 0.53 | 83 | 52 | 0.04 | no prior binary evidence found |
| WeBo 1 | Orbital | 1411 | 1415 (1400–1431) | 0.02 | 105 | 7 | 1.25 | known binary, new period |
| NGC 3132 | Orbital | 992 | 996 (992–1000) | 0.09 | 154 | 118 | 0.42 | known wide binary, new inner period |
| PHRJ0755-3346 | Orbital | 778 | 779 (776–783) | 0.22 | 91 | 43 | 0.51 | no prior binary evidence found |
| M 3-4 | Orbital | 1314 | 1315 (1274–1348) | 0.25 | 160 | 179 | 1.77 | no prior binary evidence found |
| SuWt 2 | OrbitalPoorlyConstrained | 3253 | 2531 (2114–2767) | 0.49 | 100 | 168 | 1.67 | known binary, known period |
| MPA J1508-6455 | Orbital | 2882 | 2573 (2148–2823) | 0.66 | 81 | 135 | 2.51 | known binary, known period |
| Hen 2-187 | Orbital | 1201 | 1195 (1181–1220) | 0.20 | 88 | 31 | 1.20 | no prior binary evidence found |

Intervals come from resampling the raw transits. SuWt 2's bright star is a
proven field binary rather than the central star, so its poorly constrained
outer solution says nothing about the nebula.

## Calibration came first, and it wasn't flattering

Only two of the three named benchmarks can test a period. LoTr 5 passes: DR4
gives 2,763 days against 2,689 ± 52 from two spectroscopic cycles, and our
blind refit gives 2,755. MPA J1508-6455 fails the frozen 10% test, because DR4
gives 2,882 ± 899 days and our refit 2,573, while SALT spectroscopy measured
2,024 ± 22 days in November 2026. LoTr 1 has no published orbital period at
all, despite often being treated as a benchmark.

Injections on the real cadences explain the pattern. Periods of 300–800 days
usually come back, 1,800 days is marginal, and 3,000 days almost never returns
within 10% because DR4 astrometry spans only about 1,900 days. We therefore
treat long periods as scales rather than measurements. Inclinations hold up
better than periods, which matters for the alignment test.

## Which star is moving?

This question decided several results. In the barium and composite systems the
cool giant owns almost all the optical light, so Gaia watches the giant wobble
around a hot companion it barely sees. NGC 3132 is the opposite trap: the
ionizing white dwarf changed identifier in DR4, has RUWE near 14, only 26 usable
transits and residuals of several milliarcseconds from its bright neighbour and
the nebula. We claim no orbit for it.

The photocentre isn't either star, so companion masses depend on how much G-band
light the companion contributes. Pa 27 shows this best. Its wobble is tiny,
which would imply a 0.11–0.15 solar-mass companion if the hot star were dark,
but Bond & Zeimann already found that star in the ultraviolet. At a flux ratio
of 0.3 the same wobble needs 0.48–0.68 solar masses, exactly where a white
dwarf should sit.

| System | Distance | Dark companion | Flux ratio 0.1 | Flux ratio 0.3 |
|---|---:|---:|---:|---:|
| WeBo 1 | 5,900 ly | 0.73–0.91 | 0.98–1.24 | 1.52–1.96 |
| LoTr 1 | 6,300 ly | 0.71–0.88 | 0.95–1.21 | 1.48–1.91 |
| LoTr 5 | 1,500 ly | 0.49–0.60 | 0.68–0.85 | 1.07–1.38 |
| Pa 27 | 5,200 ly | 0.11–0.15 | 0.23–0.32 | 0.48–0.68 |
| NGC 3132 A star | 2,800 ly | 0.41–0.44 | 0.71–0.78 | 1.32–1.47 |
| Hen 2-187 | 10,200 ly | 0.58–0.65 | 0.76–0.85 | 1.15–1.30 |
| FP J1912-0331 | 410 ly | 0.27–0.30 | 0.37–0.43 | 0.60–0.69 |

Masses are solar masses, across the stated primary-mass range in
`literature.py`. The hot companions in WeBo 1 and LoTr 1 probably contribute
little G light, so the dark end is the relevant one there, and both land near a
heavy white dwarf. M 3-4 and Fr 2-15 need more than a solar mass even when dark,
which is a reason to doubt their parallaxes, their identities or their nebulae
before inventing exotic companions.

## Orbit against nebula

Only three systems have a surviving orbit and a published nebula axis we can
test, so the registration forbids a headline p-value and we won't manufacture
one. The pre-declared statistic, mean absolute inclination difference, is 12.5
degrees for those three. The sharper test uses the node angle too, because
astrometry gives a three-dimensional orientation that photometric binaries
never could.

WeBo 1 sits 14 degrees from aligned and MPA J1508-6455 also sits 14 degrees
away, even though MPA's astrometric period was poor. LoTr 5 is 62 degrees off.
That last result does real work: Jones et al. showed in 2017 that the nebula's
17-degree inclination forced a super-Chandrasekhar companion, and Gaia's folded
inclination of 47 degrees removes the mass problem while creating an alignment
problem. One of the nebula model, coplanarity or a third body has to give.

NGC 3132 stays out of the test because the A star didn't shape the shell. It's
still a useful warning. Its folded inclination of 26 degrees sits inside the
nebula's 15–45 degree range and looks like a triumph in one dimension, while
the three-dimensional angle is 54 degrees. LoTr 1 has no numeric nebula
inclination; its near-circular shell and 30-degree orbit are only qualitatively
consistent. Hen 2-187, Fr 2-2, Fr 2-15 and M 3-4 have no reliable published
geometry at all.

## Accelerations and velocities

Lo 8 deserves follow-up. It's a hot O(H)3 central star with no binary claim, an
uncrowded field and the strongest acceleration in the sample, although no closed
orbit fits the baseline. Sh 2-216 and We 1-6 are weak in the raw transits and we
wouldn't spend telescope time on them from this alone. K 1-6 isn't a planetary
nebula any more, since Merc et al. (2026) showed it's interstellar gas ionized by
a white dwarf in a triple system.

Gaia velocities share the spacecraft but not the astrometric photons. They
recover PHR J0755-3346 blind at 748 days, support LoTr 5 at roughly the expected
amplitude, and stay consistent with the small signal NGC 3132's A star should
show. Hen 3-1312 has a 2,110-day spectroscopic solution with no astrometric
orbit. Me 1-1's 3.2-day SB1 rests on 13 velocities whose own blind peak sits near
39 days, so we'd treat that catalogue row as unreliable.

## Short periods in the raw light curves

The search screened 1,891 light curves with at least 40 visits, of which 1,706
weren't in DR4 or DR3 eclipsing tables or David Jones's catalogue. It masked
Gaia's six-hour spin harmonics, calibrated every star with 32 observing-group
sign flips, and recovered all 19 catalogued eclipsing periods, usually at half
the orbital period. Injections say plainly what it's good at: irradiated
sinusoids usually come back, while narrow eclipses mostly don't.

105 discovery-set stars passed the nomination rule, and we tested the strongest
25 in ASAS-SN, ZTF where IRSA answered, and TESS forced photometry with control
apertures. ASAS-SN confirmed none of them, because nebular light dilutes these
faint stars too much. TESS confirmed four in phase. Three of those four were
already claimed by Skydex; PTB 19 wasn't confirmed anywhere before.

| Nebula | Period (d) | Gaia power | Gaia classifier match | Skydex, 15 Dec | TESS z | Confirmed here |
|---|---:|---:|---|---|---:|---|
| PHR J1007-5304 | 1.18082 | 0.983 | yes | claimed | 23.6 | **yes** |
| M 1-23 | 1.49265 | 0.982 | yes | unclaimed table | 2.2 | no |
| Hen 2-112 | 1.05020 | 0.978 | yes | claimed | 28.5 | **yes** |
| Wray 17-59 | 16.05180 | 0.955 | yes | unclaimed table | 1.4 | no |
| PTB 31 | 0.97547 | 0.951 | yes | claimed | 5.1 | **yes** |
| PTB 19 | 1.68805 | 0.935 | yes | unclaimed table | 15.2 | **yes** |
| Pa 50 | 0.22495 | 0.906 | yes | claimed | 1.1 | no |
| MPA J0913-5445 | 1.94439 | 0.893 | yes | unclaimed table | 2.0 | no |
| SuWt 3 | 6.46105 | 0.891 | yes | unclaimed table | 0.6 | no |
| M 2-42 | 5.89887 | 0.876 | yes | unclaimed table | 3.3 | no |
| MPA J1240-5347 | 4.48117 | 0.855 | yes | unclaimed table | 0.7 | no |
| Hen 2-262 | 1.61745 | 0.855 | yes | unclaimed table | -1.5 | no |
| M 1-22 | 0.35907 | 0.837 | yes | unclaimed table | 3.6 | no |
| SaSt 3-166 | 0.39076 | 0.794 | yes | claimed | 3.1 | no |
| Mul 13 | 0.22949 | 0.765 | yes | unclaimed table | -0.6 | no |
| Th 4-10 | 2.55559 | 0.739 | no | unclaimed table | 1.0 | no |
| NGC 6439 | 3.66418 | 0.729 | yes | unclaimed table | 0.1 | no |
| Terz N 7 | 0.36070 | 0.726 | yes | unclaimed table | 0.1 | no |
| PHRJ1551-5653 | 0.36975 | 0.716 | yes | not listed | 2.3 | no |
| MB4001 | 1.11420 | 0.691 | no | not listed | 2.4 | no |
| FBP2 | 15.57857 | 0.672 | no | not listed | -0.7 | no |
| PHRJ1826-0953 | 1.99873 | 0.667 | yes | not listed | -0.2 | no |
| PPA1835-3324 | 11.43156 | 0.667 | no | not listed | 0.7 | no |
| BMP J1128-6121 | 4.31894 | 0.659 | no | not listed | 1.3 | no |
| MPA J1656-3841 | 0.15890 | 0.658 | yes | not listed | 0.8 | no |

Gaia's classifier had already found most of these frequencies in the same
photometry, which is another reason not to call the periods ours. A failed TESS
test doesn't kill a strong Gaia period either, since these stars are faint and
the nebula shares the pixel. It does mean we won't promote it.

## Methods in brief

The registration in [JOURNAL.md](JOURNAL.md) was committed before any outcome
table or epoch was downloaded, with three dated amendments. The analyst wasn't
blind, because the commission named several objects, but no published period or
inclination reaches a solver.

Astrometry uses transit medians of the AF CCDs Gaia used, with published centroid
errors that exclude the single-star excess noise. Each fit carries five
astrometric offsets plus a Keplerian orbit, searched blind from a circular
periodogram and again from the catalogue solution. We record the strongest rival
peak, the scanning-law scales at 63, 183, 365 and 731 days, and refits with the
parallax free, fixed and zero. Fr 2-15 and M 3-4 survive those tests as signals,
but their small parallaxes make the masses fragile.

Companion masses use `a_phot^3 / P^2 = M_total * |q/(1+q) - l/(1+l)|^3`, with
bootstrap draws keeping semimajor axis, parallax and period correlated. Infrared
fluxes in a planetary nebula usually belong to the nebula, so we didn't let WISE
pretend to measure a flux ratio. Alignment folds orbital inclination into 0–90
degrees, canonicalises the node to 0–180 as Gaia does, and compares unsigned
axes in three dimensions.

Priority searches covered arXiv, Zenodo, OpenAlex, VizieR mirrors, SIMBAD mirrors
and VSX, including the last 30 days. CDS was unavailable for much of the work, so
some negatives rest on mirrors and full texts rather than authoritative
bibliographies. Sainty et al. (arXiv:2612.34184) had already published a DR4
orbit for a newly found nebula, and an unrefereed AS-026 list named Fr 2-15.
OpenOrbit's generic DR4 catalogue may contain some of these sources unidentified;
we didn't check membership, so novelty wording stays narrow.

## Reproduce it

[REPRODUCE.md](REPRODUCE.md) has the commands. The short version is that
`python3 verify.py` runs offline in a clean clone, while `obtain.py` rebuilds the
committed tables from the archives and takes a while doing it.

## External Handoff

David Jones at the IAC maintains the binary central-star catalogue and should get
the full census first, especially PTB 19 and Lo 8. Orsola De Marco's group knows
NGC 3132's architecture best and can say whether an A-star companion changes it.
Henri Boffin and collaborators work on wide CSPN binaries like WeBo 1 and LoTr 5.
The Mousley and Jones team should see the MPA J1508-6455 period discrepancy. We
haven't contacted anyone, and nothing here goes to a registry without you.
