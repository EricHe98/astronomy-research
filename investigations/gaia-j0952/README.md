# J0952−3827: A Candidate 12.73-Minute Eclipsing Double White Dwarf

Eric He, Independent Researcher. DOI: 10.5281/zenodo.25560838

## Abstract

J0952−3827 loses about 40% of its light for roughly 17 seconds every 6.36 minutes. The gap between dips shrank by 0.23 milliseconds per year from 2010 to 2019, shifting eclipse times by minutes across 769,000 cycles. We found the dips in Gaia DR4's individual 4.42-second detector readings. We then used the implied Gaia clock to predict which of 80 photographs taken at La Silla in 2010 should show a dip; the eight faintest photographs in La Silla fell in the predicted ten windows of the Gaia clock. DECam images corroborate the dips and Gaia astrometry pins them to J9052, while GALEX ultraviolet light supports J0952 as a hot white dwarf source, and eROSITA detected no X-rays (disfavoring bright accretion). The best explanation is two Earth-sized white dwarfs orbiting each other every 12.73 minutes. That would make J0952 a near-twin of J0651 and a valuable LISA target. A 6.36-minute pair with a distant third star remains possible, as do quiet accreting and magnetic white dwarfs. Fast southern photometry and spectroscopy in early 2027 can verify this hypothesis.

## 1. Introduction

White dwarfs are the dense remains of Sun-like stars. Each one packs roughly half the Sun's mass into a ball about the size of Earth. When two of them orbit each other in minutes (a "compact binary system"), they emit strong gravitational waves which are of scientific interest.

These systems are hard to find because the eclipses last under a minute. Most surveys expose for longer than that, or they average scans taken from longer periods into one number. Either way, the dip gets smeared out.

Gaia DR4 data is comprised of data from nine detectors. As a star crosses the focal plane, the detectors capture it in sequence, each for 4.42 seconds. The final data is averaged across these nine detectors, but the individual detector-level data is also accessible, allowing us to capture shorter eclipses.

The confirmed landmark for binary white dwarf systems is SDSS J0651+2844, a 12.75-minute double white dwarf binary discovered in 2011. Its orbital decay has been measured precisely over fifteen years of eclipse timing and spectroscopy. The orbits of compact binary systems like J0651 are affected by both general relativity and tidal physics. Finding a second system at nearly the same period would allow observers to compare the impact of relativistic effects versus tidal forces.

J0952−3827 is a faint southern white dwarf candidate at G = 20.01. SIMBAD identified it as a white dwarf candidate, but did not record its period. We found no entry for J0952 in compact-binary catalogs.

## 2. Data

We used five archival datasets (Table 1).

**Gaia DR4** facilitated the discovery. We screened 3,179 southern variable white dwarf candidates for repeated sharp losses inside visits, then checked the original detector windows. Only J0952 had at least eight qualifying dips. Gaia also supplied calibrated positions, which later let us ask which star was actually fading.

**La Silla** was our main independent check. The RApid Temporal Survey (RATS) took 80 unfiltered exposures of this field on one night in March 2010, hoping to catch exactly this kind of system. 

**DECam** added images from 2017 to 2023 that independently confirmed the timed dips, though its longer exposures gave weaker leverage on period change.

**GALEX** measured the ultraviolet light of J0952, providing strong evidence that J0952 is a hot nearby star, not a distant quasar as an automated Gaia DR3 flag had posited.

**eROSITA** looked for X-rays and found none, disfavoring an X-ray-bright accreting binary.

## 3. Discovery and Timing

At the level of the individual Gaia detector, J0952's light dips are not subtle, seeing 40% drops in luminosity. The light between dips stays flat, and alternate dips look nearly identical (Figures 1 and 2). Gaia caught 14 well-timed dips across five years. 

![Figure 1 — Four real unbinned Gaia DR4 passes](figures/fig1_gaia_passes.png)

*Figure 1. Four real Gaia passes. Each point is one 4.42 s detector reading, and the blue curve is the predicted eclipse.*

![Figure 2 — 40 s visit average vs 4.42 s per-CCD folded eclipse](figures/fig2_visit_vs_ccd.png)

*Figure 2. An individual CCD reading is able to capture J0952's light dips, while the visit average smears the dip out.

Because Gaia caught only 14 dips spread across nearly five years with long gaps in between, we had to determine how many missed blinks occurred during those gaps. It tested whole-number blink counts between widely separated dips and scored each candidate clock against all 1,082 available Gaia measurements. That matters because a wrong period does not merely miss real dips; it also predicts eclipses at times when Gaia saw J0952 shining at full brightness, which heavily penalizes it.

To verify that a steady, unchanging clock could not explain the data through a different blink count, we tested every possible whole-number count between Gaia's first and last dip for all constant periods between 2 minutes and 3 hours — 1,289,953 possibilities in total. Not a single steady period landed within 15 seconds of all 14 Gaia dips.

Then came the test that settled whether the signal was real. Before measuring J0952 in the 2010 images, we expected 10 of the 80 exposures to have caught a dip based on their timestamps. We locked down our brightness-extraction settings using nearby control stars first, without looking at J0952. All eight faintest measurements of J0952 fell in those ten windows (Figure 3). None of 193 similarly faint stars in the field scored as high. Fitting one common shift afterward puts the dips 1.5 seconds early. The nearest steady clock misses by about 153 seconds and puts its dips on flat, full light.

![Figure 3 — 2010 La Silla RATS 80-exposure recovery](figures/fig3_rats_2010.png)

*Figure 3. The 2010 La Silla test. Green bands are the ten exposures flagged from timestamps before measuring the star.*

The 2010 La Silla data is an independent corroboration of the Gaia DR4 data, as they come from two different telescopes. The interval was also shrinking by 0.23 milliseconds per year, or 2.2 milliseconds total over the 9.3-year baseline (4.4 milliseconds for a 12.73-minute orbit). Across 769,000 cycles those tiny shifts pile up to a 7.7-minute (461-second) offset relative to the 2017 reference clock, and nearly 14 minutes relative to a fixed 2010 clock. This is further evidence against a constant orbital period.

The sky mapper, a separate Gaia detector, also saw the predicted signal. The planned combination with blue and red photometry failed, largely because one flagged blue reading was nine times the median. We kept that failure in the record rather than cleaning it away after the fact. TESS observed the field too, but its 200-second exposures dilute the dip to a few percent and its pixels can't isolate the star. It decided nothing either way.

DECam agrees more quietly. Its long exposures dilute a 17-second dip into a few percent, two exposures carry most of the original weight, and one April 2023 image is fainter than even the preferred model wants. We treat DECam as support, not as a second decisive test.

## 4. What Could Cause the Dips?

The leading explanation is a detached white dwarf binary. Two similar white dwarfs orbit every 12.73 minutes and take turns blocking each other, so we see a dip every 6.36 minutes. Real stellar atmospheres can supply the brightness, colours and eclipse depths together. Gravitational waves then explain the shrinking without any extra machinery (Figure 4).

![Figure 4 — 12.73-minute vs 6.36-minute eclipse models](figures/fig4_orbits_12_vs_6.png)

*Figure 4. Two equally bright white dwarfs on a 12.73-minute orbit eclipse twice per orbit (top), whereas one hot white dwarf plus a dim cool companion on a 6.36-minute orbit produces the same 40% dips with a nearly invisible ~2% secondary eclipse halfway between (bottom).*

One alternative deserves serious room. Perhaps the pair orbits in 6.36 minutes, with a hot star providing almost all the light and a cool partner whose own eclipse we barely notice. That pair should shrink about five times faster than observed. A third white dwarf on a roughly 22-year orbit can hide the difference. As it pulls the inner pair toward and away from Earth, the light's travel time changes, and the dips seem to speed up or slow down. We built one version that fits Gaia, La Silla and DECam almost as well as the simple pair.

![Figure 5 — Leading pair beside the 22-year triple counterexample](figures/fig5_binary_vs_triple.png)

*Figure 5. The leading pair beside the triple counterexample. Spectra can separate them.*

Figure 5 puts the two surviving pictures side by side. Other ideas fare worse. Pulsations don't make flat light curves with losses this sharp and deep. A brown dwarf or ordinary star is far too big for the orbit. Dark spots can't change the light this fast. Gaia's positions put the missing light on J0952 itself, which rules out all but an extremely close blend.

The missing X-rays help, within limits. If falling gas were spinning a magnetic white dwarf faster, eROSITA should probably have seen something in 111 seconds. It saw zero counts. That favours a clean, detached pair. It doesn't exclude a quiet accreting system, and no spectrum exists yet to look for emission lines. Table 2 collects the numbers behind these comparisons.

## 5. LISA and the 2027 Observing Test

If the 12.73-minute reading holds, J0952 radiates gravitational waves at 2.62 mHz. That's squarely in LISA's sensitive band (Figure 3). The orbit is only 1.5 seconds shorter than J0651's, while the decay looks faster. With measured masses, the pair could help separate tidal heating from relativistic decay better than either system alone.

![Figure 6 — 9.3-year O−C timing curve and 4-year LISA sensitivity](figures/fig6_timing_lisa.png)

*Figure 6. Nine years of dip times curve away from any steady clock (top). The candidate sits beside J0651 in LISA's band (bottom).*

Distance still limits every LISA statement. The parallax carries a 20% error, an eclipsing system is nearly edge-on rather than face-on, and the chirp mass assumes gravitational waves cause all the decay. Figure 6 therefore shows where the candidate sits, not a promised signal-to-noise.

We haven't measured those masses. That's why the next observation matters more than another round of archival analysis.

One or two hours of fast southern photometry in January to March 2027 would cover nine or ten dips. Odd and even depths and colours may reveal two different stars. January is especially useful, because the specific triple we built runs 122 seconds late there, while the two clocks nearly coincide in March (Figure 7, Table 3). Spectroscopy goes further. Orbital speeds of hundreds of kilometres per second will say outright whether the stars repeat every 382 or 764 seconds, and a classification spectrum should expose accretion if it's there.

![Figure 7a — Wide DSS2 field and April 2023 DECam zoom](figures/fig7a_decam_wide.png)

![Figure 7b — 2027–2028 ephemeris separation](figures/fig7b_2027_ephemeris.png)

*Figure 7. Finding chart and observing test. The wide DSS2 field locates the April 2023 DECam inset; the lower panel shows why January 2027 matters.*

## 6. Summary

J0952−3827 fades by about 40% every 6.36 minutes, and the interval shrank across 2010–2019. We regard those facts as established. A 12.73-minute double white dwarf losing energy to gravitational waves is the best explanation, not yet a confirmed one.

January 2027 is the practical deadline that matters. The joint clock and the triple differ there by about two minutes, which fast photometry resolves easily. Waiting until March throws that separation away, although eclipse shape and spectra would still be worth having. We therefore present the archival case now, with observing windows attached, rather than holding it for a perfect dataset.

The method may matter as much as the object. Gaia's detector-level readings contain minute-scale eclipsers that visit averages erase, and old high-cadence surveys can test them across decades. J0952 now needs a telescope, not another archive.

### Table 1. Datasets

| Dataset | Coverage | What it settled |
| --- | --- | --- |
| Gaia DR4 per-CCD | 1,082 readings, 128 visits | Discovery and clock |
| La Silla RATS/WFI | 80 exposures, 24 Mar 2010 | Independent timing test |
| DECam | 31 images, 2017–2023 | Quieter support |
| Gaia astrometry | 1,017 positions | Which star fades |
| GALEX / eROSITA | 109 s UV / 111 s X-ray | Hot source; no X-rays |

### Table 2. Timing and physical numbers

| Quantity | Value |
| --- | --- |
| Position | 09h52m54.26s −38°27′06.6″ (ICRS) |
| G, BP−RP, parallax | 20.01, −0.077, 1.302 ± 0.257 mas |
| Dip interval | 381.858977 ± 0.000010 s |
| Reference epoch | BJD TDB 2457800.497339 ± 0.000011 |
| Interval derivative | (−7.40 ± 0.37) × 10⁻¹² s/s |
| Depths | 40.5% and 38.1%; ~17 s at half depth |
| RATS fixed test | 1.42 ± 0.36; 0/193 controls as high |
| DECam catalogue | 0.95 ± 0.19 of prediction (23 exposures) |
| GALEX FUV | 19.99 ± 0.41 mag |
| eROSITA | 0 counts; flux limit 7.4 × 10⁻¹⁴ erg s⁻¹ cm⁻² |
| 12.73-min example | ~16,000 K pair; chirp mass 0.442 ± 0.013 M☉ if decay is purely relativistic |

### Table 3. Observing windows at Cerro Tololo

| UTC date | Frozen 95% | 2010 + Gaia UTC | Joint 95% | 22-yr triple |
| --- | --- | --- | --- | --- |
| 2027 Jan 15 | ±81 s | 05:01:58.9 | ±25 s | +122 s |
| 2027 Feb 15 | ±82 s | 04:01:50.6 | ±26 s | +57 s |
| 2027 Mar 15 | ±84 s | 01:58:09.6 | ±26 s | −2 s |
| 2028 Feb 15 | ±101 s | 04:01:54.2 | ±31 s | −33 s |

## Acknowledgments

We thank the Gaia and DPAC teams, the RATS observers and ESO La Silla, NOIRLab, GALEX and the eROSITA consortium. 

This work was conducted independently in a personal capacity and does not represent the views or work of the author's employer.

AI coding agents and large language models assisted with archival data analysis, independent review, and manuscript drafting; the author takes full responsibility for all results, code, and text.

## References

Gentile Fusillo et al. 2019, 2021; Barclay et al. 2011; Hermes et al. 2012; Burdge et al. 2019, 2020, 2026; Kupfer et al. 2024; Robson et al. 2019; Brown et al. 2026.

## Appendices A–E


## Appendix A. Prior Work, Catalog Audit, and Quasar Exclusion

**Search sensitivity.** When we ran our discovery code blindly on eight already-known ultracompact binaries, only one (ZTF J0722−1839) had enough well-timed Gaia dips to clear our strict eight-dip threshold. Likewise, in tests on 672 simulated binaries, our solver recovered the exact period for 89 (~13%). The search isolates clean candidates that Gaia happened to catch mid-eclipse repeatedly, and cannot measure Galactic occurrence rates.

### Table A1. Prior identifications and searches

| Source | Reported | Bearing |
| --- | --- | --- |
| Gentile Fusillo et al. 2019 (DR2) | P_WD = 0.801; 27,300 ± 8,400 K; 0.54 ± 0.46 M☉ | First white dwarf identification |
| Gentile Fusillo et al. 2021 (EDR3) | P_WD = 0.976; 14,380 ± 3,685 K; 0.28 ± 0.19 M☉ | Single-star fit; no period |
| ESO RATS 084.D-0054(A) | Field B6, 2010 March 24, 80 White exposures | No linked publication found |
| GALEX J095254.2−382705 | 19.97 ± 0.32 catalog; 19.99 ± 0.41 aperture | Hot source; both periods fit |
| Gaia DR3 I/356/qsocand | z = 2.68, flag 10 | GALEX would sample 365–485 Å rest-frame, below the 912 Å Lyman edge |
| Gaia DR4 variability | Class score 0.947; 115.38 min sinusoid | Absent from eclipsing and short-timescale tables |
| ZTF J0722−1839 benchmark | Recovered 711.27445 s | Half of 1,422.548655 s, no period supplied |
| J0651 | 765.206543 s; early −0.31 ± 0.09 ms/yr | Near-twin comparison |
| Burdge et al. 2026 | arXiv:2612.20959, 1.64 billion series | J0952 absent from Table 6 |

SIMBAD lists exactly the two Gentile Fusillo references. Priority remains provisional, because unpublished and unindexed work can't be excluded.

## Appendix B

### Why did Gaia catch only 14 dips in 1,082 measurements?

Gaia took those readings in **128 usable visits**, usually eight or nine 4.42-second readings in a row. One dip could dim several of them. Nine readings cover about 40 seconds of the 381.86-second cycle. With random start times, that gives a full visit a **10.5% chance** of catching a dip’s midpoint (40 ÷ 381.86). That works out to about 13.4 visits out of 128, close to the 14 dips seen in the images. The actual spacing and gaps matter. A partial dip can pass the checks while a poorly sampled midpoint can fail.

How many *readings* fell within 10 seconds of a fitted midpoint? Uniform sampling suggests 1,082 × 20/381.86 ≈ 56.7. The [five central four-second bins](evidence.json) contain **62 readings across 18 visits**, of which 14 passed the image checks. We fitted the clock to these same Gaia data, so this rough comparison gives neither independent confirmation nor a false-alarm probability.

### Table B1. Dip-interval derivative error budget

| Source | Effect (10⁻¹² s/s) |
| --- | --- |
| Local fit curvature | 0.12 |
| Omit each of 56 groups | 0.17 |
| Omit each of 12 half-years | 0.36 |
| Shape or free depths | −7.40 to −7.35 |
| Zero flags / ESA errors | −7.36 / −7.40 |
| Adopted | 0.37 |

Fourteen Gaia centres give 22.87 s RMS for a line and 1.46 s for a quadratic, whose derivative is −7.35 × 10⁻¹² s/s. Robust Gaussian alias costs are 881 for the changing clock, 1,051 for the next spacing and 1,124 for the strongest steady rival. Those costs aren't detection probabilities.

### Table B2. RATS twice-log predictive likelihoods

| Family | Reference | 15 s jitter |
| --- | --- | --- |
| Changing 381.86 s | 293.98 | 292.76 |
| Nearby steady | 258.81 | 262.65 |
| Changing 1,146 s | 84.22 | 84.16 |
| Steady 1,154 s | −28.12 | +3.98 |

The changing clock leads by Δ = 35.17 without jitter and Δ = 30.11 with it. La Silla difference imaging puts the missing light 0.09″ from the star. Gaia DR4 EPOCH_ASTROMETRY gives −0.56 ± 3.05 mas east and −3.21 ± 3.27 mas north, about 0.003″ in total, which leaves only blends closer than roughly 11 mas.

## Appendix C


### Table C1. DECam amplitudes and scores

| Subset | Result |
| --- | --- |
| NSC 23 frames | 0.95 ± 0.19; 43/32,768 random night shifts as good |
| Without 15-frame 2018 night | 0.795 ± 0.319 (2.49σ) |
| 31 InstCal frames | 1.13 ± 0.23; without 2018, 1.25 ± 0.62 (2.00σ) |
| Raw counts | 1.05 ± 0.17 |
| Equal-footing scores | 55.68 changing vs. 51.34 steady; without 2018, 8.73 vs. 7.80 |

Frame 1194211 lasted 90 s in r band. The star gave 88% of the earlier red average, against 94% for the changing clock, 101% for the steady clock and 93% for the 1,146 s alternative. One dip of the measured shape contains 7.14 s of missing light, so it can remove at most 7.9% of a 90 s exposure. A dip plus the 4.4% offset seen across three similarly blue comparison stars can explain the apparent depth, though the reference levels differ.

## Appendix D


### Table D1. Montréal DA+DA examples

| Quantity | 12.73 min | 6.36 min |
| --- | --- | --- |
| Masses | 0.54 + 0.59 M☉ | 0.36 + 0.56 M☉ |
| Temperatures | 16,200 / 15,800 K | 16,400 / 5,400 K |
| Visible light | 54% / 46% | 98% / 2% |
| Peak speeds | 559 / 514 km/s | 765 / 492 km/s |
| Far-UV magnitude | 20.06 | 20.05 |
| GR dip drift | −0.28 ms/yr | −1.20 ms/yr |

An equal-mass illustration has 0.51 M☉ stars, radii near 9,600 km, a 126,000 km separation and 1,035 km/s relative speed. Its central eclipse lasts 37 s, against 73 s for the corresponding short-orbit calculation, and formal merger takes about 610,000 years. Conditional detached-model weights favour the long orbit by over 99% with equal priors and 65.5–65.7% under skeptical assumptions. Those aren't probabilities that the star is a binary. A 0.5 M☉ companion at 32 AU can still supply half the apparent drift at 1.51 s weighted RMS.For a 0.6 M☉ magnetic white dwarf whose spin-up came entirely from steady disk torque, 1% of the power in soft X-rays predicts 36 or 92 eROSITA counts in 111 s, depending on dips per turn. We observed zero. Bohlin et al.'s relation turns E(B−V) = 0.15–0.21 into N_H ≈ 9–12 × 10²⁰ cm⁻², above the archive's 3 × 10²⁰ cm⁻², so absorption weakens the intrinsic limit for very soft sources.

## Appendix E


### Table E1. CTIO observer windows

| Date | Frozen UTC / BJD_TDB | Frozen 1σ / 95% | Joint UTC / BJD_TDB | Joint 1σ / 95% | Steady | Triple |
| --- | --- | --- | --- | --- | --- | --- |
| 2027 Jan 15 | 05:02:01 / 2461420.712781 | ±41 / ±81 s | 05:01:58.9 / 2461420.712750 | 12.6 s / ±25 s | −21 s | +122 s |
| 2027 Feb 15 | 04:01:53 / 2461451.672339 | ±42 / ±82 s | 04:01:50.6 / 2461451.672308 | 12.8 s / ±26 s | −7 s | +57 s |
| 2027 Mar 15 | 01:58:12 / 2461479.586767 | ±42 / ±84 s | 01:58:09.6 / 2461479.586735 | 13.0 s / ±26 s | +6 s | −2 s |
| 2028 Feb 15 | 04:01:57 / 2461816.672376 | ±51 / ±101 s | 04:01:54.2 / 2461816.672339 | 15.4 s / ±31 s | +175 s | −33 s |

The joint February 2027 error becomes 9.1 s with a 1 s La Silla clock allowance and 19.6 s with 15 s. January best separates the triple; the steady rival separates more clearly in 2028. Record neighbouring cycles in either case.The repository holds prediction.json for the frozen clock, evidence.json for figure data and tests, JOURNAL.md for the research record, REPRODUCE.md for replay instructions and eclipses.png for the summary figure. The handoff asks a southern group for at least an hour of 1–3 s multicolour photometry, then phase-resolved spectroscopy.
Figures 1-6 are embedded in the HTML version in section order.

