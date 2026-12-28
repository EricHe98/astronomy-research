# KH 15D observing journal

## 2026-12-27 UTC · design before opening spectra or epoch streams

Three alternatives sized from papers and archive metadata under the autonomous research mandate. No outcome cuts.

* Can a moving dust screen let us follow both young stars in KH 15D at different times? A velocity curve through obscuration could distinguish whose light escapes and, **if direct and sufficiently phase-resolved**, constrain the mass ratio. Twenty-one ESO GIRAFFE target spectra in 2011–12 include three right before closest approach. At 17,000 resolving power one element is 18 km/s, yet competing stellar lines should separate by up to 110 km/s. A cool-star line forest can beat the resolution at adequate S/N. Nebular subtraction, rotational masking (several km/s) and a disk mirror could dominate faint states. Test with independent Keck and Gaia data. This has leverage beyond one existing velocity.
* Will V907 Sco’s returning eclipses deepen at the rate predicted for a tilting orbit? Compare TESS 91–93 against 13, 39 and 66 and [Zasche et al.](https://arxiv.org/abs/2302.04613), using the earlier eclipse growth and HS Hya's disappearance as recovery controls. Order 0.1 mag vs mmag precision, but dilution and nodal degeneracies over a short baseline. Independent ground minima and velocities can test the model. Mostly a forecast update.
* Is the magnetic white dwarf in V1500 Cyg still catching up with its orbit? Eight TESS sectors (15–16, 55–56, 75–76, 82–83), BY Cam and AR Sco beat controls, independent ZTF photometry. Percent-scale spin/orbit difference, but changing accretion geometry can shift maxima by ~0.05 cycles and mimic a small derivative. [Existing TESS detection](https://doi.org/10.1088/1538-3873/ac27f9) and crowding lower the chance of settling the torque.

### Predictions and limits

[Capelo et al.](https://arxiv.org/abs/1208.5497) already identified star B in 2012 near apastron and measured +39.9 km/s on March 13. [Hamilton et al.](https://arxiv.org/abs/2608.10142) discuss B vs back-reflected A during earlier faint states. A sign reversal alone cannot decide between those mechanisms. The new question is whether one star's direct velocity curve explains the 2011–12 spectra **through the changes in brightness**, including the near-periastron tail, and repeats at later epochs. No claim to first detection of B.

* Take all 21 unique ESO Phase 3 GIRAFFE kh15d HR15N exposures in 088.C-0239(A), including two same-night pairs. Count nights as independent at most. Keep weak, contaminated and missing observations visible. Separate profile strength, continuum and line shape from measured velocity. Use the complete same-field comparison fibres where feasible to test sky, bleed and wavelength stability. Calibrate before interpreting the target sequence. Use archival A (bright spectra against [Winn et al.](https://arxiv.org/abs/astro-ph/0602352) Table 1, or independent RV standards) and recover Capelo's March 2012 HIRES velocity without feeding the peak finder their answers. Target agreement within 5 km/s. Use photospheric lines, mask Hα/nebular and telluric regions and check lithium and disjoint metal bands. Check vacuum/air and heliocentric signs with standards and sky. Inject attenuated shifted photospheric spectra over real noise and use mismatched velocities, comparison spectra or scrambled nights for empirical false peaks. Estimate night and template floors from controls.
* [Poon et al.](https://arxiv.org/abs/2009.14204) Table 2 reference P=48.3777 d, Tp=2452354.18, e=0.5784, ω=11.8°. Set u=cos(ν+ω)+e cos ω. For sizing only, A≈18.6+40u, B≈18.6−37u (heliocentric km/s). Predict +30 to +35 for B on JD 2455899, 5912, 5945–50 vs ~+2 to +5 for A. **Hold out** last three GIRAFFE spectra until templates and masks are fixed. JD 2455977, 5979, 5981 predict roughly −1, −17, −37 for B vs +40, +57, +79 for A. Test continuous velocities against both signs, stationary and composite models. No tuning ephemeris on faint peaks to claim agreement. Vary waveform, zero point and period including the 48.365 d photometric sensitivity. Require coherent multi-night and multi-line evidence with empirical controls beating the null at 1% for a strong detection, or report narrower measurements.
* Withhold later Keck/HIRES epochs (2013, 2014, 2020 where reduced flux exists) and Gaia DR4 source 3326686439745822336 epoch velocities from training. B should be red of systemic at bright apastron, A blue. Pair Gaia transits with G where possible (G<15.3 bright, otherwise retain separately). Model scatter and compare visibility with independent photometry. If only the bright arc is reliable, report its velocity, no dynamical masses from assumed component identity or fixed γ. Partial occultation can displace a centroid by order v sin i. In obscuration test reflection, blends, stationary nebular/sky features and mixtures before attributing any velocities to stars. Separate any retrospective tests below.

## Retrospective branch · 2001 line splitting

The 21 GIRAFFE headers put the fibre at 100.292416°, +9.476528°, ~3.15 arcsec from the lone Gaia target. The first 18 have no clear recurring predicted B peak. Retain all, check the reserved three with the same 6446–6816 Å air photospheric mask (remove 6536–6595, 6674–79, 6704–11 and 6714–35). No velocity claim from blank sky. The A benchmarks gave +9 and +12. KOA March 2012 automatic flux extraction failed, but retracing the raw images against the supplied wavelength arrays gives about +35, near the edge of the 5 km/s check. Test the wavelength zero separately.

While checking UVES against Hamilton et al. (2003) I searched the other two integrations on 2001 Dec 14. Both show two broad correlations near −16 and +60 km/s over 4800–6815 Å. All wavelengths in these two exposures are discovery data. The exposures share one night. [Herbst et al. 2008](https://arxiv.org/abs/0803.1782), Fig. 3 and supplement already report splitting in eclipse, including a **2004** mid-eclipse case. Test the size and widths of the split and their interpretation, not the existence of eclipse doubling in general. Under direct light the separation must be |u| × (K_A + K_B), independent of γ and mass ratio at fixed total mass. Compare with the Poon and Winn clocks, profile phase uncertainty against bright A velocities, allow rotational displacement and test alternative scattering geometries. No post-hoc null probability for finding this exact phase.

Before reducing independent close passages, prioritize both 2004 March nights and 2013 Jan 27 in the Keck archive. Poon's 1.32-solar-mass orbit predicts direct separations of order 40, 75 and 110 km/s respectively. Earlier periastron can fit a smaller split on 2001 Dec 14 but enlarges the March 10 prediction. Search blindly for two independently moving sets of absorption lines, compare separation rather than assigning star names by sign and report unresolved cases. Require recovery with disjoint spectral regions and single-star controls, model false structure from the template and measure sensitivity with injections. For oversampled spectra use wavelength blocks. None of these checks changes the original visibility test.

## Retrospective validation · independently centered Gaia–ESO fibres

A wider identifier check yielded three other ESO exposures at the correct coordinates, 11598-M (Gaia–ESO 06411034+0928334), within 0.13 arcsec, on MJD 56266 and 56268. Their metadata and archive S/N are known, but the fluxes and combined RV have not been examined. On the bright-star plus split interpretation, a trial earlier periastron solution (P 48.3777, Tp 2452352.53, e 0.57, ω 7.3°, masses 0.68 and 0.79, γ 18.67) predicts roughly −3 and +44, then −22 and +66 km/s. Poon predicts +6 and +34, then −6 and +49. Apply the GIRAFFE mask and retain only clear line sets, noting the lower resolving power and nebular contamination. The coadd reuses these same exposures. This is a post-discovery test, not part of the original screen.

## Retrospective line check · before inspecting eclipse lithium

The forest of lines gives centers near (−16, +61) in UVES 2001 Dec 14 and (−29, +75) km/s in HIRES 2004 Mar 12. Mar 10's weaker shoulder fails the empirical trough test. Lithium 6707.8 Å was masked in the UVES fits. Use it as a held-out line for UVES. The first HIRES correlation used a direct standard with weak lithium but included this region in early exploratory work. Treat it as a consistency check only for Keck. The 2012 benchmark lithium and GIRAFFE minima have been seen. At fixed forest velocities test a two-absorption template against one feature, linearly detrending the local continuum, carrying both exposure halves, and testing nearby continuum windows. Do not train the velocities on this line or count it as a separate night. A missing lithium split weakens a simple two-photosphere interpretation only if sensitivity is sufficient. Nearby Fe I and sky residuals can contribute.

## Retrospective checks after inspecting the fits

Lithium did not settle the interpretation. Before comparing the weak night in more detail, keep its two-peak fit out of the orbit test. At the actual Keck March 10 noise level, inject the single-star standard profile twice at **each** published geometry's velocities with a red-to-blue peak ratio of 1, 1/2 or 1/4. Ask how often a trough as weak as observed is possible, conditional on width and peak height. No new selection or significance test. Also exclude the region of Herbst et al.'s published correlation by dropping complete wavelength blocks (the 6440–6450 Å band plus a velocity margin) on all three nights. Compare this to the two unseeded half-spectrum searches. Reproduction on different lines is a control for dependence on that spectral interval, not a new eclipse.

### Spatial control before extracting off-axis correlations

The 2004 Keck pointing headers differ by several arcseconds from today's coordinates. The two-dimensional C5 frames have the same 7″ slit, 1×2 binning and rotator setting near 90°. A superposed neighbor at a different position along the slit could create a second spectrum. Test the two *already fitted* velocities on the same trace at offsets −6, −4, −2, 0, +2, +4 and +6 binned pixels, keeping the sky strips fixed. An off-center signal would weaken association. This cannot exclude an unresolved interloper or photons scattered inside the seeing disk.

## Results · December 27

### Original test and benchmark ledger

The continuous B curve failed. No orbit or masses from this sample. The eclipse measurement is a separate retrospective question, registered for the Keck check after inspecting UVES. The old Keck eclipses were already known to the observers. The peak searches used no input velocity predictions. Neither the target identities nor their literature histories were blind.

| Stream | Disposition |
|---|---|
| 21 GIRAFFE HR15N exposures, 19 nights | Offset 3.13″ versus median 0.10″ for 73 other field records. One comparison fibre (400007686) across the sequence has median peak contrast 10.09 near +20 km/s. The target maximum is 4.63. The three reserved peaks −15, +40, −13 have contrasts 2.29, 1.49, 2.31. No useful velocities. |
| Three centered Gaia–ESO exposures | +9, −3, +90 with contrasts 3.24, 2.69, 2.28. No credible recovery of the predicted sequence. |
| 13 Gaia RVS epochs including 7 bright | All invalid, reason 2048. Even exploratory stacks using [Blomme et al.'s grid](https://arxiv.org/abs/2612.04042) have weak maxima (+58 all, +62 bright). No orbit weight. |
| 14 UVES products | Two benchmark spectra, two eclipse integrations and ten 2004 December ingress spectra. The ingress grid maxima run +6, 6, 8, 8, 8, 12, 12, 34, 30, 32 km/s. A reversal is ambiguous. The 2001 December egress midpoint JD 2452264.702 differs from the published 2452263.764. Use only as a rough check. |
| 2004 March Keck | 15 full integrations plus two standards. Omit a 268 s March 12 exposure from the homogeneous 1800 s stacks (2.1% of that night's target time). One strong night of two. |
| Four later Keck visits and one standard | 2013 January 27, 481 s, no reliable trace. Other three recovered. The +2.57, +1.62, +3.57 km/s corrections give +37.49 ± 3, +31.96 ± 3, +35.46 ± 3.57 versus B predictions +33.92, +30.85, +33.65 and A +0.22, +3.90, +0.55. March 2012 meets the 5 km/s benchmark even before correction (+34.92 vs +39.9). The later two epochs independently favor B **if direct**. |
| Three FEROS checks | Header positions more than 36″ away. Identity uncertain. Excluded. |

The controls have different jobs. The field fibre tests the instrument. The UVES bright profiles and HD 36003 test the velocity sign and scale. The Keck stacks test recurrence on separate nights and hardware. They do not validate the sizes of the UVES shifts at the same orbital phase.

### Strength and sensitivity

The trough rule and exact simulation were retrospective. Randomly flip whole mean-subtracted spectral blocks, retain their velocity covariance and add the Nov 29 A profile scaled to each night's peak, with 0/10/25 km/s additional Gaussian smoothing. Each column uses the same 8,192 residual draws. For the recovery check inject two copies of the A profile with 8 km/s extra smoothing, equal heights, at ± half the indicated separation. Require both locations within 12 km/s and a score above the worst per-width 99th percentile. These are profile-level sensitivity tests conditional on measured strength, not estimates of survey completeness.

| Night | Single profiles scoring at least as high, by smoothing | Recovery 40 / 75 / 110 km/s | Wavelength-only split scatter | Fitted Gaussian widths, km/s |
|---|---|---|---:|---|
| Dec 14 | 0 / 0 / 0 | 99.1 / 100 / 100% | 1.78 | 15.1 / 25.0 |
| Mar 10 | 2562 / 1152 / 144 | 49.3 / 99.9 / 100% | 2.33 | 13.7 / 8.8 |
| Mar 12 | 0 / 0 / 0 | 40.3 / 99.9 / 99.8% | 2.44 | 14.1 / 13.7 |

The widths include smoothing, the template and any scattered-light velocity field. They are unsuitable for estimating rotation. The single-profile simulations cannot model a coherent instrumental echo. The two disjoint wavelength halves independently put their grid peaks at (−16,+62) and (−18,+60) for UVES, (−34,+82) and (−32,+80) for March 12. Dropping the historical band gives trough scores 14.79, 2.02 and 8.04. Both March 12 peaks maximize on the continuum trace. At ±6 pixels the largest absolute residual is 12% of the corresponding central peak. A coincident blend remains possible.

On **March 10** all four reductions give a maximum at +4 km/s. For red/blue ratios 1, 1/2 and 1/4, entries below are weak-trough counts / joint counts also requiring the maximum in 0–8 km/s, per 8,192 draws. Both requirements use the same noise and 8 km/s extra broadening. Unequal widths, motion during an exposure and changes in the light path are unmodeled.

| Model | Equal | Half | Quarter |
|---|---:|---:|---:|
| Poon | 490 / 117 | 6347 / 4152 | 7219 / 4773 |
| Winn, printed | 0 / 0 | 28 / 0 | 3170 / 0 |
| Winn, reconstructed | 1957 / 570 | 7067 / 5488 | 7306 / 5619 |
| Silvia & Agol | 0 / 0 | 127 / 0 | 3774 / 0 |
| Reflected Poon | 0 / 0 | 94 / 0 | 3647 / 1 |

March 12 Keck barycentric corrections range from −27.43 to −27.86 km/s. The Sun is at −14.2° at the first midpoint after a twilight start. The late three exposures give a −31.67 km/s fitted blue component (−30 km/s grid peak), which weakens a twilight explanation without ruling out all terrestrial contamination.

**Lithium.** Use a 6707.8 Å center and ±3.4 Å, a local linear continuum and two σ = 12 km/s absorptions at the independently fitted metal velocities. Both depths are positive in all exposure halves. In each full stack, the improvement over the better single fixed component exceeds that at all 37 nearby overlapping control centers. A freely located, broadened single feature beats the fixed pair in all three full stacks (single minus pair residual sums of squares −0.109, −0.212, −0.374). Blending, continuum and extra freedom matter. No independent lithium confirmation.

### Orbit and scattering stress tests

Each published orbit enters with its own period, closest-approach time (JD − 2450000), eccentricity and argument in degrees. A fixed-mass 3⁴ grid varies each coordinate by zero or ± the tabulated increment (larger side for asymmetric errors). The ranges below are a sensitivity exercise. The parameters covary. No confidence interval or preference for one solution follows from the grid.

| Reference | P, Tp, e, ω | Increments | Dec 14 / Mar 12 separation ranges, km/s |
|---|---|---|---|
| Winn, Fig. 11 sensitivity | 48.381, 2354.44, 0.574, 13 | 0.005, 0.7, 0.017, 2 | 100–125 / 51–89 |
| Silvia & Agol | 48.359, 2352.72, 0.510, 5.1 | 0.0012, 0.13, 0.008, 1.3 | 81–90 / 100–107 |
| Poon | 48.3777, 2354.18, 0.5784, 11.8 | 0.0002, 0.02, 0.0009, 0.06 | 115–116 / 74–75 |

**Winn audit after review.** The printed Table 3 epoch gives a cost of 47.28 on the twelve A rows used here with the extra 1 km/s allowance. A separate check digitizes the right panel of Fig. 11 in arXiv:astro-ph/0602352, p. 14. Convert the black curve's PDF ordinate to 10(y−5851.22)/(7181.99−5851.22) km/s at the twelve error bars. Matching the plotted heights and errors to Table 1 includes 2242.7649 and omits 2947.0845 relative to our bright subset. With their stated errors the plotted points give χ² 12.98, consistent with the published 13. These are different samples and errors. Fitting just the epoch to the traced curve with rounded elements and sin i = 1 gives 2354.49. We show the review's approximate 2354.44 solution (plotted-sample χ² 12.92) rather than presume a unique repair. It agrees with Hamilton et al. (2012) Table 2 in ordering, not absolute scale. Their |A/B| ≈ 2.2 also differs from 1.2.

Poon Table A1 α = 0.1, 0.3, 2, 3 gives 100.3/87.7, 112.3/77.7, 117.3/74.2 and 116.6/75.4 km/s at fixed masses. The primary direct comparison uses Table 2.

Moving only Poon's Tp to 2352.81 fits the two splits (cost 0.009) but raises the 12 historical A residual cost from 3.44 to 14.98. A six-parameter joint fit with period fixed at 48.3777 d gives Tp 2352.58, e 0.555, ω 7.57°, masses 0.644 and 0.749 solar and γ 18.57 km/s. Nominal cost 4.28 over 19 entries minus 6 parameters. A errors include 1 km/s extra, B uses at least 3, eclipse peaks another 3. Correlated systematics, restricted phase coverage and imposed bounds (0.57–0.76, 0.55–0.85 solar) preclude mass errors. Drop either strong night and a mass hits a bound, predicting 118 for March 12 or 94 for December. Including the weak shoulder pushes B to 0.85. Changing A's allowance from 0.5 to 2 changes e from 0.609 to 0.518. Fixing P to the photometric 48.365 d also works (cost 4.79). No new ephemeris adopted.

A star plus its stationary axial reflection gives separation costs 70.1 (A) or 33.4 (B) on Poon's orbit. Reflection of **both** stars need not be axial. For a prograde far-side sector at azimuth θ and distance r, project the stellar velocities with ω + θ, reverse them about γ, then add √(GM/r) sin θ for the moving grains. Near 30° and 5 AU the latter adds 7.7 km/s. It gives (−17.0,+62.3) and (−26.2,+69.9), four-peak cost 1.21. At 1 AU that rises to 14.64. Fitting θ and r after inspection gives 31.6° and 5.21 AU, cost 0.99. These parameters demonstrate degeneracy. This is a direction illuminated at both epochs, not a persistent grain. The distant-scatterer limit ignores finite separation, delays, opacity, polarization, phase function and line strengths. The example does not explain which photons actually escape or why their weighting changes.

The flux budget is a retrospective illustration following [Herbst et al.](https://arxiv.org/abs/1007.4212) and [Agol et al.](https://arxiv.org/abs/astro-ph/0309309). Assume Poon’s B/A = 1.65, albedo 0.6, one scattering, and a Henyey–Greenstein phase function with g = 0.6. At 150° the directional factor relative to isotropic is 0.172. Multiply by 2.65, albedo and intercepted fraction to get light relative to A. A sector covers (40/360) sin(0.05) of the sky. The blue December centroid varies by 64.8 km/s per radian near 30° at 5 AU. Reflecting more light across azimuth can erase the narrow peaks. Multiple scattering and direct leakage are outside this calculation.

### Literature and priority

[Johnson et al. (2004)](https://arxiv.org/abs/astro-ph/0403099) constrained e to 0.68–0.80 under their assumptions. We use Winn's revised dates and errors rather than counting those spectra again.

Checked 2026-12-27, including Nov 27–Dec 27. Used KH 15D / KH15D, V582 Mon / V0582 Mon, Gaia 3326686439745822336, Gaia–ESO 06411034+0928334 and the field at 100.293077°, +9.475951°. arXiv full texts and supplements include the papers in the [prior table](README.md#what-was-known), [Lawler et al. on sodium](https://arxiv.org/abs/1002.0302), [Windemuth & Herbst](https://arxiv.org/abs/1311.1472), [Fang et al. on double oxygen emission](https://arxiv.org/abs/1906.04723) and [Lamitina et al. on photometric evolution](https://arxiv.org/abs/2506.04914). Photospheric absorption must be distinguished from line-emitting gas. Star A disappeared by about 2009, B emerged around late 2011 and the central brightening has returned. Variability includes rotation and accretion as well as occultation.

No matching new velocity solution surfaced in the recent arXiv or Zenodo searches. Checked [Zenodo 7592800](https://doi.org/10.5281/zenodo.7592800), VizieR Gaia and VSX (19410, V 15.4–21.5, 48.37 d), and the indexed SIMBAD history. **Priority unresolved**. Direct VSX returned 403, SIMBAD reference queries failed across mirrors and both broad and recent OpenAlex searches hit the public quota (429). The 2008 paper explicitly considered two reflected spectra. We do not claim first doubling, a first detection of star B or a first orbit. An archival measurement note could support a future observing paper. A phase-resolved double-lined orbit and a radiative-transfer test are still missing.
