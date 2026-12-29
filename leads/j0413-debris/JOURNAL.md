# J0413+0721 research journal · 24 December 2026 UTC

**Established** infrared excess, already catalogued by [Madurga Favieres et al. (2024)](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/A%2BA/688/A168) and independently seen with SPHEREx. **Probable** warm debris around a metal-polluted DBZ white dwarf. **Probable (single-night)** Ca II emission. **Suggestive** rotating gas ring.

## What was decided when

Could a white dwarf show metal-rich gas, metal absorption and warm solid debris together? [SDSS J1228+1040](https://arxiv.org/abs/astro-ph/0612697) is the classic gas benchmark. [Dennihy et al.](https://arxiv.org/abs/2010.03693) and [Melis et al.](https://arxiv.org/abs/2010.03695) give comparable systems. [Lai et al.](https://arxiv.org/abs/2303.16330) show how infrared spectroscopy can distinguish a disk from a companion.

This is a retrospective account of decisions committed in the local working journal. The public branch stands alone. It is not an externally time-stamped preregistration.

1. Fix the sample, benchmark minimum, injections and line-search cuts before interpreting candidates. The investigator knew the standards. The scorer received flux, wavelength, inverse variance and masks without identities or known strengths. A driver argument error was fixed before revealing calibration results.
2. Run the whole survey after passing the minimum. Inspect the spectra and literature of all 17 triggers. Select J0413 as the fifth and final independent follow-up across the debris searches. Two previous targets were photometric. Of the gas targets J1959+2208 had an unresolved neighbour and [J2307−0002](https://github.com/EricHe98/astronomy-research/pull/22) had repeated independent line emission. J0413 had strong calcium absorption in addition to the candidate emission. Several higher scores were known binaries, previous reports or narrow hydrogen emitters. Other single-night profiles remained ambiguous.
3. Before independent J0413 photometry, require at least two bands above three empirical noise scales with joint support ≥5, repeated epochs or instruments and credible localization. Expect roughly 600–1,800 K if warm material is present. A second optical spectrum could instead test the gas. No suitable DESI DR1 or legacy Sloan spectrum was found. All Sloan line diagnostics here use the selection visit.
4. After seeing UKIDSS and WISE, predict comovement before the unTimely analysis. After that weak check, predict a rising 2–4 µm excess on separate SPHEREx sky passes before extracting it. One setup cutout had already been inspected for format, background and pointing. Older bands suggested excesses near 60, 106 and 146 µJy. The detailed SED, error floors, blend fits and numerical odds were developed retrospectively. The previously published CatWISE flag emerged in the subsequent VizieR search. ZTF was a retrospective challenge to the CV label.

## Blind calibration and full survey

The parent had 34,501 distinct white dwarf catalogue matches to SDSS-V Astra. Require white dwarf probability ≥0.75, hydrogen proxy temperature 10,000–35,000 K, catalogue S/N ≥8 and a unique match. Of 17,074, 43 lacked daily trace coverage and 71 had trace flags. Reserve six standards and 200 comparisons from the 16,960 remaining, stratified in telescope, half-magnitude and S/N order. Use the highest S/N site per star. The hydrogen proxy limits completeness for helium atmospheres.

The 18 common line templates use three velocity shifts and six peak-width combinations. Require red S/N ≥3, support at all three lines, joint score ≥6, every member positive, median member ≥2 and wing score ≥4 outside ±165 km/s. The minimum calibration was recovery of three historical systems and one current system, at least 100 usable comparisons with ≤2% triggering and ≥50% recovery of 30 Å injections at red S/N ≥8.

| Test | Outcome |
|---|---|
| [Historical Sloan](https://arxiv.org/abs/2002.01936) | J0738+1835, J0845+2257, J1043+0855, J1228+1040 and J1617+1620 recovered. One J0738 exposure scored 4.60. Total 7/8. |
| [Current standards](https://arxiv.org/abs/2010.13807) | J0738+1835, J0846+5703 and J1930−5028 passed. J0234−0406, J0529−3401 and J1622+5840 scored 1.17, 2.23 and 1.07. Fifteen had no matched entry. |
| Comparisons | 0/198, exact two-sided 95% upper endpoint 1.85%. Two unusable. The comparison sample can contain real emitters. |
| Synthetic annuli, 8/15/30/60 Å | 28/67/94/99% recovered on 122 brighter spectra versus 1/6/62/95% on 76 noisier ones. Twelve per star per strength with independent disk physics and real sampling. Bright 30 Å recovery 1,382/1,464, star-bootstrap 95% interval 91.5–96.9%. No simulated duty cycle or extra photon noise. |

All 16,754 spectra retrieved, 16,666 usable, 17 triggers. Moving the template by −565, −325, +330 and +575 Å yielded 9/16,730, 0/16,727, 9/16,382 and 14/16,558. Such controls encounter different sky and stellar lines. No formal survey-wide false-alarm probability or population incidence follows. J0413 ranked 13th and J2307−0002 (PR #22) 6th among the same 17 triggers. J0413 scored 7.83 with a 7.87 wing score. Eight other survey objects on that plate had scores ≤2.07. All triggers, standards and controls are recoverable from the scripts. The compact record includes all 17 triggers.

## Adversarial checks

**Gas or artifact?** The two same-night integrations each show all three features. The fixed ±450 km/s profile with 155 km/s width scores 7.60 in the coadd and 5.12 and 5.94 separately. Vetoing every union-mask pixel gives 7.42 in the coadd. A linear continuum lowers the score to 5.50. Sky controls range from −2.02 to +1.79. Fibre 102, selected as an active-galaxy candidate, scores 15.11 with that same profile. A high score alone would not establish calcium. The integrated excess of 20.62 ± 6.58 Å is only 3.13 times its combined uncertainty. The fixed score tests a particular shape against zero excess. Its smaller continuum variance assumes the star alone, and the score omits the spread across continuum choices. Neither quantity is a survey-wide significance.

The ring model projects circular orbits with surface emissivity proportional to radius⁻³. Compare a single line, two independent narrow peaks, three symmetric components, hydrogen Paschen emission and a flat spectrum. Include a fourth window for isolated Paschen 14 with a nuisance absorption or emission width of 0 ± 2 Å. Integrate over shape, line ratios and a half-normal 12 Å strength prior. The three-component model is a proxy for splitting, not a magnetic atmosphere calculation.

The main ring and hydrogen log likelihoods averaged over priors are 11.44 and 2.70 relative to no lines. Without the Pa14 window (`pa=None`) they are 12.87 and 11.72. The smaller gap of 1.15 shows how much this comparison relies on isolated hydrogen. Refitting the continuum also changes the baseline. No second telescope has repeated the gas measurement.

**Whose infrared light?** A Legacy Surveys source 8.6″ away contributes only about 6 µJy in W1. A much brighter star at 25″ is fit simultaneously. At the 2005 K epoch use 73 Gaia reference stars and the residuals of 39 separate faint stars. In unTimely, register each epoch on field stars, fit independent offsets by band and scan direction and take the larger variance modes from annual deletions and 30 held-out comparisons. W1 tracks 1.56 ± 0.56 times Gaia's motion, W2 only 0.58 ± 0.79. The paired fit gives 1.11 ± 0.47. W2 alone cannot reject a static contaminant.

For the independent position comparison, fit a stationary source of arbitrary position contributing 67% of K and 87% of the longer-wave light. Use the Gaia displacement at the actual K epoch and 2026.0913 for SPHEREx, averaging the 186 red image times with signed forced flux as weight. Add 0.06″ and 0.12″ per axis respectively, beyond control or centroid errors and the SPHEREx pass jackknife. χ² is 2.43 for shared motion and 14.32 for the best stationary blend. At 0.15″ and 0.30″ it becomes 0.60 and 5.88. The likelihood ratio gives the blend its preferred position without a spatial prior. The weights are illustrative. Differential colour shifts and multiple contaminants are unmodelled.

**Image extraction.** Propagate Gaia positions, fit delivered effective point-spread functions and a tilted background on native pixels. Require passing quality, positive finite variance, flags clear except bits 12 and 21, at least 150 usable pixels and ≥65% of target squared-profile support. Nine core, three mask and one edge exclusions leave 145, 109 and 115 images. At 3.55 µm the passes give 134 ± 17, 157 ± 19 and 141 ± 19 µJy. Dropping neighbours inside 16″ shifts any combined bin by ≤3.7 µJy. Widening the profile by 8% matters more.

No bright star passed the registration cut (`nref = 0`) for 8/60 images at 4.05 µm and 61/61 at 4.64 µm. Those images use raw Level 2 WCS. In the retrospective three-band test omit both channels entirely. All 21 + 21 + 23 = 65 frames at 2.66–3.55 µm are registered. With the original K/W1/W2 template fixed and full band covariance, χ² is 69.85 for the photosphere, 0.44 for the forecast and 0.40 for a fitted scale of 1.023 ± 0.123 (two degrees of freedom). These images also enter the five-band test.

One blank had an almost masked core. Weighting it by the target variance produced a 252 µJy spurious blank mean near 4.05 µm. Recompute each blank with its own inverse variance. Both versions are recorded. Dropping this whole band still leaves the 3.55 and 4.64 µm excesses.

**Interacting binary?** ZTF DR24 yielded 1,002 measurements, 910 free of catalogue flags. No half-magnitude brightening even before cuts. With two detections required, 20,000 random starts per duration recover 11%, 29%, 50% and 64% of one-magnitude events lasting 1, 3, 10 and 30 days. This tests actual detection times, so bright events during gaps could be missed. The recurrence example assumes Poisson arrivals and ten-day flat tops. The joint g/r sinusoid scan over 10 minutes to one day searched 1,580,006 grid frequencies. Its best 0.012 mag semi-amplitude at 134.72 cycles/day was exceeded in 12/199 whole-night sign flips. That is weak evidence after searching. Neither this test nor Hα absorption excludes weak or infrequent transfer.

## Priority and next observations

SIMBAD searches by Gaia ID and 5.4″ cones covered all triggers. J0413 had five indexed references. Checks used the coordinate, short and full WD names, both final digits, Gaia and SDSS identifiers, VizieR and recent literature including [Swan et al.](https://arxiv.org/abs/2609.04314). The VizieR infrared entry is a concrete example of why SIMBAD alone is insufficient. The combination appears worth specialist review even if spectroscopy is already pending elsewhere.

A plausible scientific venue would be a short observational study in MNRAS after independent spectroscopy, mixed-atmosphere abundance modelling, and infrared localization or spectroscopy. No submission or outreach is planned.

## Flagship review · checks fixed after 51cdad3

The Sloan and infrared signals above are known. All new work is retrospective. No tuning on a new target or changes to the survey selection. The first priority is a second spectrum. Search by position and motion for public observations, including Gaia DR4, other survey spectra and targeted archives. Use a new optical epoch to test all three calcium wavelengths if available. Report missing coverage separately. Ultraviolet photometry can break part of the star temperature versus extinction degeneracy. A coincident source in sharper infrared images would challenge the background explanation. Distinguish a repeat observation from a reprocessing.

- A disk should stay near the moving star. Test a fixed red interloper with independently registered epochs. Compare any useful new position against both the moving star and a stationary contaminant with wavelength-dependent dilution. Check residuals on stars outside the registration set and across passes. Treat overlapping reductions as one experiment.
- A normal magnetic interpretation needs the splitting of the emission lines to agree with the behaviour of other lines. Test that constraint and common night-sky errors, individual line leverage, continuum placement and independent spectral resolution. An orbiting model should be compared to line and continuum alternatives with comparable flexibility. Check whether the inferred emitting areas can fit the same physical geometry.
- Look for accretion outbursts, periodicity or changing dust emission in data not used for selection. Model the actual observing window and use comparison stars or epoch groups to estimate the noise. A null result cannot establish a non-interacting system. Downgrade any claim that depends on a specific reduction, temperature, prior or choice of counterpart.
- Recheck priority by identifiers and positions. Preserve the old numerical results for comparison. Record negative tests and re-run from public inputs where practical. Retain the 20-file cap, one figure and this journal.

## What survived the flagship review

All checks here are **retrospective**. The search, denominator and all 17 triggers are unchanged. For the cleanup after `c4c0413` we recalculated errors, profiles, positions and comparisons throughout [evidence.json](evidence.json). The earlier commit preserves the superseded values. The `retrospective` section includes the later physical tests. The live Gaia TAP retry returned HTTP 503. We checked the cached exact-ID rows (DR3 and DR4) with parallaxes 4.754 ± 0.178 and 4.703 ± 0.113 mas, RUWE 1.007 and 1.005, multiple peaks 1% and 0%, and variability flags `NOT_AVAILABLE` and `NON_VARIABLE`.

### Is the split calcium line real?

The weakest part of the case is the red peak of the middle line. In fibre 234, red-camera sample 2439 (zero based) records 140 and 562 sky-subtracted counts in the two extractions. In exposure 375521 it is the first clean sample after a stretch with [nearby bad pixels and partial or full rejections](https://www.sdss.org/dr19/data_access/bitmasks). The next pixel is also high. This is visible in the individual **spFrame extractions** before coaddition. Raw two-dimensional frames were unavailable at the checked DR20 mirror. A cosmic ray is possible. The adjacent fibre switched from a position without an SDSS ID to another star between configurations 16922 and 16923. Its changed count level is not a repeat detection. J0413 kept its own fibre and source ID.

**8554.60 Å in panel B.** At +356.6 km/s relative to Ca II 8544, the coadd pixel stands 5.68 null standard deviations high. Sky subtraction near the OH (6–2) band is another concern. The two 900 s spectra show 1.33 and 3.03 times the local continuum. We cannot assign a cause. Excluding just this pixel lowers the +240 to +360 km/s stacked bin from 1.417 ± 0.082 to 1.254 ± 0.097 (six to five samples). The estimates share five samples. With the isolated Pa14 window reserved the coadd score falls from 6.96 to 6.53, the surviving members score 3.93, 5.55 and 3.86, and 19.07 ± 4.09 Å remains. The separate dropped scores are 4.83 and 4.47.

The table uses the main three-window continuum instead. Areas below use the corrected signal-dependent covariance. Scores retain the no-emission covariance.

| Exclusion from the daily spectrum | Area remaining (Å, statistical error) | Coadd score | First / second exposure scores |
|---|---|---|---|
| None | 20.62 ± 3.78 | 7.60 | 5.12 / 5.94 |
| One pixel at 8554.6 Å | 19.06 ± 3.71 | 7.13 | 5.01 / 5.17 |
| That pixel and its two neighbours | 17.58 ± 3.59 | 6.79 | 4.87 / 4.91 |
| 8543–8557.6 Å including the gap | 17.58 ± 3.41 | 6.82 | 4.85 / 4.91 |

The last three areas exclude the missing wavelength span. Filling the widest interval only from the first exposure, rescaled to the local continuum, gives 20.57 ± 6.61 Å including continuum sensitivity. With the interval excluded, the coadd scores of individual members are 4.13, 5.36 and 4.01, in increasing wavelength order. Separately, removing each **whole** line leaves 7.37, 5.32 and 7.03 on the other two. These are fixed filter contrasts divided by propagated noise, after selection.

**Smooth photosphere null.** Sending nine emission-free 12–14 kK DB/DBA models through both mask choices gives |EW| < 0.010 Å and |z| < 0.002. Only seven model samples lie between 8400 and 8770 Å. This excludes a large spurious bump from smooth model curvature under these masks. It leaves unresolved lines, sky residuals and detector faults open.

The high-scoring field control is informative. The strongest peak of fibre 102 above 4000 Å is at 8596.1 Å, between the calcium lines. Identifying it with Hα at redshift 0.30946 predicts Hβ and the two [O III] lines at 6367.5, 6495.3 and 6558.1 Å. Peaks occur at 6369.4, 6495.3 and 6558.4 Å. A broad unrelated feature can fool this filter.

### Could a magnetic white dwarf mimic orbiting gas?

Yes. A [partial Paschen–Back](https://arxiv.org/abs/2311.07937) calculation allows the individual calcium components to shift and change strength differently. The emission favours a magnetic field of 0.309 million gauss (central 68% 0.286–0.334) **if this model is true**. It also needs a nearly line-of-sight field and considerable extra broadening. Those are predictions for spectroscopy, not a field detection.

| Predictive comparison within the selected windows | Ring | Symmetric split | Magnetic calcium | Hydrogen | Ring weight, 1/7 vs 1% prior |
|---|---|---|---|---|---|
| Full coadd | 11.44 | 10.17 | 10.09 | 2.70 | 63% / 9% |
| Omit 8543–8557.6 Å | 10.37 | 7.68 | 6.31 | 2.68 | 92% / 41% |

Numbers are natural logs of the prior-averaged likelihood relative to no emission. Compare models **within** each row. Weights include single and paired lines and the zero model. The first choice gives all seven families equal prior mass. The second assigns 1% to the ring and divides the rest equally. The seven-way comparison retains the earlier three-component proxy to show how much the result depends on the model set. The alternatives overlap. Do not read a larger weight after removing data as independent evidence.

Hα initially seemed to support the same field strength. At 32 tesla the fit improves by 8.8 in χ² against one Gaussian, with field angle free. Adding a broad wing to both fits reduces the improvement to 2.3. The two exposures separately give +1.8 and −4.1 with that wing. Hβ and calcium K favour zero field in this comparison. Enforcing a common nearly longitudinal field (cosine 0.95) at 32 T increases the K-line χ² by about 48 without wings and 5 with them. The best magnetic emission and absorption geometries disagree. Real stars can have different fields where gas emits and where light is absorbed. These simple line shapes omit atmospheric transfer, pressure shifts and a field distribution. Only spectropolarimetry and higher resolution can settle the issue.

### Is there a second spectrum?

No comparable second triplet observation was located. Gaia DR4 provided 59 earlier low-resolution spectra, 46 usable red windows in 27 groups. After subtraction of the median of 24 matched controls, the local contrast is about −8 Å on an approximate equivalent-width scale. The formal error is 15 Å. The empirical uncertainty is 40 Å, dominated by comparison 3280132563372462720 (−168 ± 165 Å). Removing it would reduce the field scatter from 39 to 19 Å. Even then a 21 Å signal would be marginal. A linear continuum changes the raw contrast from −9 to +37 Å. Neither persistence nor disappearance follows.

A local score above three times the larger of formal and group errors recovered 4/21 known systems (J0611−6931, J0846+5703, J1228+1040 and J2133+2428) and 0/24 controls. The known sources differ in brightness and the gas can change. These benchmarks test feasibility, not survey completeness. No useful Gaia radial-velocity spectrum was returned.

The renewed position search found only guide-catalogue rows at ESO, imaging products in the CADC footprint and no spectra in nine Keck instrument cones. MAST returned no targeted HST, JWST or GALEX observation in the small cone. A Gemini query failed, so that archive remains unchecked. Images in a footprint do not guarantee useful flux measurements. A new search by Gaia number, both WD names and coordinates did not establish priority. Unindexed work may exist.

### Does the glow follow the star or change with time?

WISE and SPHEREx have similar angular resolution (about 6″). A shared blend remains possible. In east and north arcseconds, the red detector fit gives (−0.044, +0.035) relative to Gaia, with pass 3 at (+0.041, **+0.69**). Without detector 6 the combined position is (−0.042, +0.081) and pass 3 gives (+0.074, +0.75). This removes 60 images. One image in the reddest band comes from detector 5. The last-pass discrepancy survives this check.

Two Gaia stars excluded from the SPHEREx registration have red offsets (+0.046″, +0.220″) and (+0.068″, +0.087″). Both enter the error budget. Fitting five wavelength groups instead of detector means puts J0413 at (−0.017″, +0.046″) relative to the moving star. With the absolute WISE positions added, shared motion gives χ² 2.79 versus 13.41 for a fixed blend. With larger floors the comparison is 0.71 versus 6.11. Allowing stronger dilution as well gives 0.71 vs 4.45. Two held-out stars are a weak basis for estimating systematic errors. Multiple unrelated contaminants or a bound cool companion could move the fitted centre differently.

In the 16 unTimely epochs, W1 brightens by 0.0131 ± 0.0077 mag/year. Two of 30 comparison stars have at least as large an absolute slope. The W2 slope is −0.005 ± 0.016 mag/year including the last faint observation. The original motion fit had excluded it for low signal. A separate extraction at fixed sky positions from 582 NEOWISE cutouts retains 281 per band. The final seven passes (2021–24) relative to the first fourteen (2014–20) give **+6.5 ± 6.1%** in W1 and **+18.5 ± 14.6%** in W2, in units of the typical flux. One of ten local controls changes at least as much in each band. Only the late passes add new epochs relative to unTimely. Neither change is compelling.

The single-temperature joint fit to the eight longer-wave measurements gives 1,078 K and an equivalent radius of 0.41 solar radii for the helium solution. The older bands alone give 1,136 K and 0.36. Panel F shows why inclination and heating cannot be separated. The 30° example only just puts the dusty inner edge within the gas, while the best nearly face-on dust fit would project the gas inside the star at zero tilt. Gas and dust need not overlap or share a plane. A warped or vertically extended distribution could evade the flat-disk test.

For the original 14,000 K, 0.54 solar mass fit, the median gas speeds require 15.85° to clear the star and 27.28° to reach the dust inner radius at 30°. Using the separate speed percentiles gives 14.2–17.2° and 22.2–32.6°. The updated eight-band example gives 16.07° and 27.69°. These are geometric thresholds at fixed stellar parameters.

**Could it be a T dwarf?** In 30 registered images, the 3.30 µm excess falls 14.6 ± 25.3 µJy below a line between 3.11 and 3.54 µm. A scaled 1,100 K equilibrium atmosphere predicts 63.4 µJy depression (χ² 4.53) and the scaled warm continuum −1.1 µJy (χ² 0.38), each with two degrees of freedom. One atmosphere and approximate response curves give no clean methane constraint. The older photometry also prefers warm dust, but after integrating subtype scatter with a 1% dust prior the dust weight falls from 99.9% to 44% when the error floor doubles. This sensitivity precludes interpreting it as the probability of a disk.

### Same-exposure colour challenge (retrospective)

The assembled spectrum spans weeks. Of 67 successful D1 and 66 D4 extractions, 64 match on exposure identifier and recorded MJD, all registered in both bands. No cut uses measured flux. The four older-data stellar predictions give a flux-density ratio of 0.184–0.202 at the 2.66 and 0.93 µm anchors. Test an intentionally generous constant ratio of 0.40 over the paired wavelengths (0.75–1.11 and 2.45–3.82 µm). A star with that colour and an arbitrary brightness history has zero expected Fν(D4) − 0.40 Fν(D1). Average signed differences with inverse propagated variance using separate detector uncertainties, avoiding division by noisy blue flux.

The means are 72.3, 79.1 and 70.8 µJy (31, 15 and 18 pairs), or 73.54 µJy overall with 4.32 µJy formal error. Keeping the same weights but shifting D4 down 20% and D1 up 20% gives 39.6, 39.5 and 37.5 µJy. This is a sensitivity envelope, not a measured calibration uncertainty. It reuses the same images, excludes the unregistered long-wave channels and cannot distinguish unresolved neighbours or a cooler star. Use the ten-band fit for physical parameters and its empirical error budget.

### Can a quiet interacting binary survive?

Yes. The 59 Gaia visits contribute 500 unflagged CCD readings. The brightest catalogue visit (G 18.152) contains a flagged last reading at 17.378. Its median is 18.254. Unflagged visit means have 0.0107 mag scatter. Fitting the ZTF trial at 134.7193286 cycles/day gives only 0.00174 mag semi-amplitude, exceeded in 8,637 of 16,384 grouped sign flips. All injected 0.01177 mag sinusoids at that frequency exceeded the 95% threshold (0.00363 mag). This challenges a stable modulation in both bands at exactly that frequency. A different colour response, an alias or evolving variability can escape it. The injections test sensitivity on these same data.

[eROSITA’s first survey](https://www.aanda.org/articles/aa/pdf/2024/02/aa46773-23.pdf) in March 2020 recorded 0 soft and 1 hard count against backgrounds 0.51 and 0.37. The 95% rate limits are 0.0316 and 0.0622 counts/s. Under the catalogue spectrum these correspond to apparent luminosities of 1.59 × 10²⁹ and 2.94 × 10³⁰ erg/s at 213 pc. Absorption, spectrum and accretion state are uncertain. The observation lasted only 126 and 95 effective seconds per band and preceded Sloan by four years. A low-state or intermittently accreting binary survives. There is no model-independent mass-transfer limit.
