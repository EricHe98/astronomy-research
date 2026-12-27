# Journal — planetary embryo collisions

## Frozen protocol (26 December 2026)

The quarry was fresh dust from two planetary embryos colliding around a main-sequence star. Gaia DR4 supplied the optical dip, ZTF checked the timing where it had coverage, and WISE, NEOWISE, and SPHEREx decided whether hot dust appeared in the right order and still glowed after NEOWISE ended in mid-2024. The user required two cuts up front: a main-sequence colour–magnitude selection against R CrB giants, and a flat, dust-free WISE/2MASS baseline against protoplanetary-disk dippers.

## The first sample wasn't good enough

The search began with the first 5,000 variable main-sequence stars the Gaia archive returned, which turned out to be an arbitrary northern slice between declinations +39° and +78°. We finished that scan, but a null from it wouldn't have meant much, because a collision is rare and the slice wasn't defined by anything physical. Gaia's `vari_summary` table turned out to hold exactly the statistics a dipper search needs, so the search became all-sky and server-side instead. Anonymous TAP joins timed out at sixty seconds, which is why the code queries the variability table in source-identifier chunks and joins `gaia_source` locally. About 12,266 variability rows have no `gaia_source` counterpart at all, which we verified by direct identifier lookup.

## Calibration changed the baseline rule

HD 166191 doesn't have a clean baseline, and pretending otherwise would have hidden a real limitation. Its debris disk was bright in 2010, years before the reported brightening. ASASSN-21qj does show the clean pattern, so the report keeps clean and dusty hosts in separate tiers rather than forcing one rule onto both. The injection test used real quiet epoch curves rather than white noise, because Gaia's gaps can hide short dips.

## Historical screening decisions before the final ledger

The following exploratory scores used the earlier selection. See the corrected [ledger](leads.csv) for current figures.

| Star | Signal | Decision |
|---|---|---|
| 2003208072978602240 | W2 +0.85, W1 −0.01 | Bimodal W2 visits, contamination flags, ZTF flat to 0.02 mag over 3,805 points |
| 1827886030511426944 | W2 +0.67, W1 −0.09 | Same bimodal pattern, no AllWISE source, ZTF flat over 1,703 points |
| HD 166191 | W2 +0.47, W1 +0.33, one dip run | Published impact candidate recovered by the search |
| 5076722404106123264 | W2 +0.35, RUWE 20.7 | Saturated bright binary, NEOWISE visits span 1.8 mag |
| 2920462587441265536 | W2 +0.20, dusty colours | Young disk; ZTF shows isolated 1 mag eclipses |
| 2995576720721521280 | W2 +0.13 sustained, W1 +0.09, one 131-day dip | Bright pre-existing disc. The infrared visits bracket the Gaia bins. |
| 5814265286387569920 | Repeated 0.29-mag eclipses | W2 alternates between two levels for a decade while W1 stays flat |

The exploratory log reported 1,330 before the footprint and run-selection revisions. The final all-run ledger has 1,350 stars below 6×10¹⁸ and 206 in the added ranges, **1,556 distinct stars**. The footprint alone therefore does not explain the difference. The earlier membership was not archived, so the other 20 cannot be attributed individually. Gaia can revisit an eclipsing binary at similar phases. Requiring every transit in a faint bin to be dim guards against single outliers but cannot exclude that alias.

**SPHEREx.** The retained 125 measurements of TYC 5360-1167-1 use one point source plus sky and include a neighbour, so they cannot identify 2019 ejecta. The unused benchmark extracts were retired.

## Initial checks and limits

SIMBAD's TAP service didn't answer after repeated retries, so priority checking rests on the benchmark literature and the catalogue flags rather than a full name search. That matters less here than it would for a claimed discovery, because no candidate survived. ZTF has no useful series for the southern or saturated leads. The exact main-sequence denominator also stayed out of reach, with most archive chunks timing out, so the report doesn't convert this null into a collision rate.

## Independent review, and what it changed

The reviewer found two serious problems, and both were real. First, the source-identifier chunks stopped at 6×10¹⁸ while Gaia identifiers run to about 6.92×10¹⁸, so roughly 13% of the sky had never been queried. Querying the missing chunks added 1,663 main-sequence dippers and 743 epoch curves. Second, the original infrared statistic let its baseline overlap the event window, and a threshold chosen around it had quietly buried Gaia 2995576720721521280, whose two infrared visits bracket the long Gaia run.

The rebuilt test keeps every qualifying dip run, ends each baseline two years before its dip, and reports the 596 stars with inadequate comparison coverage instead of scoring them badly. HD 166191 still leads by a wide margin, the saturated binary and a crowded field follow, and the dusty lead ranks fourth. The injections also went through an approximation of the catalogue preselection this time, which cut the advertised sensitivity substantially for short dips.

Known binaries and young objects can leave the sample upstream. The survey WISE match omits proper motion. Neither the clean tier nor the dusty tier gives an occurrence rate.

## Follow-up freeze · Gaia 2995576720721521280 · 26 December 2026

**Before additional archive data.** Leave the original search and its negative result in place. The question is whether a second telescope sees a real dimming and a localized, temporary dust brightening, and whether a normal young or variable disc can be excluded. Selection and the following re-ranking are retrospective. The 2019 Gaia and NEOWISE visit summaries and later SPHEREx fit were already inspected. Never treat them as a holdout.

Use the two NEOWISE visits nearest each qualifying Gaia run midpoint within 183 d. Compare each to a distinct earlier visit one year before (±45 d, references before the first event visit and Gaia run, comparisons separated by >90 d). Rank by the smallest signed brightening among both bands and both visits, best qualifying run per star. Preserve the original scoring subset and separately flag shorter baselines. The known example HD 166191 ranks first and this object second among 951. Check all possible off-event dates, same-field stars, saturation and movement, with real visit scatter. A rank after selection is no false-alarm probability. No NEOWISE visit samples the interval between the five faint Gaia visits.

**Gates.** Fix the optical interval at first to last faint Gaia visit (days 3377.773–3509.265 from JD 2455197.5). Check an independent optical archive for in-event dimming versus adjacent seasons in the same band and camera. Require ≥3 distinct nights inside and ≥10 outside, median loss ≥0.08 mag and >3 times empirical seasonal/control noise. Test recurrence and report gaps, colour changes and the sensitivity to 131-day, 0.15-mag dips. Seek spectroscopy, astrometry and stellar or association history. Examine WISE image differences, same-season comparisons in W1 and W2 and local controls. Require positive residuals on both sides, positional consistency within 2 arcsec, support above three times the empirical comparison scatter and no comparably plausible neighbour. Use Gaia positions and propagated motions where possible. If coverage fails, state what remains unresolved. Compare excess colours, stellar plus thermal dust models, extinction, blends and persistent disc variability. A two-band temperature is conditional. A gap spanning the entire dim state blocks a measured infrared lag.

**Disposition.** Only promote a lead for a physical observation supported independently. Do not claim a planetary impact from timing alone. Require independent evidence against youth/accretion and ordinary disc structure and a resolved literature history before any novel collision claim. No further blind hunt, new list or external contact in this follow-up.

## Retrospective follow-up outcome · 26 December 2026

**Decision — retain the negative result.** The optical check passed. The infrared localization passed, but the amplitude decision changed with the interpolation stencil. The frozen rule specified a three-scatter threshold. Both the choice of comparison seasons and the maximum of the two scatter estimates were post-freeze decisions. Both the transient and its infrared rise have earlier reports. This section records implementation choices and checks made after the freeze in `e4ae0fb`. No new catalogue search was triggered.

### Identity and priority

At J2017.5 Gaia DR4 puts the star at (88.66659636°, −14.78441818°). TYC 5360-1167-1, TIC 317603510, 2MASS J05543998−1447038 and AllWISE J055439.99−144703.7 match. The northwest source is Gaia 2995576725018017280, G = 14.95, parallax 0.005 ± 0.017 mas. It cannot remove 12% of the visible light even if it vanishes. The target’s motion of roughly 2.3 mas/yr shifts it <0.02″ across these WISE epochs. We use fixed DR4 positions at this precision.

On 26 December we searched arXiv, OpenAlex and Zenodo by Gaia, TIC, Tycho and 2MASS identifiers, title and recent dust/impact terms, including the preceding 30 days. The [prior-work table](README.md#what-was-already-known) links the exact records. The Gaia ID occurs in Olafson’s 344-star file and both Kochenin files, including the 2019.152 step. Kim’s versioned archive includes the ASAS-SN series. We checked Peyton’s version 3 (26 December 2026), Figure 2, the timing correction and the [underlying tables](https://github.com/ogienet/peyton-survey/tree/91f9f906c80a1294e5eaf218547c985372fc1523/data_release_1/lightcurves). Peyton credits Planet Hunters TESS volunteers apalsikar and Enceladusmoon (12 and 14 February 2021), retains the December 2020 dip and questions January because comparison stars also sagged. The released TESS series also shows deep dips in sectors 109 and 110. These recent reports are unreviewed. Peyton explicitly withdrew the inference that the infrared rise preceded all the dips.

VizieR position checks included B/vsx/vsx, Tycho-2, TIC, 2MASS and AllWISE. No VSX match within 8″. The direct AAVSO endpoint refused access and SIMBAD at CDS and Harvard repeatedly failed. Kim reports a SIMBAD stellar entry and identifies the neighbour as a carbon star. Our independent SIMBAD check and exhaustive priority remain unresolved. ZTF returned no usable series. No counterpart in the queried VizieR LAMOST, APOGEE, GALAH or RAVE tables provided a decisive spectrum. Gaia mean spectrum requests failed. These are gaps in coverage.

### Survey and timing

The archived visit medians and runs stay fixed. The correct conversion from JD 2455197.5 is MJD 55197.0. The previous +0.5 d shifts all absolute dip starts. Fixing it changes the second W2 gains for 5877550083391448704 (+0.009 to −0.002 mag) and 5617756616890511360 (+0.004 to +0.0015 mag). Membership, clean flags and the lead’s rank are unchanged. `leads.csv` uses only the measured visits and catalogue fields in `ir.json.gz`. The superseded scores are available at commit 4f35910. We neglect sub-day scale and light-travel differences between Gaia barycentric TCB, ASAS-SN BJD, ASAS HJD and WISE MJD for this seasonal test.

The lead ranks 4/960 on the non-overlapping original statistic. The two comparison visits at 58539.804 and 58749.086 fall 35 days before and 43 days after the main Gaia window. Versus 58173.194 and 58382.222 the blended W1/W2 changes were +0.069/+0.098 and +0.074/+0.117 mag. Among 13 other distinct season pairs with no event visit in either comparison, the best weakest gain was +0.013 mag. These overlap and share a star. No trial probability follows.

Using ±30, 45 or 60 days for the reference and either time origin leaves the retrospective ranks at 2/951 and 3/1,352. The larger sample adds 401 short-baseline cases. Gaia 6171751082460763392 has a score of 0.095 mag and AllWISE W1 = 4.95, in the saturation regime. Keep it in the count. Of 551 stars missing the baseline, 543 have catalogue W1 and W2 but still lack the requisite time series. The other unscored stars comprise 42 with no visit list and three with insufficient event coverage. The 300 quiet curves came from the earlier unclipped cache, outside the final selection. The injection table tests a proxy for optical preselection on quiet curves, without the upstream variability classifier, the infrared requirement or a model for inclination.

### Independent visible light

We used Sky Patrol V3 release 85548276addd484b, object 44599706, from Kim’s deposit (Shappee et al., in preparation, Shappee et al. 2014 and Kochanek et al. 2017). Of 7,278 rows across both bands we used detected, quality-zero g measurements with 0 < magnitude error < 0.05. Collapse each camera on integer BJD−2400000.5 days, subtract its median over MJD-equivalent 57936–58300 and 59032–59397 with at least ten baseline nights, then take the median across cameras each night. We chose the 2017–18 and 2020–21 reference seasons after freezing the event interval, to bracket the broader 2018–20 activity. Here a “night” is a BJD bin, not a local sunset-to-sunrise interval. During the frozen interval bF/bj/bn/br gave 14/7/5/1 camera-nights and losses of 0.104/0.143/0.201/0.352 mag. Dates differ across cameras. The last rests on one night. The combined 24 nights give 0.134 mag. Use the larger RMS of reference nights and medians of eight same-calendar control windows, 0.0182 mag. Including flagged rows raises the floor to 0.0235 mag and leaves a 0.124-mag signal.

A rectangular +0.15 mag, 131-day fade added after calibration passes on 2,969/2,979 possible integer-day starts outside the primary window. Ten have fewer than three nights. Sixteen overlapping starts pass even without injection. This measures sensitivity to sustained dimming with the observed cadence, not to individual clouds or to any event lost upstream. Isolated extremes on 22–23 February and 8 March are disclosed in the figure. One camera or instrumental losses can mimic a brief deep dip. They do not enter the frozen interval.

The five faint Gaia bins in the original selection span only four groups separated by more than a day. One group straddles the fixed two-day boundary. Two additional isolated transits on 6 September and 6 October bring the count to 12. The plot shows the observed pre-event G scatter of 0.005 mag. The 11 colour differences have 0.0024 mag scatter versus 0.0041 in the comparison data. The colour result is consistent with partial opaque coverage or large grains. It does not identify the obscuring structure.

ASAS-3 055440−1447.1, aperture 2, grades A/B, error <0.1 mag, fields with ≥10 points, field median removed, gives 567 nights. Nine in 2001 and nine in 2005 exceed 0.20 mag loss. Consecutive or clustered lows carry more weight than the isolated points in other years. ASAS-SN sees renewed losses on 16–18 December 2026. This history rules out a unique first appearance of obscuring dust in 2019. It does not exclude a new impact in a system already making dust.

### Where the infrared light came from

IRSA returned 326 NEOWISE rows within 6″. Retain quality >0, two A grades, no contamination, moon or saturation flags. Fetch both Level 1b intensity images for 298 scan/frame pairs across 21 visits. The ten comparison stars have catalogue W1 > 8, W2 < 12.25, one component, clean flags and no companion within 16″ less than three magnitudes fainter in W2. Use WCS cutouts, local sky at 6–9 native pixels, 3.8-pixel reference apertures, the header calibration and the field’s median flux ratio and positional shift. Require target and four reference positions clear of the edge, three finite reference fluxes, a scale between 0.6 and 1.3 and a shift ≤0.65 pixel. Reject contaminated reference cores. Interpolate onto a common 1.375″ grid with bilinear weights for both the image and mask, rejecting any positive contribution from invalid pixels. Median stacks use 503/596 images, with 419 valid centre samples. The 42 stacks have at least six centre samples each.

Form an empirical point-source profile for each visit from the median of control images divided by catalogue flux, using ≥4 centre samples per control. Fit the target, displaced neighbour and constant sky inside 11.69″. To localize changes, remove the response change expected for the earlier two-source scene and fit a freely shifted point source plus sky from both initial positions. The residual ratios are descriptive. The same images enter the positions and amplitudes. The earlier cubic spline used a bilinear mask. A zero-filled bad pixel could leak into an accepted sample. Its September W1 ratio of 2.35 at `4f35910` is superseded.

**Post-freeze scatter choice and interpolation sensitivity.** Hold each comparison star out of the profile in turn. For bilinear stacks the year-on-year RMS is 1.49% in W1 and 1.96% in W2 (190 and 189 pairs). No comparison brightened by as much in its band. References share the frame calibration. Over the 15 target changes per band excluding pairs touching 2019, RMS is 2.07% and 2.67%, including recovery from elevated 2020 light. Taking the larger of the two floors reduces September W1 from 4.20 to 3.02, barely above three. That conservative choice was made after the freeze.

A retrospective local Keys cubic convolution requires all 16 detector pixels, with no global spline prefilter. Only 250 target centre samples remain. The February and September W1/W2 changes are +9.50/+11.68% and +6.03/+8.89%. All four positions lie within 0.94″. With the same maximum rule, off-event target RMS of 2.81/2.99% gives 3.38, 3.91, **2.15 and 2.98**. September W1 still fails in this reduction. Both the mask footprint and the interpolation changed. The same exposures supply both reductions. The amplitude gate is therefore fragile even though the extra light stays near the star.

### Physical limits and strongest objection

The most serious rival is a pre-existing dusty system with intermittent obscuration and variable illumination. It already showed repeated fades, and the archival W3/W4 excess is very large. A young UX Ori–like dipper remains viable even if the infrared rise is real.

We used nominal [WISE Vega zero points](https://wise2.ipac.caltech.edu/docs/release/allsky/expsup/sec4_4h.html) and a J-normalized Planck spectrum as a scale check. No extinction, colour correction or non-simultaneity adjustment was fitted. The bilinear increases are 2.50/2.04 and 1.50/2.09 mJy (W1/W2), with empirical scales of about 0.50/0.56 mJy. Moving bands in opposing directions by one scale gives about 970 K to no finite blackbody solution in February and 590–2,050 K in September. These are sensitivity ranges, not confidence intervals. They overlap. Trapezoidal integration of excess νFν over log wavelength at W1–W4, divided by the integrated J-normalized stellar Planck function, gives 3.7–5.8% for 8,000–6,200 K. Blending, sparse wavelength sampling and missing far-infrared light preclude a precise L_IR/L_★.

Gaia DR3 GSP-Phot gives 7,485 K and log g 4.21, while flagged GSP-Spec gives 6,185 K and 2.79. The DR4 photometric solution favours the hotter interpretation. The FLAME age is model-dependent. Nineteen of 1,205 other precise DR4 parallaxes in the 1° field (1.26–1.76 mas) lie within 0.10 mas and 0.25 mas/yr of this star. Their available velocities vary widely. Proximity alone establishes no association. None of 38 valid RVS epochs was flagged for emission. Weak or intermittent accretion remains possible. Resolved simultaneous infrared photometry plus in-dip and out-of-dip spectroscopy would directly test these alternatives.
