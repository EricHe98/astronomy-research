# Probable colour effect in close pairs of stars · The two eclipses look more alike in infrared light

## Maintainer’s brief

**Follow-up · [Gaia's blue and red comparison was inconclusive](GAIA.md).** The new test used the same 91 Kepler systems and a separate telescope. It measured both colours seconds apart. The predicted contrast did not clear the test. This limits what we can infer about temperatures and a steady progression with wavelength. The infrared measurements below are unchanged.

Imagine two stars circling each other every eleven hours. You see a dip in their combined light when one blocks the other. Half an orbit later they swap places. In one pair, visible light dropped by **29% and 22%**. Seen in infrared light, the drops were **25% and 24%**. The orbit is the same. What changed is how different the two faces look.

**The group result is probable.** Kepler had already picked out 20 pairs with particularly unequal eclipses in our selected sample. Fourteen gave reliable coverage in two other surveys. The gap narrowed in **all 14**. The six missing cases remain unknown. The change was much smaller in the 21 comparison pairs whose eclipses already looked alike. Five of the 14 expanded individual uncertainty ranges include no change.

![Two overlapping stars show why one eclipse can hide more light.](geometry.png)

**Why anyone would use this.** Earlier fits put every one of those 20 pairs almost exactly at the coldest temperature ratio the model allowed. The original researchers warned about the limit and left their geometry unresolved. A modeller now has another test. Can the same pair of model stars reproduce the two dips in several colours? The [object table](physical.csv) identifies systems where a good fit to visible light alone could be misleading.

![The two eclipses in a typical and a difficult system, and the changes for all 58 pairs.](eclipses.png)

Read downwards for a deeper dip. The dashed blue curve also shows the prediction if the shape stayed the same in infrared light after rescaling both dips together. In the left plot, the orange dips end at almost the same height. On the right the evidence for a change is weak. In the bottom panel, points to the right of the dashed line indicate a decrease in the signed difference. The diamonds summarize **paired changes**, so subtracting two separate group medians need not give the same answer.

**The main caution is physical interpretation.** A simple model with two uniform faces could match the red and infrared measurements by giving the stars different temperatures. When asked to predict a bluer measurement, it made the eclipses too different in 13 of 14 systems. Starspots, uneven heating and different brightness near a star’s edge can all affect these dips. The colour change is more convincing than any temperature estimate.

**The next concern is the sample.** The infrared telescope blurs nearby stars together and does not record every exposure as a detection. The effect survives a cleaner set of eleven pairs, matching by eclipse depth and using overlapping observing years. The [missing-frame test](#could-the-deeper-dip-disappear-from-the-catalogue) asks how much lost detections could matter. The evidence applies to the systems we could test.

**What an expert would ask for next.** Observe both eclipses in several colours during the same orbits and obtain spectra that separate the two stars’ velocities. Start with KIC 5022908, the example on the left, and KIC 5878081, where the blue prediction fails most strongly. This could distinguish different surface temperatures from spots or a different geometry. Roman motivated the search. Its present visits failed the sampling test, so **this result comes from ZTF and WISE, with selection by Kepler**.

## Specialist report

### Prior work and new measurements

[Kirk et al. (2016)](https://doi.org/10.3847/0004-6256/151/3/68) and the [Villanova catalogue](https://keplerebs.villanova.edu/about) supply the periods and polynomial depths. [Matijevič et al.](https://arxiv.org/abs/1204.2113) describe light-curve morphology. [Kobulnicky et al. (2022)](https://doi.org/10.3847/1538-4365/ac75bd) fit 783 Kepler systems with physical light-curve models. Their [Tables 3–6](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/ApJS/262/12) supply the classification flags, contact solutions and uncertainties. They explicitly identified boundary accumulation under the near-equal temperature restriction (0.95–1.05). We use their *ambiguous* classification as published. Their best contact models are comparison hypotheses.

Define **A** as the difference of the two fractional losses divided by their sum, retaining the Kepler ordering. Equal dips give zero. A value of 0.20 corresponds to dips in a 1.5 to 1 ratio. The observable of interest is **Δ = A(r) − A(W1)**. A constant extra flux cancels algebraically. This is a dimensionless change in relative depth. It is not a percentage of the system’s total light.

| Selection from published data | Kepler A, full group | Prior contact fit | Matched / selected | New ZTF r A | New W1 A | Median paired Δ, 95% resampling interval |
|---|---:|---|---:|---:|---:|---:|
| Unequal | 0.213 | All 20 ambiguous, best T₂/T₁ 0.952–0.954 | 14 / 20 | 0.189 | 0.092 | +0.115 [0.081, 0.162] |
| Intermediate | 0.104 | 33 ambiguous, 3 contact | 23 / 36 | 0.086 | 0.032 | +0.050 [0.024, 0.081] |
| Similar | 0.032 | 26 ambiguous, 9 contact | 21 / 35 | 0.028 | 0.014 | +0.014 [−0.010, 0.040] |

The Kepler column covers **all** selected systems. The other columns use matched stars only. The median change across reasonable analysis choices is about **0.11–0.13** in the unequal group. Its excess over the comparison group is about **0.09–0.12**. The wider uncertainty ranges below account for sampling variation as well.

| Worked and limiting examples | Kepler fractional losses D₁ / D₂ | New r losses | New W1 losses | Paired Δ with expanded working range |
|---|---:|---:|---:|---:|
| [5022908](https://keplerebs.villanova.edu/overview/?k=5022908) · near the middle | 0.3026 / 0.2223 | 0.291 / 0.216 | 0.252 / 0.240 | +0.125 [0.034, 0.216] |
| [4947528](https://keplerebs.villanova.edu/overview/?k=4947528) · smallest measured change | 0.1760 / 0.1232 | 0.175 / 0.130 | 0.169 / 0.136 | +0.036 [−0.222, 0.294] |
| [7657914](https://keplerebs.villanova.edu/overview/?k=7657914) · largest measured change | 0.4059 / 0.2088 | 0.375 / 0.189 | 0.323 / 0.246 | +0.195 [0.138, 0.251] |
| [9654476](https://keplerebs.villanova.edu/overview/?k=9654476) · Roman field | 0.3230 / 0.2046 | 0.311 / 0.209 | 0.267 / 0.223 | +0.105 [−0.011, 0.221] |

Villanova gives no uncertainties for individual depths. Kepler observed in its broad optical band in 2009–2013, ZTF DR24 here in 2018–2025, NEOWISE in 2013–2024. Epochs, apertures and estimators differ. [All prior numbers](priors.csv), [new measurements](pairs.csv) and [working ranges](uncertainties.csv) preserve signs and failures. For 5022908, a [different Kepler fit](https://doi.org/10.3847/1538-3881/ac8e66) found T₂/T₁ = 0.918 ± 0.001 formal using a wider allowed range, compared with 0.953 in the restricted contact solution. Both fits used the same Kepler photons.

The [selection record](SELECTION.md) lists searches by name, identifiers, position, methods and recent public work, including field-specific studies. Prior work already establishes colour-dependent stellar brightness and ambiguity in optical fits. The contribution here is an external, measured wavelength test for a defined subset, with a reusable failure list. We found no equivalent published comparison of this subset in those searches. This is an archival analysis of known systems. We claim no new stars or priority for the general effect.

### Methods

1. **Select before measuring.** [The selection](SELECTION.md) was committed as `9158d68` before new time-series photometry. We inspected published depth distributions when designing the groups. From 783 systems we required period 0.20–0.65 d, best fitted contact inclination ≥80° and Kepler magnitude 12.7–15.6. Sequential losses were 191, 452, 5 missing magnitudes and 29 outside the magnitude interval. Of 106 remaining, one failed the secondary-phase window 0.47–0.53 and 14 more had primary depth ≤0.15. All remaining secondaries exceeded 0.05 and periods agreed to 0.0001 d. Split the 91 by absolute Kepler A at ≥0.15 and ≤0.06, leaving the middle group for an ordering check. Selection on a fitted inclination favours some geometries. No occurrence rate follows.
2. **Set the clock in visible light.** Match Gaia DR3 and the [ZTF DR24 public release](https://irsa.ipac.caltech.edu/data/ZTF/docs/releases/dr24/ztf_release_notes_dr24.pdf) within 1.5″. Across the 91 and three extra field stars we retrieved every one of 229,360 released observations for 417 reference objects. The 23,922 flagged points leave 205,438. [Each ID reconciles](released.csv). Convert to linear flux and BJD TDB, refine frequency over ±0.8 cycle of drift and centre the mean displacement of both minima without swapping them. Test yearly phases, phase coverage and fit stability. The [clock rules](RULES.md) and [61 passing population clocks](clocks.csv) were committed with the infrared test in `96f9050` before inspecting WISE fluxes. KIC 2854752 had every ZTF observation flagged. Four more unequal systems failed the optical coverage test, and 11154110 failed W1. WISE cannot fill in the missing optical classifications.
3. **Measure independently.** Use IRSA NEOWISE single exposures from a 5″ cone, nearest detection per frame, Gaia motion corrected to 1.5″, artifact and Moon flags clear, nonsaturated A/B photometry, fitted pixel fraction code starting 00 and best frame quality. Remove singleton seasons. Require ≥100 W1 detections over ≥8 seasons separated by >30 d, observations from ≥3 seasons and ≥6 points within 0.05 cycle of each minimum and quadrature, condition number ≤5 and summed depth >0.10. This leaves 58/91, including 21,057 r and 5,429 W1 points in the 14 unequal pairs. W2 shares the same spacecraft, clock and much of the confusion. Original AllWISE epochs change the date and processing. Neither is a second independent population.
4. **Use one definition across bands.** Fit six harmonics at the optical clock independently to each band, with additive offsets per optical year and object ID or per infrared season. Clip relative inverse-variance weights to 0.25–4 and downweight residuals beyond 2.5 robust standard deviations iteratively. Evaluate flux at phases 0 and 0.5 against the mean at 0.25 and 0.75. At fixed geometry the ratio of the two losses would measure a surface-brightness ratio for uniform disks. For distorted stars our A includes the variation of projected area, reflection and uneven surfaces. The figure divides both losses by their mean in the same filter to show relative shape. It averages seasons in each bin. Fits use unbinned measurements.
5. **Try to break the result.** The paired statistic weights each system equally. The [decision rules](RULES.md) required both lower bounds above zero, a change ≥0.07, positive results in both time halves, enough systems and stability to contamination and estimator changes. The [individual trials](case_tests.csv), [all group checks](challenges.csv) and [leave-one-out results](leave_one_out.csv) include adverse outcomes. Selection predates the new fluxes. The frame census and stellar-atmosphere comparisons below are follow-up diagnoses after the main outcome.

### Why Roman could not decide this test

The [1043 inventory](inventory.json) includes all 785 exposures on 18 detectors in eight bands through 17 December 2026. Of 27 binaries with repeat coverage, Kepler-451 was already studied. Five of the other 26 had a sufficiently short period, deep primary and ≥8 blocks. Two also entered the population. [All 40 combinations](roman_windows.csv) were tested. Even a well measured orbit does not put the telescope at each minimum.

Only KIC 9776718 retained repeated coverage of both minima and both quadratures with our clock allowance in F129, F158 and F184. It has nearly equal eclipses already. We expected changes of 0.011–0.014. Resampling actual optical measurements at those phases gave biases of about 0.000, −0.020 and −0.023 respectively, with year-to-year scatter 0.015, 0.012 and 0.038. Only one J and two H comparison stars within 0.5 mag survived the common footprint and quality cuts. The sampling uncertainty alone met the stopping condition. [No Roman target pixels were opened](JOURNAL.md). Additional visits covering the missed eclipses, particularly for 9654476 and 9717924, would give a much better test.

### Error budget and adversarial checks

**The strongest objection** is that a faint first eclipse could be preferentially lost by WISE, or blurred by a drifting clock. Either would make unequal eclipses look deceptively similar. A small formal error on a fitted curve would not resolve that objection.

| Challenge | Unequal median Δ | Similar median Δ | Difference |
|---|---:|---:|---:|
| Primary, 14 and 21 | 0.115 | 0.014 | 0.101 |
| Cleaner surroundings, RUWE and timing, 11 and 14 | 0.105 | 0.013 | 0.092 |
| Optical dates overlapping WISE | 0.123 | 0.011 | 0.112 |
| Force optical measurements to follow WISE phase coverage | 0.121 | 0.016 | 0.105 |
| Four / eight harmonics | 0.105 / 0.118 | 0.017 / 0.013 | 0.088 / 0.105 |
| Direct windows after block offsets | 0.121 | 0.005 | 0.116 |
| First / second half by WISE date | 0.125 / 0.114 | 0.012 / 0.013 | 0.113 / 0.102 |
| Opposite scan directions | 0.130 / 0.122 | 0.015 / 0.019 | 0.116 / 0.103 |
| Match the sum of optical depths, 14 and 14 | 0.115 | 0.013 | 0.102 |
| Tighter W1 quality, 13 and 19 | 0.125 | 0.012 | 0.112 |
| W2 instead of W1, 14 and 21 | 0.150 | 0.022 | 0.129 |

**Uncertainty calculation.** We repeated the group calculation 12,000 times using entire systems, optical calendar years and infrared seasons. For the time component we resampled the linearized [leave-block-out effects](block_influence.csv) with shared weights for the same observing year or mission half-year. The block offsets and robust fits are recomputed on omission. This approximation can miss nonlinear instability in sparse subsets. We used the larger of the comparison dispersion (1.4826 × median absolute deviation, 0.022) and the 90th percentile absolute thinning error (0.017) as a per-system noise floor. Using actual optical points close to the infrared phases tests uneven sampling. It cannot reproduce a WISE-specific blend.

The primary unequal-group 95% interval is **0.081–0.162**, and the interval for the excess over the similar group is **0.060–0.153**. Expanding each end by the largest median shift across the specified cadence, estimator, quality and split checks gives **0.065–0.177** and **0.045–0.168** respectively. These [working envelopes](budget.json) combine a percentile interval with model sensitivity. They are not calibrated confidence limits. Omitting any one system gives a group difference between 0.091 and 0.111. The predeclared composite screening rule passed. No independence assumption across 14 signs is needed.

**Failures matter.** KIC 4947528 changes sign in direct windows and in one scan direction. Restricting to 73 particularly clean W1 exposures from 190 changes Δ from +0.036 to −0.141. KIC 10350225 ranges from +0.042 to +0.256 across scans and has a poor back-projected clock. KIC 9654476 has substantial yearly optical scatter. The original individual range missed some of this sensitivity, so we retained it and added a wider, post-test range using both scan directions, date halves, overlap and quality cuts. Five of the 14 wider ranges include zero. The earlier AllWISE data have just two usable seasons for many targets. Nine unequal pairs meet the exploratory coverage check, eight show the same sign. In 9654476 the old fit has condition number 54 and A changes from +0.063 to −0.825 with harmonic order. The original WISE data cannot independently confirm every object.

![All systems including weak and reversed cases. Error bars include the enlarged sensitivity allowance.](individual.png)

### Could the deeper dip disappear from the catalogue?

We independently enumerated the [IRSA image footprints](https://irsa.ipac.caltech.edu/ibe/) for every measured pair. The [inventory audit](inventory_audit.csv) accounts for 37,162 W1 footprints, including exposures with no nearby detection. Across the 14 unequal systems, **933 of 981** primary-window frames and **912 of 951** secondary-window frames had a detection (95.1% and 95.9%). The phase windows extend 0.05 cycle on either side. On top-quality frames, 203 of the 212 absences were within approximately 30″ of a footprint edge. Only 9 of 5,465 interior opportunities lacked a detection.

We then deliberately biased the test against a decrease. In all 36 top-quality primary-window frames missing from the final fit we assigned the nearest observed phase’s flux minus two quoted errors, keeping the secondary unchanged. Median Δ was **0.114**. Assigning zero flux even to failed edge measurements and disabling robust downweighting brought it to 0.054, below the screening threshold. That extreme construction shows the sensitivity to assumptions. These artificial completions are [stress tests](completeness.csv), never counted as detections. They cannot recover missing systems or exclude a steady phase-dependent bias in measured flux.

### Physical parameters

| Quantity | Measured or adopted scale | Meaning and uncertainty |
|---|---|---|
| Orbital period | 6.17–15.29 h, median 11.00 h | The 14 measured unequal systems. Catalogue period errors in days are in [the priors](priors.csv). [Refined clocks](clocks.csv) include measured phase scatter. |
| Apparent brightness | Gaia G 12.98–15.50 mag, individual median W1 magnitudes 11.59–13.86 | Range among systems. Passbands and magnitude zero points differ. No bolometric inference. |
| Distance scale | 0.72–2.97 kpc for 13/14, median 1.46 kpc, roughly 4,800 light years | Inverse Gaia DR3 parallax for parallax/error >5 and RUWE <1.4. Errors from 1000 σπ/π² pc with π in mas. No zero-point, extinction or binary-motion correction. |
| 5022908 | 15.29 h, G 14.26, W1 12.97 mag, 2.13 ± 0.06 kpc | Distance uncertainty from the catalogue only. Adopted temperature scale 6,696 K. |
| 7657914 | 11.39 h, 968 ± 12 pc, adopted 6,794 K | Large, repeatable Δ. Its short-period geometry can affect the colour. |
| T₁ proxy | 4,315–7,695 K, median 6,564 K | Published KIC system temperatures adopted as a scale for star 1. A ±500 K shift is a sensitivity test. |
| Conditional temperature difference | Median about 470–740 K across tested spectra and temperature shifts | Two uniform surfaces with a grey overlap factor. This model fails a blue prediction. **No stellar temperature difference is established.** |
| Masses, radii and contact state | Undetermined | Require velocities and a geometric solution. The selected fraction 14/20 measures usable data, not the prevalence of a stellar type. |

The [physical table](physical.csv) records individual IDs, parallaxes, brightnesses, model inputs and the original temperature exercise. For a fixed projected-area ratio, constant with wavelength, the depth ratio R = (1 + A)/(1 − A) is proportional to the ratio of surface intensities. Thus log R(r) − log R(W1) cancels the common area term. We solved for T₂ at fixed T₁. A monochromatic blackbody calculation gives a median T₁ − T₂ near 611 K (resampled range 393–862 K conditional on that prescription). The implied ratio near 0.91 would sit outside the original contact prior. This is a reason to test a wider model.

**A prediction fails.** We integrated [SVO throughput curves](https://svo2.cab.inta-csic.es/theory/fps/) over blackbodies and the [Castelli–Kurucz model grid](https://ssb.stsci.edu/trds/grid/ck04models/ckp00/) at solar composition and log g of 4.0 and 4.5 in cgs units. We used the photon or energy response in the filter metadata and interpolated in log band flux. The [grid comparison](atmospheres.csv) uses no extrapolated stellar spectra. With the same grey factor, fitted r and W1 fix a predicted g inequality. Each prescription overpredicts g in 13/14 at the catalogue temperature scale. For log g = 4.0, median observed minus predicted A(g) is **−0.048**, versus −0.009 among 20 comparisons. For 5878081 it is −0.117. For 5022908 the atmosphere model gives a conditional ratio 0.910 but misses g by −0.050.

The median discrepancy persists on [common optical nights](blue_check.csv) (−0.045), at airmass <1.5 (−0.049), with smaller zero-point scatter (−0.050) and on overlapping survey dates (−0.057). These tests were devised after seeing the colour result. The g data were already available during optical checks. This is a model diagnostic, not independent discovery of a new blue effect. The calculations neglect passband-dependent limb and gravity darkening, spots, band-specific calibration errors, reddening within a filter and unequal projected brightness structures. A more detailed binary model may resolve the discrepancy. No existing physical solution is ruled out by our simplified calculation.

### Judgement and follow-up

**Probable** describes the narrowing of the eclipses in this selected group. All 14 central changes are positive, the intermediate sample falls between the extremes and the matched controls remain much closer to zero. The result is bounded by selection, shared survey calibration and possible changes in the stars between dates. A coherent bias across instruments would survive star resampling. Resolving individual cases and determining temperatures remain open.

An appropriate scientific venue would be a short archival analysis in *Research Notes of the AAS* or a fuller data and modelling paper in *The Astronomical Journal*. A specialist should first repeat the survey extraction independently, assess colour terms with local standards and fit multiband Roche geometry with spots and spectra. Resolved, contemporaneous measurements showing no colour dependence would overturn this interpretation. This is a public research record for review. No submission or outreach has been made.

**Credit and reproducibility.** The Kepler catalogue team identified the binaries and Kobulnicky and colleagues documented the ambiguity. The measurements use ZTF, NASA WISE/NEOWISE and Gaia, with IRSA, Villanova, CDS/VizieR and MAST archive services. The Roman WFI work here is a coverage check. Automated analysis produced the source matching, calculations, figures and text. [Reproduction commands](REPRODUCE.md) · [Prospective plan](SELECTION.md) · [Chronology](JOURNAL.md) · [Offline check](check.py)
