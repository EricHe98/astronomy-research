# Inconclusive · Does the difference between two eclipses shrink when Gaia looks in red light?

## Maintainer’s brief

**Gaia did not settle it.** We asked whether two stars look more alike in red light than in blue. Gaia took the two readings about **eight seconds apart**, so the stars barely moved between them. We expected the effect to stand out in the pairs whose eclipses looked most different to Kepler. The measurements did not show that ordering. The middle group showed a larger change, and all three groups were consistent with no change once we allowed for measurement problems.

![Two stars take turns hiding each other. The amount of light lost depends on the brightness of the covered area.](geometry.png)

**Why do this after the [infrared result](REPORT.md)?** The earlier telescopes observed at different times, sometimes years apart. A star can grow and lose spots in that time. Gaia lets us compare colours during the same passages across its camera. It tests a shorter stretch of the spectrum. Gaia's red channel stops well short of the infrared wavelengths in the earlier test. A small visible change can coexist with a larger infrared change.

**What we learned.** Imagine two stars with uniform surfaces at different temperatures. Try to pick temperatures that explain the earlier red and infrared measurements. In 11 of the 13 unequal pairs we could compare, that calculation predicted a larger blue-to-red change than Gaia measured. The uncertainty is big enough to prevent us from ruling out agreement. A temperature inferred from the two earlier colours still needs another test.

![Two systems in blue and red and the measured changes in the three Kepler groups.](gaia.png)

The curves line up in depth only if the two eclipses keep the same proportions. The losses are scaled to the average dip in each colour, so the graph compares shapes. A point drawn above the zero line means the star appeared brighter than the reference between eclipses. Each diamond summarizes one group. Its bar shows how much the estimate could move. Zero is inside each bar.

**The biggest concern is a few bad readings.** During one eclipse, the red measurement reached four times the star's usual brightness while the broad camera recorded a dip. Some apparently precise scans can spoil a fit. Removing scans flagged by the archive changes several individual answers. Gaia's separate estimates of light from neighbours missed 28 of 38 unusually bright readings under our screening rule. The comparison group also scatters much more than the quoted flux errors suggest.

**Next comes the physics.** Gaia paired the colours, but it caught different parts of each orbit over five years. Spots, uneven heating and how a star darkens toward its edge can still change the shapes. An expert could use these numbers to challenge a model and to identify troublesome scans. To decide between models, record both complete eclipses in visible and infrared light on the same nights, repeat on different nights and obtain spectra that separate the two stars. KIC 5878081 is a useful first target because the forecast misses in both visible tests.

## Specialist report

### Prior work and measured changes

The Kepler team identified these binaries. [Kirk et al.](https://doi.org/10.3847/0004-6256/151/3/68) supplied the catalogue depths and periods. [Kobulnicky et al.](https://doi.org/10.3847/1538-4365/ac75bd) classified all 20 of the most unequal selected pairs as ambiguous. Their best contact fits accumulated at T₂/T₁ of 0.952–0.954, close to their imposed lower limit of 0.95. [Mowlavi et al.](https://arxiv.org/abs/2211.00929) describe the Gaia eclipse method. [Gaia DR4](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu7var/sec_cu7var_eb/ssec_cu7var_eb_qa.html) already shows colour changes in eclipsing binaries. The question here is whether a particular quantitative forecast works in a previously fixed sample. The [prospective plan](GAIA_SELECTION.md) links the catalogue, coordinate and recent-work searches. The short time since release limits the literature search.

Write the two fractional flux losses as D₁ and D₂. The signed inequality A = (D₁ − D₂)/(D₁ + D₂) keeps the Kepler order. Equal dips give zero. A = 0.20 corresponds to a first dip 1.5 times the second. Here **Δ = A(BP) − A(RP)**, where BP and RP are Gaia's blue and red photometers. A change of 0.05 is five hundredths of this index. It does not mean that the star dimmed by 5%. A positive Δ implies narrowing when both A values are positive, as in all 19 measured unequal pairs. Elsewhere the ordering can change.

| Original group | Kepler A, all selected | Earlier r − W1 change (n) | Predicted BP − RP (same n) | Gaia BP − RP, all passing (n) | Gaia working range | Positive Δ |
|---|---:|---:|---:|---:|---:|---:|
| Unequal · 20 | 0.213 | 0.115 (14) | 0.068 | 0.019 (19) | −0.052 to +0.084 | 12/19 |
| Intermediate · 36 | 0.104 | 0.050 (23) | 0.031 | 0.033 (35) | −0.013 to +0.082 | 29/35 |
| Similar · 35 | 0.032 | 0.014 (21) | 0.008 | 0.007 (32) | −0.037 to +0.057 | 22/32 |

The columns above have different denominators. Use the matched comparison below for the forecast test. Each entry is a median across pairs. The median of differences can differ from the difference of two medians.

| Available in both tests | Predicted Δ | Gaia Δ | Gaia minus prediction | Below prediction |
|---|---:|---:|---:|---:|
| Unequal · 13 | +0.065 | +0.005 | −0.060 | 11/13 |
| Intermediate · 23 | +0.031 | +0.033 | +0.005 | 10/23 |
| Similar · 20 | +0.007 | +0.012 | −0.003 | 12/20 |
| KIC 5022908 | +0.077 | +0.021 | −0.056 | Yes |
| KIC 5878081 | +0.109 | −0.017 | −0.126 | Yes |

![All unequal pairs with their forecast if available. The excluded system is identified below the plot.](gaia_pairs.png)

All six unequal pairs missing from the original comparison supplied Gaia measurements. Their median Δ was +0.027, with individual values from −0.087 to +0.078. They have no r and W1 forecast. The absence of a Gaia effect for an individual pair remains plausible across this group. [Every fit and failure](gaia_colours.csv) · [Working ranges and forecasts](gaia_results.csv) · [Passband grid](gaia_grid.csv)

### Methods

1. **Lock the prediction.** The [selection](GAIA_SELECTION.md) and [forecasts](gaia_predictions.csv) were committed in `c8e5a9d` before inspecting any Gaia transit fluxes. Keep the original 91 selected from 783 Kepler models, including all earlier failures. The primary spectrum uses the solar-composition Castelli–Kurucz grid at log g = 4.0 and the adopted Kepler temperature scale. The earlier ZTF r and NEOWISE W1 fits set a temperature ratio and wavelength-independent area factor. Integrate the two intensities over each [DR4 response](https://www.cosmos.esa.int/web/gaia/dr4-passbands) and apply the same factor. Repeat at log g = 4.5, with Planck spectra and with the prior temperature offsets. No Gaia transit data fitted those predictions.
2. **Match and fetch.** The [DR3 neighbourhood](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_cross_match/ssec_dm_dr3_neighbourhood.html) returned [105 associations](gaia_matches.csv) with one probable counterpart for each target, all within 41 milliarcseconds. Request every [DR4 field-of-view transit](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry.html), including rejected data, by exact identifier. All 8,082 source and transit keys are unique. Of those, 634 failed the joint validity test, 11 more lacked complete colour windows and one more failed precision. No additional rejection arose from unreadable metadata or numerical saturation. The remaining **7,436** scans have positive finite G, BP and RP fluxes and errors, valid times and relative errors below 10% in each colour. November 2014 to January 2020, median BP-to-RP spacing 7.58 s, range 7.33–7.75 s. This is the released transit inventory. Passages without a record are outside the denominator. [Counts by target](gaia_counts.csv) · [File digests](gaia_files.csv)
3. **Keep the order.** Convert each detector's BJD TCB to TDB and multiply catalogue frequencies by 1 + 1.550519768 × 10⁻⁸. Accept a Gaia G frequency within 0.3 cycle of the Kepler clock across 2,000 days (86 systems), else use a previously accepted ZTF clock (three). KIC 4244929 and 8108785 had neither. Transfer the Kepler phase to the median epoch, then average offsets of the two G minima located within ±0.12 cycle of the expected phases. The [catalogue deepest G eclipse](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_variability/ssec_dm_vari_eclipsing_binary.html) agrees on the half-cycle in all 18 comparable unequal systems. Six similar systems favour the opposite order. Using |A(BP)| − |A(RP)| gives +0.019, +0.029 and +0.004 across the three groups. No relabelling entered the primary fit.
4. **Measure.** Fit a constant plus four sine and cosine harmonics by unweighted least squares, separately at each band's time for the same set of scans. Evaluate at phases 0 and 0.5 relative to the mean at 0.25 and 0.75. No removal based on colour or residual. Require at least 40 paired scans in 10 groups separated by more than four days, three scans from at least two groups within 0.07 cycle of each of the four phases, design condition ≤6 and combined depth >0.15 in each colour. The midpoint sets coverage. KIC 9030509, 9151972 and 10861842 failed the depth cut. Of 91, **86 passed**. An accepted fit can still be unphysical.
5. **Test both endpoints together.** Require at least 10 unequal and 15 similar systems, unequal median ≥0.025, positive lower bounds for that median and its excess over the similar group, and stability in alternatives. The minimum counts passed. The median of 0.019 missed the target. The excess was +0.012 with a working range of **−0.076 to +0.090**. Both lower bounds failed. The result is **inconclusive**. The five-harmonic estimate on its own cannot rescue the test.

### Error budget and adversarial assessment

**The strongest objection is that the formal quality requirements admit badly contaminated scans.** A steady neighbour cancels in the ratio of flux differences. A neighbour entering and leaving Gaia's rotating measurement window can deform just one eclipse. A detector problem can do the same. The [Gaia variability validation](https://gea.esac.esa.int/archive/documentation/GDR4/Catalogue_consolidation/chap_cu9val/sec_cu9val_phot/ssec_cu9val_epp.html) also cautions about excess scatter in epoch photometry. A small reported flux error is insufficient protection.

![All retained scans for the unequal system rejected on depth and two pathological fits that passed.](gaia_limits.png)

Of 7,436 accepted scans, **38 in 26 systems** have BP or RP flux above 1.5 times that source's median in the band. This is a post-test warning threshold, with no automatic rejection. Only 20 of the 38 carry the crowding-information flag. In KIC 10861842, RP reaches 4.04 times its median while G is at 0.76. The resulting RP loss at the first eclipse is negative. KIC 7878402 and 11341950 actually pass the summed-depth gate despite negative individual losses and Δ of +1.81 and −2.04. These are fit failures. We retained them in the primary calculation as specified. Their errors are correspondingly extreme. Do not use these fits as physical depths.

**The archive flags help diagnose this failure.** As a post-test check we dropped both colours when either has [processing bit 6 or 7](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry.html). Gaia uses these bits in computing its source averages. They mark 32 of the 38 extreme readings, along with many more unremarkable points. The cut discards 670 scans, including 86/981 first-dip and 84/983 second-dip scans with clocks. It moves KIC 10861842 to Δ = +0.024 and the other two examples to +0.014 and +0.025. The unequal median on the same 19 systems moves to +0.021. Using all 20 passing this alternative gives +0.023. Those flags can suppress real variability. [All 91 cases](gaia_spikes.csv) remain available. This is a diagnostic on the same photons.

**The separate crowding record misses important cases.** Match [2,105 Gaia XP crowding records](gaia_crowd_files.csv) by both source and transit ID. Of these, 1,936 match the primary scans, including every one of the 1,897 marked by the photometric information flag. Sum the absolute reported blending and contamination estimates in each colour and compare with the star's median flux in that colour. Omit a scan if either exceeds 1%, or the information flag lacks a usable record. This removes 621 scans, leaving 6,815. The [recalculated medians](gaia_neighbours.csv) for 19 unequal and 31 similar systems are +0.023 and +0.009. Critically, **28 of the 38 bright excursions survive**. The two KIC 10861842 scans have zero estimated contribution and the largest KIC 11341950 excursion has no record. [Audit of every excursion](gaia_peak_audit.csv) · [Gaia product definition](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_xp_epoch_crowding.html). This is evidence that this screen alone is insufficient. The data do not identify the cause of each excursion.

| Sensitivity check | Unequal median | Similar median | Excess |
|---|---:|---:|---:|
| Primary | +0.019 | +0.007 | +0.012 |
| Three / five harmonics | +0.023 / +0.033 | +0.009 / +0.012 | +0.013 / +0.021 |
| Clock displaced by ±0.01 cycle | +0.016 to +0.017 | about +0.007 | +0.009 to +0.010 |
| Cleaner surrounding fields and astrometry | +0.022 | +0.005 | +0.016 |
| Exclude flagged processing, hot columns and any crowding flag | +0.022 | +0.009 | +0.013 |
| Looser finite, paired flux test | +0.019 | +0.009 | +0.009 |
| G always between 13 and 16 mag, 13 and 26 systems | +0.001 | +0.009 | −0.007 |
| Original infrared overlap only, 13 and 20 systems | +0.005 | +0.012 | −0.008 |

The [brightness interval](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_image.html) checks sensitivity to changes of observing mode using measured G as a proxy for the onboard estimate. This and the previous overlap change which stars contribute. They are not corrections. The reversed ordering under those restrictions weakens any population story. In 11/19 unequal pairs the broad G estimate sits between BP and RP. The other eight show why a monotonic trend is unsafe. [Alternative fits and sample sizes](gaia_stress.csv) · [Ordering and brightness checks](gaia_diagnostics.csv) · [Challenge design](GAIA_CHALLENGES.md)

**Uncertainty calculation.** Across unequal systems the median per-source fractional errors were 0.29% in BP and 0.28% in RP. The median uncertainty in Δ from deleting scan groups was 0.023. The similar group's robust dispersion was larger, 0.039 (1.4826 times its median absolute deviation). Use the larger of that floor and the observed block variation per target. This includes some real astrophysical dispersion and can be conservative with system resampling.

- Refit the clock offset and both light curves after deleting each of [4,623 observing groups](gaia_omissions.csv). Resample the centred omission effects with the jackknife scale factor, sharing weights for group centres in the same four-day bin. Resample whole systems within each original group. In 16,000 draws, the middle 95% spans −0.026 to +0.060 for the unequal median and −0.045 to +0.060 for its excess over the similar median.
- Expand each end by the largest median shift across the specified harmonic, timing, quality, conditioning and isolation checks with at least five unequal and eight similar stars. This adds 0.014 and 0.009 respectively. Then add the common uncertainty allowance of 0.010 per group, 0.020 for their difference. It is a floor assumed in advance, not a measured Gaia correction.
- To challenge the four-day timescale, repeat with [1,021 half-year omissions](gaia_seasons.csv), sharing calendar blocks across stars and preserving at least the first calculation's individual scatter. Take the outer endpoints across the [original](gaia_budget.json) and [long-block](gaia_slow.json) calculations. The ranges are working envelopes. Linearized omission effects do not reconstruct a new sky or guarantee coverage in the presence of spikes. Individual plotted ranges use ±1.96 times the original floored dispersion plus the maximum harmonic or phase shift and 0.010. Every unequal interval includes zero.

**Can the model still be right?** For the 13 overlaps the median BP, G and RP residuals were −0.025, −0.010 and +0.021. The paired residual of −0.060 ranges from −0.063 to −0.055 across the per-object atmosphere extremes. To gauge sensitivity to uncertain inputs, convert each earlier expanded r − W1 interval width to an approximate standard deviation by dividing by 3.92, then scale by |predicted Δ / earlier change| bounded to 0.25–1.25. Draw Gaussian perturbations along with the Gaia and system resampling. The resulting approximate range is **−0.126 to +0.009**, even before further common calibration and model allowances. The input intervals are sensitivity ranges, and this propagation omits correlations and nonlinear temperature responses. It suffices to withhold a claim of model rejection. It cannot quantify the probability that the model is correct.

### Physical parameters

| Quantity | Scale or measurement | Interpretation |
|---|---|---|
| Orbits of the 19 measured unequal pairs | 6.17–15.29 hours, median 11.39 | Only about 0.0002 of a typical orbit separates the colour readings. The eclipses themselves occur half an orbit apart. |
| Apparent brightness | Gaia DR4 G 12.42–15.61 mag, median 13.92 | [Source summaries](gaia_inventory.csv). Bright and faint extremes can change window class. |
| Distance scale | 0.72–2.97 kpc for 17/19, median 1.44 kpc or roughly 4,700 light years | Inverse Gaia DR3 parallax with parallax/error >5 and RUWE <1.4. Formal errors only. No correction for orbital motion or parallax zero point. |
| Temperature scale | 4,315–7,695 K, median 6,498 K | Kepler system estimates adopted as a proxy for one star. The data do not establish component temperatures, masses, radii or contact state. |
| KIC 5022908 | 15.29 h, 2.13 ± 0.06 kpc, 6,696 K proxy | BP losses 29.9% and 22.0%, RP 27.4% and 21.1%. Δ = +0.021, range −0.100 to +0.141. |
| KIC 5878081 | 14.19 h, 2.38 ± 0.09 kpc, 7,695 K proxy | BP losses 20.6% and 12.1%, RP 20.0% and 11.3%. Δ = −0.017, range −0.116 to +0.081. |
| KIC 11198068 | 9.60 h, 1.40 ± 0.05 kpc, 5,030 K proxy | Missing in the earlier comparison. Δ = +0.078, range −0.013 to +0.169. |

[Per-system physical inputs and distances](physical.csv) · [Prior Kepler estimates](priors.csv). The original sample favours high fitted inclinations and deep dips. These counts do not measure how often stars share an envelope or have different temperatures.

### Decision and reopening conditions

**Inconclusive.** The simultaneous visible-colour test failed. It does not establish wavelength independence, exclude the earlier infrared effect or identify the source of the blue prediction error. The [original result](REPORT.md) remains a probable group difference between ZTF and NEOWISE. No Roman pixels entered either measurement. A general claim that eclipse inequality decreases steadily with wavelength would go beyond this evidence.

Retain this as a research record accompanying the infrared analysis. A full comparison could fit *The Astronomical Journal* after independent time-series reduction, a calibrated treatment of scan contamination and a joint physical fit including surface structure and spectra. Reopen with complete multicolour eclipses or an independent calibrated data set precise enough to distinguish a paired change of order 0.02 from zero. Further rearrangement of these same scans would not supply that evidence.

**Credit.** The Kepler and Gaia teams established the original objects and variability. This analysis uses data from ESA's [Gaia mission](https://www.cosmos.esa.int/gaia), processed by the [Gaia Data Processing and Analysis Consortium](https://www.cosmos.esa.int/web/gaia/dpac/consortium), and earlier ZTF and WISE/NEOWISE measurements through IRSA. Funding for DPAC was provided by national institutions participating in the Gaia Multilateral Agreement. The prediction also uses SVO filter profiles and STScI atmosphere files. Automated analysis produced the reductions, tables, figures and report. [Reproduction steps](REPRODUCE.md) · [Chronology](JOURNAL.md)
