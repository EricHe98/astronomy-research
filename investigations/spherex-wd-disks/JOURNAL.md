# Dust around white dwarfs · observing and decision record

## Before SPHEREx extraction · 26 December 2026 UTC

Could an influx of cooler debris enlarge the glowing surface around a dead star enough to make it both brighter and redder? At fixed area cooling lowers the Planck intensity everywhere. A second continuum is a test of spectral shape. It cannot locate a collision or identify minerals.

[Noor, Farihi & Kenyon 2026](https://arxiv.org/abs/2609.34868) report 52. The Table 1 TeX lists 51. Figure A1 in both bands supplies 0420+520, also in [Paper I](https://arxiv.org/abs/2508.13119). Their Figure 4 and sections 3.5–3.6 separate seven highlighted systems. Lock five inverse trends as cases, the two highlighted ordinary trends (0110−565, 0842+572) as external checks and the remaining 45 as the reference pool. The 45 need not individually be constant. No switching assignments after seeing spectra. Use the [roster](sample.csv), resolving short names via the Montréal White Dwarf Database, avoiding the other star at 21h33m +24°27′. Verify against literature and astrometry. Incorrect identities must be logged before testing.

## Gates and benchmarks

- Cache the DR1 and subsequent QR3 exposure inventory. Prefer DR1 for duplicate observations. Retain exact midtimes and integrate spectra at the moving position. Group by gaps over 45 days, split long visits at 45 days. Pair detectors 1/4, 2/5, 3/6 by the same exposure, never by approximate date. These are three separate pointings. No pairing observes 3.4 and 4.6 µm together. Anchor long bands to contemporaneous short channels and test sensitivity to intra-visit changes. A gap in coverage is missing information.
- Fit a background plane plus the local effective PSFs at propagated Gaia and infrared positions simultaneously. No target-flux clipping. Reject non-passing L1/L2 QA, invalid wavelengths, singular fits or less than 65% unmasked target template power. Compare PSF width and registration variants, blank residuals, neighbors and field stars. For a neighbor within 12 arcsec require a separable fit (absolute flux correlation <0.8), and injection bias and perturbation shifts below the larger of 10% and twice the empirical floor. Exclude unresolved cases, including J2100 if necessary. Report results with all literature-crowded fields removed. Audit WISE deblending flags separately.
- Process G29-38, 2329+407 and 0145+234 without using historical fluxes to adjust the extractor. Require positive 3–5 µm detections above five errors, inspect the full spectrum and compare independent IRAC and WISE levels allowing for source evolution. Check injected sources at blank and blended positions. Estimate false alarms on blank positions and withheld field stars. Apply the larger of propagated, empirical and profile errors. Calibrate on stable field stars and the quietest half of the 45 by historical WISE fractional scatter (minimum six visits). Leave each tested control out of its calibration. Keep detector and observing-window systematics correlated.
- Separate calibration checks from discovery. Benchmark identities are known, their inverse-trend spectra cannot train the population classifier. Do not interpret failed calibration or a weak denominator as absence of cool dust.

## Tests fixed before scores

**A · spectral shape.** Fit the photosphere using optical Gaia, 2MASS and 0.75–1.6 µm data, downweighting or excluding contaminated IR bands. Fit a nonnegative single-temperature excess at 2–3.5 µm, 600–2200 K. Predict 4–5 µm. Primary statistic per disk is median fractional long-band residual relative to total predicted flux across eligible windows. Secondary is χ² improvement on adding a nonnegative 500–1000 K cooler continuum, with a hotter primary. Require at least three usable short-dust bins and both long detectors, long-band total S/N ≥5 and detectable warm excess (≥3σ). Include all 52 in the ledger. Test one-sided higher ranks in cases by exact label permutation, one vote per star. Holm-correct the two tests at 0.05. Require ≥3 cases and ≥10 controls for inference. Quantify sensitivity by adding simulated excesses to controls and report attrition. Check fallback photospheres, paired-only measurements and crowding. A poor fit also admits variability or photospheric errors.

**B · longer baseline.** Compare synthetic WISE passbands with quality-filtered AllWISE and NEOWISE-R epochs (≥6 good exposures). Use published response curves, report out-of-range W2 contributions. Show changes relative to the last usable WISE year and the historical maximum separately. Flag new bright states above both by >3 combined empirical errors. Require a second independent visit or physical observable and control family-wise errors across searched disks before calling an eruption. Report comparison-star scatter and both WISE flags na and nb. Keep unresolved blends out.

**C · state changes.** Screen the most separated usable SPHEREx windows in each disk for >3σ excess change including field, neighbor and calibration scatter. Require corroboration in a disjoint band or window. Compare common shape with variable scale, extra cooler area, and single-temperature change using held-out full detector pairs or windows. No random channel splitting. Do not infer a cause when predictions overlap.

No priority claim until the full literature, catalogues and last 30 days of preprints are checked. The 5 µm cutoff misses the silicate band and does not reliably inventory dust below 500 K.

## Implementation decisions before looking at the group scores

The roster was committed in [968fa52](https://github.com/EricHe98/astronomy-research/commit/968fa52). The added ra and dec columns are **cutout centres only**. The provisional MWDD coordinates already included much of the proper motion. Re-query SIA within 2.16″ of the Gaia J2026 position and use the actual Gaia positions, proper motions and annual parallax at each exposure in the fits. In particular the closest source to the provisional G29−38 centre is a different star. Match all 52 DR3 IDs, then require the closest propagated DR4 match within 0.12″ and 0.5 mag. WD 1457−086 changes ID. Preserve both releases and all sources inside 20″ at J2026. No label changes.

Before any case–control fit, the five benchmarks and case fields were inspected for calibration. The first three gave strong mid-infrared detections. J2100 has a similar-brightness Gaia neighbour at 9.04″. The NEOWISE-R 3″ match yielded 287 rows, all na=0. Of those, 228 had nb=2 and nine nb=3. Passive fitting of catalogued neighbours is different from finding a new component by active deblending. Keep the literature grouping fixed, show the uncrowded subset separately, and withhold all ten literature-crowded fields from eruption claims. Keep their histories visible.

Use a six-detector concordance check on DR1 spectra in [the December 15 anonymous deposit](https://doi.org/10.5281/zenodo.25224938). Its 291 systems include 49 exact DR3 matches here. Same observations, separate reductions. No claim of being first. Never calibrate against those published bins. Use only the historically quiet half of uncrowded eligible controls with at least six visits in each WISE band, ranked by the worse fractional MAD. Require five other controls for a transfer. Convolve using photon responses. Extrapolate at constant flux density with a slope envelope from −2 to +4. Treat the control scatter as an additional uncertainty, and count each date and band in the multiplicity correction.

Use matched exposure IDs and require pair midpoints within 0.01 s. The primary fit keeps all usable readings. Also test a strictly paired subset, using the short side of each pair to estimate a common normalization within that window. Detector 3 can contain dust, so include the short-dust fit in this check. A common normalization cannot remove intrinsic changes in colour. Disclose rank sensitivity to pairs, doubled systematic errors, temperature and photosphere choice. Count midrank ties exactly. For C require two independent red detectors (4 and 5) to change in the same direction by over three errors between the same endpoint windows, matching wavelength bins. Reserve 3/6 completely for prediction. Report all partial triggers. A state that recurs in neither of the two screening detectors cannot be confirmed by choosing a better-looking withheld band.

## Control review before evaluating A, B or C

At 34 complete fields the 1,029 red detector × visit × blank combinations had a scaled MAD of 1.175 nominal errors and 21 positive excursions over three nominal errors. Signed excursions share backgrounds. A Gaussian tail probability would be optimistic. Preserve the blend gate and use the final pooled blank MAD (at least one) as a multiplier on red statistical errors. Take the larger detector scatter from the complete field ensemble and stars never used for registration when at least three such comparisons exist. Report the multiplicity calculation as a Gaussian reference only. A lone excursion cannot establish an eruption.

An additional one-in-eight exposure check, selected by filename digest before the group scores, injects a displaced alternative PSF into a blank and at each close neighbour. It measures linear response at fixed accepted pixels. Include the estimated leakage relative to the target among the profile perturbations. This is a sensitivity check. An unknown infrared source missing from all catalogues is still a risk.

## Extraction and checks · 26 December 2026

[The extraction and scores were specified together](https://github.com/EricHe98/astronomy-research/commit/baa598e). [The control-floor refinement](https://github.com/EricHe98/astronomy-research/commit/0f0f4d4) preceded the first population scores. The original selection was label-aware. This is an independent observing epoch for a published hypothesis, not a new blind discovery of the five cases.

- DR1 had 13,469 usable exposures, 64 outside usable wavelength or footprint, 124 with too few good pixels and 554 with too little target profile. QR3 had 7,201 usable, 52 outside, 67 masked, 281 with low profile power and one singular fit. In 12 independent IBE versus cloud deliveries, one per detector and release, overlapping pixels, flags, variances, midtimes and both calibration arrays agreed. A chip-edge cutout can be narrower than 32 pixels. Only compare common detector coordinates.
- Raw synthetic W1/W2 medians in mJy were 7.47/8.61 for G29−38, 0.93/1.01 for WD 2329+407 and 1.06/0.82 for WD 0145+234. All exceeded the five-error requirement in both bands. Across 2,398 usable blank injections the median recovery factor was 0.997. The final 1,525 red blank tests gave 25 positive excursions over three nominal errors before the extra scatter allowance. These are repeated positions, not independent false alarms.
- J2100 had 184 quality-passing NEOWISE matches, all na=0. Of those, 146 had nb=2 and two had nb=3. In SPHEREx the maximum absolute target–neighbour fit correlation was 0.351. The PSF-width and pointing changes were 4.7% and 2.8%. Across 53 offset injection tests the median leakage coefficient was 0.0125 and the largest was 0.0450. The bright neighbour remains a reason to show the uncrowded comparison.
- We recovered 364 dated IRAC measurements for 42 stars. The TeX table uses abbreviated names, including 0536−479 for EC 05365−4759 and 1541+651 for PG 1541+651. Separate Spitzer Enhanced Imaging Products matches within 0.5″ exist for 1225−079 and 1612+554. We retain the coadds as field information without treating them as new dated measurements. Eight stars have neither source of IRAC photometry here. There are 37 2MASS counterparts within 1.6″. When no J/H measurement qualifies, the optical and short-wavelength spectra constrain the photosphere.
- A total of 938 of 1,198 WISE windows had six good measurements in both bands. WISE scatter selects controls independently of SPHEREx brightness. Splitting 13 quiet controls into alternating groups gave W1 median ratios of 1.027 and 1.041, W2 ratios of 1.095 and 0.990. Differences are within the measured transfer scatter. Single-exposure detections still impose selection at low flux. The historical and synthetic measurements do not establish an absolute calibration standard.
- DR1 re-extraction divided by the [December 15 bins](https://doi.org/10.5281/zenodo.25224938) gave median ratios 0.997, 0.975, 0.988, 0.989, 1.012 and 1.012 for detectors 1 through 6 among 49, 44, 44, 42, 18 and 11 systems with median frame signal over three errors. These are matched-wavelength detector medians. They share the underlying data.

## Every test, including failures

There were 207 SPHEREx windows. In order of final recorded disposition, 45 failed field separation, 31 lacked coverage, 48 failed long-band signal, two failed warm-component strength and 81 qualified. Of the 45 ordinary controls, 11 failed separation and 12 others had no qualifying window. The two reserved ordinary trends yielded −0.7% (0842+572) and +15.2% (0110−565, one window). Neither entered a rank test. The two primary upper tails contained 64,132 and 16,490 of 80,730 label assignments.

| A sensitivity | Cases / controls | Median residuals | Holm p, residual / χ² improvement |
|---|---:|---:|---:|
| Registered primary | 5 / 22 | 2.1% / 8.8% | 0.794 / 0.409 |
| Remove literature-crowded fields | 4 / 18 | 2.3% / 8.8% | 0.829 / 0.829 |
| Simultaneous pairs | 5 / 20 | 3.3% / 9.7% | 0.892 / 0.711 |
| Double detector and profile terms | 5 / 12 | 1.6% / 5.8% | 0.601 / 0.100 |
| Catalogue stellar temperature | 5 / 21 | 3.3% / 7.6% | 0.715 / 0.608 |
| Optical-only photosphere | 5 / 22 | 2.5% / 9.7% | 0.794 / 0.312 |
| Other atmosphere family | 5 / 21 | 2.9% / 8.6% | 0.736 / 0.613 |
| Retrospective ten most precise controls | 5 / 10 | 2.1% / 7.3% | 0.703 / 0.161 |

**Retrospective sensitivity diagnosis.** The original 5,000 random relabelings gave 2.74% null and 3.08% recovery at the 50% injection. We then counted all 26,334 subsets of five among the 22 measurable controls. Each trial compares the five modified stars to the remaining 17, using the stricter first Holm cutoff 0.025. Add a 700 K continuum at all fitted dust wavelengths. Its flux density at 4.6 µm is a fraction of the original window mean at 4–5 µm. Keep the measured noise and original qualifying windows, refit, and let the gates fail. This is conditional on the measured sample and does not simulate a new survey.

| Added fraction | Median residual shift | Recoveries | Idealised shift of the same size applied directly to the residual |
|---:|---:|---:|---:|
| 0 | 0 | 628 | 628 |
| 10% | 1.43 points | 709 | 2,517 |
| 25% | 2.41 points | 745 | 13,004 |
| 50% | 3.70 points | 817 | 26,334 |
| 100% | 5.35 points | 927 | 26,334 |

The last column is an artificial positive control. The spectrum itself changes the fitted temperature, while a direct score shift cannot. These are sensitivity estimates, not frequencies of physical disks.

**B.** All 52 have synthetic measurements. J0006+2858, J0644−0352 and J1221+1245 lack six qualifying historical windows. A further 16 comparisons are illustrative because of crowding or separation. No clean brightening exceeded both thresholds. WD 1612+554 was closest at 0.98 errors over its historic peak. The opposite-direction excursion of WD 1232+563 reached −3.07 errors against its last year in one W1 window. It was not a registered eruption and has no comparable W2 change. Repeated epochs share the WISE selection and flux-transfer errors. WD 0420+520 also runs low in both bands, with a neighbour at 6.8″. Neither is a claim of dust loss.

**C.** There are 114 evaluable clean detector contrasts on 41 stars. The largest absolute value was 1.82 for WD 0716+404 in detector 6. The common 4/5 endpoint gate had 33 opportunities and zero survivors. No held-out shape preference was computed. The [ledger](ledger.csv) preserves all 52 dispositions, including partial or rejected tests.

## Priority, limitations and use

On 26 December 2026 we checked the two Noor manuscripts and source tables, [Swan et al. on widespread variability](https://academic.oup.com/mnrasl/article/484/1/L109/5304622), the WD 0145+234 disruption, collision and JWST history linked in the report, and the December DR1 deposit’s documentation and spectra. Paper II already identifies the inverse trend, the gas-bearing outbursts of WD 0145+234 and J2100, and Spitzer colour variability in WD 0145+234 and WD 2329+407. The VSX mirror identifies G29−38 as the pulsator ZZ Psc, another reason to avoid interpreting short changes as pure dust.

For 26 November through 26 December, searched arXiv submissions and OpenAlex for SPHEREx with white dwarf, debris disk, G29−38 and dusty white dwarf terms. Searched Zenodo by recency and checked the creation dates. The overlapping anonymous work was identified through OpenAlex and Zenodo. The VSX table was queried through VizieR by Gaia position for all five cases. Full VizieR cone returns were incomplete, SIMBAD endpoints failed and some OpenAlex ID queries were rate-limited. A complete object-by-object priority search is unresolved. No first-atlas or discovery claim follows.

**Most serious objection.** Ordinary controls are fainter and noisier, the timing of any collision is unknown, and the one-temperature model can absorb a genuine second continuum. The typical residual uncertainties are 12 and 25 percentage points for cases and controls. There is no physical upper limit on added dust area from these ranks. The data product could support an archival research note or an AJ data article after independent calibration review, a complete priority check and explicit treatment of the faint-source selection function. Distinguishing a transient cooler component needs simultaneous longer-wavelength coverage during a change.
