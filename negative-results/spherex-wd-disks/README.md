> **Why this stopped** — The 52-disk DR1 + QR3 atlas shows how a one-temperature fit over 2–5 µm can absorb the signature of added cool dust. The comparison cannot settle why five disks reddened.<br>
> **What could reopen it** — Observe the same disk in bright and faint states with simultaneous near-infrared and longer-wavelength spectra.

# Dust around 52 white dwarfs · Inconclusive evidence for extra cool dust

Debris disks around five dead stars got redder when they brightened in earlier infrared observations. Did collisions expose a larger surface of cooler dust? **The later spectra can hide even a large addition.** When we added simulated 700 K dust contributing half the original mean 4–5 µm flux density at 4.6 µm, the two tests together detected a difference in only **12.9%** of trials. Even doubling that injection raised recovery to just **26.9%**.

**A known eruption shows why the timing matters.** [Wang et al.](https://arxiv.org/abs/1910.04314) inferred about 1,950 K and later 1,115 K for the added light in WD 0145+234. We checked the original WISE brightening and repeated our simulation at those temperatures. Adding the same amount of 4.6 µm light as in the half-strength test gave a detection in **36.7%** of assignments at 1,950 K and just **3.0%** at 1,115 K. The test can respond more strongly to *hot* dust. A positive result alone would not identify a cool component.

Cooling a fixed area makes it dimmer. A disk can get brighter and redder if enough *additional* cooler material radiates. Over this short stretch of the spectrum, a single temperature and emitting area can adjust to mimic the mixture. The half-strength injection shifted the median 4–5 µm residual by only 3.7 percentage points. That is a limitation of the measurement, not evidence of dust absorbing light.

**Established archival measurements.** The atlas preserves individual NASA SPHEREx exposures for all 52 systems through November 2026. Of 49 systems with usable WISE histories, 33 passed the crowding and image checks. No new eruption cleared both thresholds. The median baselines to synthetic W1 and W2 are 16.47 and 16.44 years. The gap after WISE could hide an entire outburst.

[52-star ledger](ledger.csv) · [Exposure-level atlas](atlas.json.gz) · [Replay and export](REPRODUCE.md) · [Registered rules and checks](JOURNAL.md)

![A measured spectrum of G29−38 and its single-temperature prediction, the residuals of all eligible disks, and two-band light curves for the five published inverse trends](disks.png)

**A** shows G29−38. The short fit is poor (χ² = 58.2 for 11 degrees of freedom). The orange band covers 68% of refits at fixed photosphere. Only the one-temperature forecast withholds 4–5 µm. Fitting both ranges gives the second component zero amplitude. **B** shows disk medians with typical single-window errors. WD 2207+121 passed in just one window. **C** compares WISE visits with synthetic bands derived from multi-week scans, each divided by its historical median. WD 0145+234’s 2018–19 eruption predates this work.

## What was known and what changed

| Prior work | Earlier result | This measurement |
|---|---|---|
| [Noor, Farihi & Kenyon, Paper II](https://arxiv.org/abs/2609.34868), Table 1, Figures 4 and A1 | 52 dusty white dwarfs followed for up to 14.5 years. Five showed the inverse colour trend, including two outbursting systems. | All 52 have spectra and synthetic W1/W2. Five cases and 22 of the 45 ordinary controls passed the spectral gates. Two other highlighted disks were kept separate. |
| [Noor et al., Paper I](https://arxiv.org/abs/2508.13119), IRAC observation log | G29−38 measured 6.845 ± 0.170 and 7.897 ± 0.180 mJy on MJD 53335.46 at 3.6 and 4.5 µm. | Median raw synthetic 3.4 and 4.6 µm fluxes are 7.47 and 8.61 mJy. Different filters, epochs and calibrations prevent a direct variability claim. |
| [Wang et al.](https://arxiv.org/abs/1910.04314), [Swan et al.](https://arxiv.org/abs/2106.09025) and [JWST follow-up](https://arxiv.org/abs/2310.09355) | WD 0145+234 underwent a large infrared outburst. Our WISE reconstruction peaks at 2.44 and 2.33 mJy. | Its latest synthetic points are 1.02 and 0.74 mJy, close to the last WISE year. |
| [Anonymous, December 2026, DR1 reproducibility deposit](https://doi.org/10.5281/zenodo.25224938) | Published binned SPHEREx DR1 spectra for 291 systems, including **49** exact DR3 IDs here. | A separate moving-source fit, later QR3 epochs and a test of the published colour groups. The DR1 photons overlap. **Priority unresolved.** |

## Physical parameters and post-WISE comparison

Distance uses inverse Gaia DR4 parallax. The stellar temperature is the Montréal White Dwarf Database value used for the sensitivity check. The fitted dust temperature describes a broad continuum. Neither the temperature nor a second fitted continuum identifies an orbital radius.

| System | Light-years | Star (K) | Dust (K) | Residual at 4–5 µm | W1, last WISE year → latest SPHEREx (mJy) | W2, same comparison (mJy) |
|---|---:|---:|---:|---:|---:|---:|
| G29−38 | 57 | 11,529 | 1,000 | +2.5% | 7.37 → 7.23 ± 0.79 | 7.99 → 7.91 ± 1.35 |
| WD 2329+407 | 116 | 16,665 | 720 | −0.3% | 0.90 → 0.90 ± 0.10 | 1.00 → 0.92 ± 0.16 |
| WD 0145+234 | 96 | 12,680 | 1,380 | +2.1% | 1.02 → 1.02 ± 0.11 | 0.78 → 0.74 ± 0.12 |
| Gaia J2100+2122 | 288 | 21,997 | 1,140 | +2.3% | 1.05 → 0.90 ± 0.10 | 0.96 → 0.91 ± 0.14 |
| LAMOST J0510+2315 | 214 | 18,723 | 1,140 | +9.4% | 0.64 → 0.59 ± 0.07 | 0.68 → 0.65 ± 0.11 |

The errors in the table refer to the synthetic point only. The significance test includes historical scatter and measurement errors. J2100’s history is illustrative because an almost equally bright star lies 9.04″ away. Its latest synthetic points are 1.43× and 1.47× the respective WISE medians, yet below the final WISE year. In 228 of 287 NEOWISE matches, `nb=2, na=0` means a passive joint fit to two catalogued components. Nine fit three components. None invoked active deblending. J2100 passed the SPHEREx scene check but remains excluded from Test B.

## Methods and uncertainty

**Selection and extraction.** We fixed the five cases, the 45 comparison stars and the two highlighted ordinary trends before extraction. We matched Gaia DR3 and DR4, including 70 DR4 neighbours within 20″. At each UTC exposure midpoint we propagated positions using proper motion and annual parallax, then jointly fitted local effective point spread functions and a tilted sky plane. Infrared catalogues supplemented the scene. We kept 20,669 of 21,813 exposure records, including 9,768 simultaneous pairs. The median observing window spans 25.1 days. Detectors 1/4, 2/5 and 3/6 observe simultaneously within a pair. They cannot provide simultaneous W1 and W2. The paired check uses one aggregate short-side scale per pair per window. Mean channel dates for detectors 4 and 6 differ by 9.4 days typically and up to 36.7 days. Response-weighted W1 and W2 dates differ by a median 7.7 days and up to 31.7 days. Intrinsic colour evolution during a scan remains possible.

**Error budget.** Frame errors include the larger residual scatter. Daily variations enter the binned errors. Common detector offsets, a 6% wider PSF, pointing shifts, injected neighbour leakage and a shared 5% photospheric uncertainty enter the covariance. Field-star comparisons impose floors of 4.3%, 5.4% and 11.4% in detectors 4–6. The last is based on only three held-out bright references. Blank sky required a 1.138 multiplier on red statistical errors. Eleven fields failed the red-detector blend gate. Three passing fields have short-side correlations above 0.8. Another twelve controls had insufficient coverage or signal in every window. We retain their measurements and all failed tests in the archive.

**A · Shape.** Fit a log g = 8 hydrogen or helium atmosphere sequence to Gaia, usable 2MASS J/H and the two shortest detectors, downweighting infrared contamination. Fit the remaining 2–3.5 µm flux with one nonnegative 600–2,200 K Planck spectrum. Average the fractional residual against predicted total flux separately in each long detector at 4–5 µm, then weight those two means equally. In a separate fit to both wavelength ranges, allow an additional 500–1,000 K component cooler than the first. Each star contributes the median of its qualifying windows. Larger values favour the proposed effect. The table gives **conditional, descriptive ranks** after the audit corrections. We enumerate upper tails exactly and apply Holm’s two-test correction. The original frozen comparison is in the [journal](JOURNAL.md).

| Statistic | Five cases | 22 controls | U | Conditional p | Holm p |
|---|---:|---:|---:|---:|---:|
| Median fractional residual | +2.3% | +8.8% | 42 | 0.794 | 0.794 |
| Median improvement in χ² | 0.503 | 0.083 | 70 | 0.187 | 0.375 |

The screen uses the same observed 4–5 µm light that enters the residual. Faint controls are more likely to pass on an upward fluctuation. In 400 one-temperature simulations, applying the long-band cut raised the mean control residual from −0.2% to +2.7%. The cases stayed near +0.3%. The two groups are not interchangeable under that selection, so these p-values cannot establish a common population.

**B · Historical brightness.** We grouped quality-filtered signed AllWISE and NEOWISE-R measurements into visits with at least six readings per band. Thirteen historically quiet controls gave median raw SPHEREx/WISE ratios of 1.033 and 1.091, with robust scatter 0.085 and 0.136. We excluded each tested control from its own calibration. About 14% of the photon-weighted W2 response for flat flux density lies beyond 5 µm. We varied the extrapolated slope and included the change in the error. This test requires a passing SPHEREx fit and no published WISE crowding. Of 208 eligible band-by-window comparisons, the best simultaneous margin over the final WISE year and historic maximum was only 0.98 standard errors. Source selection in the WISE catalogue can bias the faintest histories upward. At the measured errors the median thresholds were **1.65× the W1 median and 2.39× the W2 median**. The five cases span 1.4–3.9× except for WD 0145+234 in W2, where beating the earlier eruption requires **4.46×**. This screen is sensitive mainly to giant brightenings.

**C · State change.** This comparison uses SPHEREx alone, so only the image-based blend veto applies. Choosing endpoints separately by detector gave 33 disks with matching visits. Selecting the most widely separated usable pair in common gives **41 disks, zero triggers**. WD 0110−565 came closest in a single band at 2.32σ. The rule requires changes above three errors in the same direction in both detectors 4 and 5. No held-out shape comparison was warranted.

The original median three-error thresholds were about **66%, 84% and 121%** of the mean excess in detectors 4, 5 and 6. With common endpoints they are **67%, 82% and 116%**, spanning roughly 36–98% across the five cases. Applying the measured visit-difference floor to each endpoint inflates that part of the contrast error by √2. Detector 6 never decides eligibility.

## What could overturn this interpretation?

The colour changes may have been transient. SPHEREx observed years later. The controls are also noisier, with typical one-window uncertainties of 24 percentage points against 12 for the cases. Neither excluding published crowded systems nor choosing the ten most precise controls produced a compelling difference. A poor single-temperature fit can also reflect stellar-model errors or variation during the scan.

**Inconclusive** about the source of the colour changes. There is no justified exclusion of cooler dust, no established new eruption and no estimate of collision frequency. The 5 µm cutoff misses the 8–12 µm silicate feature and gives little leverage on dust cooler than 500 K. A decisive test would compare simultaneous near- and mid-infrared spectra of the same star in bright and faint states.

## External Handoff
- **Jay Farihi / UCL** could check the Sample I reconstruction and original WISE group assignments.
- **Andrew Swan / Warwick** could compare the temporal predictions with collisional debris models.
- **Siyi Xu / NOIRLab** could assess spectroscopy of gas-bearing targets during a fresh change.
- **SPHEREx Science Team** could evaluate the detector-6 floor, crowded scenes and W2 extrapolation.
- The decisive observation is a bright/faint pair of simultaneous near-IR measurements and JWST mid-IR spectra covering the silicate band.
