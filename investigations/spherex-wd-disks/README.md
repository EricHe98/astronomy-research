# Dust around 52 white dwarfs · Inconclusive evidence for extra cool dust

Five dead stars got redder when they brightened in earlier infrared observations. Did they gain a larger surface of cooler dust? **The later spectra don’t settle it.** The five disks showed a median of **2.1%** more light at 4–5 µm than a simple model predicted. Among the 22 comparison disks with usable measurements it was **8.8%**. The five were unexceptional in this test.

**Why the answer is still open.** A white dwarf can tear a small rocky body apart. If fragments collide, they can expose more radiating surface. Cooling a fixed area makes it dimmer at every wavelength. Adding enough cooler surface to an existing warm disk can raise its brightness and make the combined light redder. But a single fitted temperature can mimic that mixture over a short wavelength range. In a sensitivity experiment, adding a large 700 K component moved the median measured residual by just **3.7 percentage points**. A null result here is a poor limit on the amount of cooler material.

**Established archival measurements.** We extracted usable NASA SPHEREx spectra for all 52 targets through November 2026. There are 49 usable long-baseline comparisons, of which 33 pass the stricter eruption screen. None cleared both brightness thresholds. The time between the first usable WISE visit and the last synthetic W1 point spans a median 16.46 years. There is a gap after WISE, and individual events could have come and gone unseen. No system passed the independent-band requirement for modelling a change of state within SPHEREx.

[52-star ledger](ledger.csv) · [Exposure-level atlas](atlas.json.gz) · [Replay and export](REPRODUCE.md) · [Registered rules and checks](JOURNAL.md)

![A measured spectrum of G29−38 and its single-temperature prediction, the residuals of all eligible disks, and two-band light curves for the five published inverse trends](disks.png)

**A** shows the first G29−38 window. The orange band is the central 68% of refits under the adopted noise model at fixed photosphere. The red end was withheld. **B** shows one median per star with the typical propagated uncertainty of one window. A large residual alone is weak evidence, especially for WD 2207+121, which qualified in only one window. **C** uses identical logarithmic scales. Open points are WISE, diamonds are synthetic bands from separate SPHEREx scans. Each band is divided by its own historical median. The large 2018–19 event in WD 0145+234 predates this work.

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
| Gaia J2100+2122 | 288 | 21,997 | 1,120 | +1.7% | 1.05 → 0.90 ± 0.10 | 0.96 → 0.91 ± 0.14 |
| LAMOST J0510+2315 | 214 | 18,723 | 1,140 | +9.4% | 0.64 → 0.59 ± 0.07 | 0.68 → 0.65 ± 0.11 |

The errors in the table refer to the synthetic point only. The significance test includes historical scatter and measurement errors. J2100’s history is illustrative because an almost equally bright star lies 9.04″ away. All 287 matched NEOWISE detections have na=0, even though 237 fit more than one component. The catalogue does not substantiate active deblending. Its SPHEREx scene passed the separate image checks.

## Methods and uncertainty

**Selection and extraction.** We fixed the five cases, the 45 comparison stars and the two highlighted ordinary trends before extraction. We matched Gaia DR3 and DR4, including 70 DR4 neighbours within 20″. At each UTC exposure midpoint we propagated positions using proper motion and annual parallax, then jointly fitted local effective point spread functions and a tilted sky plane. Infrared catalogues supplemented the scene. We kept 20,670 of 21,813 exposure records, including 9,769 simultaneous pairs. The median observing window spans 25.1 days. Detectors 1/4, 2/5 and 3/6 observe simultaneously within a pair. They cannot provide simultaneous W1 and W2. The paired check normalises each pair against its measured short side. Intrinsic colour evolution during a scan remains possible.

**Error budget.** Frame errors include the larger residual scatter. Daily variations enter the binned errors. Common detector offsets, a 6% wider PSF, pointing shifts, injected neighbour leakage and a shared 5% photospheric uncertainty enter the covariance. Field-star comparisons impose floors of 4.3%, 5.4% and 11.4% in detectors 4–6. The last is based on only three held-out bright references. Blank sky required a 1.135 multiplier on red statistical errors. Eleven fields failed the blend gate. Another twelve controls had insufficient coverage or signal in every window. We retain their measurements and all failed tests in the archive.

**A · Shape.** Fit a log g = 8 hydrogen or helium atmosphere sequence to Gaia, usable 2MASS J/H and the two shortest detectors, downweighting infrared contamination. Fit the remaining 2–3.5 µm flux with one nonnegative 600–2,200 K Planck spectrum. Average the fractional residual against predicted total flux separately in each long detector at 4–5 µm, then weight those two means equally. In a separate fit to both wavelength ranges, allow an additional 500–1,000 K component cooler than the first. Each star contributes the median of its qualifying windows. Larger values favour the proposed effect. The two exact upper-tail rank tests use Holm correction.

| Statistic | Five cases | 22 controls | U | Exact one-sided p | Adjusted p |
|---|---:|---:|---:|---:|---:|
| Median fractional residual | +2.1% | +8.8% | 42 | 0.794 | 0.794 |
| Median improvement in χ² | 0.443 | 0.083 | 69 | 0.204 | 0.409 |

**B · Historical brightness.** We grouped quality-filtered signed AllWISE and NEOWISE-R measurements into visits with at least six readings per band. Thirteen historically quiet controls gave median raw SPHEREx/WISE ratios of 1.033 and 1.091, with robust scatter 0.085 and 0.136. We excluded each tested control from its own calibration. About 14% of the photon-weighted W2 response for flat flux density lies beyond 5 µm. We varied the extrapolated slope and included the change in the error. Of 208 clean band-by-window comparisons, the best simultaneous margin over the final WISE year and historic maximum was only 0.98 standard errors. Source selection in the WISE catalogue can bias the faintest histories upward. No population rate follows from this screen.

**C · State change.** Thirty-three disks had comparable bins in both screening detectors at matching endpoints. None changed by over three errors in both detectors in the same direction. We therefore made no choice between changing area, added cool material and a temperature change. The held-out detector pair remains unused for that model selection.

## What could overturn this interpretation?

The strongest objection is that the historical colour behaviour was transient. SPHEREx observed these systems years later. Even persistent cooler dust can hide in the one-temperature fit. Inserting 700 K emission contributing half the original mean long-band flux at 4.6 µm yielded a positive rank test in only 817 of 26,334 conditional labelings, against 628 without injection. The test has little power for this physical alternative. The cases also have about half the typical measurement error of the controls. Removing all literature-crowded systems or restricting the controls by precision did not reverse the result.

**Inconclusive** about the source of the colour changes. There is no justified exclusion of cooler dust, no established new eruption and no estimate of collision frequency. The 5 µm cutoff misses the 8–12 µm silicate feature and gives little leverage on dust cooler than 500 K. A decisive test would compare simultaneous near- and mid-infrared spectra of the same star in bright and faint states.

## External Handoff
- **Jay Farihi / UCL** could check the Sample I reconstruction and original WISE group assignments.
- **Andrew Swan / Warwick** could compare the temporal predictions with collisional debris models.
- **Siyi Xu / NOIRLab** could assess spectroscopy of gas-bearing targets during a fresh change.
- **SPHEREx Science Team** could evaluate the detector-6 floor, crowded scenes and W2 extrapolation.
- The decisive observation is a bright/faint pair of simultaneous near-IR measurements and JWST mid-IR spectra covering the silicate band.
