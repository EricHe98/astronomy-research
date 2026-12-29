# Research journal · 24 December 2026 UTC

## What was set before looking

Could public spectra show fast-moving gas around a white dwarf, even if dust is hard to see? The useful outcome would be a target with independently repeated line emission and a baseline for monitoring. [J1228+1040](https://arxiv.org/abs/astro-ph/0612697) supplies the physical precedent. A [DESI early-data search](https://arxiv.org/abs/2510.25097) reported 22 tentative signals in 2,706 stars. Night-sky subtraction and unrelated stellar emission are serious risks.

The working journal and analysis were committed locally in stages before this result was isolated on its own branch. This file summarizes those decisions. It is not an externally time-stamped preregistration.

1. Select the cohort by published metadata. Veto ambiguous matches and bad traces on any day. Reserve the named standards and 200 comparisons in telescope, half-magnitude and S/N order before measuring emission.
2. Blind the line scorer to identity, telescope and known strength. The investigator knew which systems were standards. The scorer received wavelengths, fluxes, inverse variances and flags, with hashed target keys for joining later. An argument-count error in the injection driver was fixed before revealing the results. No threshold was adjusted on a named star.
3. Require recovery of at least three of five legacy systems, one current system, ≥100 usable comparisons, ≤2% triggering and ≥50% recovery at 30 Å in comparisons with red S/N ≥8. Then process the complete eligible archive. Rank by joint and wing scores.
4. Before re-extracting J2307 spectra, require multiple positive lines in each of two instruments, a joint broad component above five empirical noise scales in each, plus wavelength, field and impostor checks. The published DESI hint was already known at this stage. Detailed profile models, continuum stress tests and the fourth-line test were developed afterwards.

## Calibration and denominator

34,501 distinct candidate white dwarfs had Astra matches. 17,074 passed the temperature and S/N cuts. Removing 43 without daily trace coverage and 71 with bad traces left 16,960. Six [Table 3](https://arxiv.org/abs/2010.13807) standards and 200 comparisons left 11,509 northern and 5,245 southern search stars. The code excludes two previous follow-up targets, neither in these 16,960. Only the highest-S/N site was searched per star. Requiring an accurate hydrogen-atmosphere temperature would be inappropriate for a helium-rich star. The catalogue proxy and S/N cuts limit completeness.

| Blind challenge | Recovered | Missed |
|---|---|---|
| [Legacy Sloan](https://arxiv.org/abs/2002.01936) | J0738+1835, J0845+2257, J1043+0855, J1228+1040, J1617+1620 | One of two J0738 spectra scored 4.60. Total 7/8 spectra. |
| SDSS-V | J0738+1835, J0846+5703, J1930−5028 | J0234−0406, J0529−3401, J1622+5840 scored 1.17, 2.23, 1.07. Fifteen other standards had no matched sample entry. |
| Comparisons | 0/198 triggered, exact 95% upper endpoint 1.85% | Two lacked usable spectra. Comparisons are not certified empty. |

The search fits 18 common templates. Centres are −140, 0 and +140 km/s with six width and peak combinations. Require joint score ≥6, all three members positive, median member ≥2 and wings outside ±165 km/s scoring ≥4. The red S/N floor is 3. The individual benchmarks and every trigger appear in [the evidence](evidence.json). J0846+5703 illustrates how a shifted narrow line can score in the wings.

| Injected total width | 8 Å | 15 Å | 30 Å | 60 Å |
|---|---:|---:|---:|---:|
| Red S/N ≥8, 122 stars | 28% | 67% | 94% | 99% |
| Red S/N 3–8, 76 stars | 1% | 6% | 62% | 95% |

Each star received 12 simulated disks per strength, integrating annuli over radius, azimuth and random viewing angles independently of the template bank. At 30 Å the brighter group recovered 1,382/1,464, with a star-bootstrap 95% range of 91.5–96.9%. Injections keep the real noise and gaps fixed. They omit additional photon noise, coaddition errors and intermittency.

**All 16,754 spectra retrieved.** Of 16,666 usable, 17 triggered. Moving the entire line pattern by −565, −325, +330 and +575 Å produced 9/16,730, 0/16,727, 9/16,382 and 14/16,558 alerts. These sample different sky features. They do not calibrate an absolute false-discovery fraction. The replay reproduced all six input and output digests, including the full score digest `b75099fd929d01b9f3e8a10385116fdc4c1945137968be2b3a901e29b02c47a9`.

## Why this star advanced

The five higher scores were a confused close pair (J1959+2208), a catalogued candidate cataclysmic variable, the previously reported J1829+4537, V355 UMa and a narrow displaced emitter with hydrogen emission. J2307 had broad structure at all three calcium wavelengths and hydrogen absorption. Its selection score was 11.03, wing score 10.98, direct coadd width 26.47 Å. That spectrum combines the 2022 and 2024 visits with different weights and a different reduction. Do not add it to the six-night fit. This report makes no claim about lower-ranked objects.

SIMBAD matched all 17 by Gaia ID and by 5.4″ cones. J2307 had eight references there. Searches also used the full and shortened WD, SDSS, GALEX and Gaia names and the sky position. [Swan et al.](https://arxiv.org/abs/2609.04314) explicitly describe a tentative signal in J2307. We found no earlier identification of the 2010–2022 baseline. Bibliographic indexing is incomplete, especially for recent lists. The contribution here is the independent recovery and measured history, with prior credit reserved.

## What failed and what survived

- **A velocity shift created an apparent decline.** Our first comparison used Astra visits at their supplied wavelengths. The 2024 integration window missed much of the light. We registered each visit against its BOSS daily product using 4000–5500 Å alone. The shifts needed on the Astra grid were −41 km/s in 2022 and −516 km/s in 2024. Independently fitting the red interval gives −43 and −519 km/s. These are registration corrections between reductions of the same exposure, not stellar velocities. The 2024 width moves from 13.2 to 29.9 Å when registered using blue wavelengths alone. Directly integrating the daily spectrum gives 31.5 ± 13.6 Å. The corresponding 2022 values are 29.0, 29.8 and 30.0 ± 7.6 Å. The daily spectra now supply every reported 2022 and 2024 fit. The original blind selection, 2010 BOSS and 2021 DESI measurements are unchanged.

- **The first contrast statistic failed as an emission test.** Inverse-covariance weights can be negative. Nine of 101 other DESI targets in the same coadd and exposure beat a contrast of 6.89. All nine had net absorption. We retain that statistic as `gls` and report the retrospective positive-weight test plus direct signed widths. The original survey used positive templates and was unchanged.
- **A high combined score alone still fails.** On the full spectrograph, one of 444 BOSS comparisons and three of 427 DESI comparisons reached five. DESI fibre 1156 scored 39.38, dominated by one feature at 8531 Å. Its weakest member scored 1.60. For J2307 the weakest member scores 3.48 and 3.56 on the BOSS plate and DESI frame. The largest corresponding comparison scores were 1.93 and 1.60. This weakest-line diagnostic was devised after inspection. Other objects include galaxies with real emission. Their full score dispersions of 1.31 and 2.34 cannot be used as blank-sky noise. Treating them that way would lower the DESI score below five. The actual blank-sky dispersions were 0.93 and 1.10. Eleven BOSS object fibres and one sky fibre lacked coverage. All 13 SDSS-V white dwarfs sharing a field and night scored ≤2.17.
- **Mask dependence.** Vetoing any pixel ever flagged leaves insufficient data in 2000 and 2010. With the BOSS plate all-exposures mask, the 2010 score is 8.40. The strict DESI and SDSS-V 2022 scores are 7.36 and 8.83 before the displaced-window floor. Displaced tests never exceed 1.59, 2.84 and 4.09 for the three strong nights respectively.
- **The gas source is unresolved.** A nearby bright star looks unlikely. UKIDSS has only Y and J detections. CatWISE is 0.75″ away and the Legacy Surveys W1/W2 model reports substantial neighbouring flux. Those data share WISE photons. A stellar mass donor, magnetic atmosphere or chance alignment still merits targeted checks. Even the strongest interpretation here establishes neither a rocky composition nor current accretion.

A short observational note in *Research Notes of the AAS* could describe the repeat detection. A physical study would need higher resolution, time-resolved spectra, an atmosphere fit including metals, and a fuller treatment of magnetic and mass-transfer alternatives. No submission is planned.

## Retrospective classification and covariance check

The VizieR cone at 346.970576°, −0.035397° (5″) returns Kleinman’s DABZH: at 0.357″ and Kepler’s DBA at 0.13″. We matched the exact observing IDs in the report. The DESI catalogue lists DABZE. Extension 2 of the Sloan spectra gives CV, WDcooler and CV on MJDs 55478, 59847 and 60612. No first-identification claim follows from these labels.

For the 2010, 2021 and 2022 measurements the continuum correction raises the direct errors from 5.14, 4.36 and 4.68 Å to 5.84, 4.92 and 5.18 Å before extra floors. The fixed zero-signal test is unchanged. All six blue calcium checks are below 2σ individually. Over the three strong spectra, Δχ² against no emission is 181.49 but the three-component rival beats the ring by 0.29. The two strong nights outside selection favor a ring by only 3.14. We regard the repeated broad emission as established, calcium as probable and rotation as suggestive. The failed shape distinction needs spectropolarimetry or resolved velocity evolution.

**Retrospective hydrogen stress test.** A missing pixel can spuriously favor calcium if its contribution to Pa14 is treated as zero. We integrated the three Paschen windows over their exact common velocity support at ±650 km/s, measured from the hydrogen rest wavelengths. In 2021 that retains 87.1%. Compute (EW₁₃ + EW₁₅)/2 − EW₁₄ with signs positive for emission. Use the shared quotient-rule covariance from a baseline excluding ±27 Å around all four high Paschen lines, scaled by each epoch’s displaced-window factor. The errors describe measurement noise and continuum placement, without imposing the ring fit’s 2 Å absorption allowance. With linear through cubic baselines and half-widths of 550, 650 and 700 km/s, the deficits span 7.07–8.95, 7.02–8.74 and 5.01–6.16 Å on the three strong nights. An assumed 4 Å extra photospheric absorption specifically at Pa14 would reduce the nominal deficits on the two non-selection nights to about 1.7 and 2.0 error scales. No atmosphere model here excludes that possibility. This tests the same photons and does not multiply the profile evidence.
