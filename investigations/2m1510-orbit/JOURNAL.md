# 2M1510 AB · research record

## Decision before opening spectra · 2026-12-27 UTC

Could a planet be twisting the orbit of two brown dwarfs? First test whether their **motion** can reproduce when one hides the other. This is one known system with two incompatible published clocks, not a blind planet search. No claim to discovering the disagreement. The new question is whether measuring line separation directly on the spectra resolves it and what that leaves of the dynamical evidence.

| Option and physical payoff | Public coverage, benchmark and deciding evidence | Leverage |
|---|---|---|
| 2MASS J15104786−2818174 · relative orbit, total mass and apsidal motion | All ESO UVES red products at the pair, 2017–23. Recover Triaud's known double lines without providing phases to the extraction. Test a later season, Keck infrared velocities and the SPECULOOS/TESS eclipse clock. | A 0.009713 d period difference accumulates to ~1 day over 100 turns. Several km/s on steep sections against a planning allowance of 1 km/s for line blending. Much smaller precession signal (~0.57° in six years, order 0.3 km/s), potentially inaccessible. |
| WASP-4 · does an outer planet mimic orbital decay? | All DR4 epoch positions against HARPS and transits. Recover ε Indi A b's acceleration and WASP-4 b's 1.34 d velocity signal first. | [Harre et al.](https://arxiv.org/abs/2611.16782) already model the 2024–25 HARPS baseline and predict typically only ~2 times the Gaia acceleration error for the outer orbit. |
| TVLM 513-46546 · does the radio planet pull the star in visible light? | DR4 epoch astrometry available for 1262763648230973440. Benchmark DE0823−49, test the independent [VLBA 221 d solution](https://arxiv.org/abs/2008.01595). | 0.145 mas signal vs 0.136 mas DR3 parallax error (a scale proxy only), plus red-star calibration and radio activity. Weak single-target discriminator. |

Choose 2M1510. Coverage is from ESO ObsCore, MAST sector and ESA source metadata. Literature and published RV tables, including 2023 values, have been seen. Only the new extractions are withheld. Historical names Aab and B denote the close pair and wide companion, now AB and C.

| Prior | Period (d) | Other information |
|---|---:|---|
| [Triaud et al. 2020](https://arxiv.org/abs/2001.07175) | 20.9022 | e ~0.31, two ~0.038 solar masses, Keck Table S2 |
| [Baycroft et al. 2025](https://doi.org/10.1126/sciadv.adu0627) | 20.907495 ± 0.000088 | e 0.36035, −343 ± 126 arcsec/yr, indirect polar planet inference |
| [Millward & Kunovac 2025](https://arxiv.org/abs/2510.14801) | 20.897782 ± 0.000036 | eclipse at BJD TDB 2457961.53520 ± 0.00026, i 88.466°, report time inconsistencies and failure to reconcile published velocities |

## Frozen experiment

1. Account for every red spectrum (ObsCore 227.687–227.712°, −28.317 to −28.292°, UVES spectrum ending beyond 900 nm). Check raw associations, target coordinates and UTC midpoint to BJD TDB. Only unambiguous close-pair data in primary fit. Check the wide component separately if available. Use 2017–19 to develop and calibrate. Do not open 2023 extracted spectra until numeric predictions and measurement rules are committed.
2. Measure the absolute separation of the two copies of the late-M spectrum without using timing, period, published RVs or component labels. Use common red absorption bands away from strong tellurics, split wavelengths to gauge scatter. Retain unresolved epochs with uncertainty or bounds. Blind benchmark against the known early double lines, test empirical single-star controls and inject unequal components with noise, width and separation changes. Require typical errors below 2 km/s on resolved pairs (>15 km/s) and report false splitting and missed pairs. Use at least a 1 km/s night floor for the primary prediction test, enlarged for poorer recovery. Check sensitivity to unresolved blends, extraction band, and dropping each night.
3. Predict unsigned velocity differences for each 2023 exposure from earlier spectra at **each** fixed period, refitting phase, eccentricity, orientation and amplitude equivalently. Compare also the published precessing solution, a fully eclipse-anchored fit, and a free-period search including alias checks. Compare night-block squared residuals, including shared forecast uncertainty. Require held-out Δχ² > 9, winner stable to single-night deletion and credible absolute fit (night RMS < twice the adopted typical error) before preferring a clock. Report the gap even if these criteria fail. Calibrate with night randomization. A same-instrument prediction cannot by itself settle a physical interpretation.
4. Compare the spectra-only orbit with eclipse timing and independent Keck velocities. Check periastron vs eclipse cycle definitions, apsidal drift, possible timing errors, unequal spectra and mass implications. No planet inference from a period discrepancy. Require a ≥3σ drift robust to season, blending, clock and error choices even to suggest nonzero precession. Withhold priority until literature and catalog checks. Report retrospective changes separately.
