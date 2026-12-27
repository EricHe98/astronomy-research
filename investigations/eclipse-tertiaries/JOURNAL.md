# Do the companions that delay eclipses also move the stars on the sky?

## Before fitting any new observations · 27 December 2026 UTC

These are the three opportunities considered using published results and archive metadata.

| Physical question and sample | Expected evidence and independent check | Decision |
|---|---|---|
| Is an unseen object delaying the eclipses of V Puppis and CY Arietis? Both binaries in [Xiao et al. 2026](https://doi.org/10.3847/1538-4357/ae314c) | The clock delay predicts a 3.7 mas orbit for CY Ari. An ordinary luminous companion should shrink that by ~0.3 mas and move the light during eclipses. Expect 0.05–0.15 mas transit scatter before systematics. V Pup is much brighter. A 5.47 yr companion gives ~8 mas, while newer 14 yr fits give ~11–15 mas with most of the short observed arc absorbed by proper motion. Allow 0.3–1 mas bright-star noise. Test with Gaia scans after the DR3 interval. Blind controls Gaia BH1 and BH2, partial orbit BH3. | Gaia confirms both have epoch astrometry and photometry. TESSCut lists 7 and 8 sectors respectively. Published timing series, competing claims and joint samples are available. Choose this one. |
| How heavy are the neutron stars that feed off hot stars? The joint X-ray pulsar and Be-star orbits in [the DR4 X-ray binary study](https://arxiv.org/abs/2612.34326) | X Per's 250 d X-ray pulses vs its 0.30 mas optical wobble, with 0.03–0.1 mas systematics as a planning range. Benchmark X Per and V725 Tau, check against pulse delays. | X Per's Gaia epochs are available, but a December preprint already combines the clocks and the sky for this star. |
| Can we weigh two dead stars together? The seven double-lined systems in [the new DR4 double-white-dwarf study](https://arxiv.org/abs/2612.36286) | Photocenter orbits of ~0.1–0.3 mas, formal scale errors 0.01–0.04 mas and sensitivity to flux cancellation. Recover L 870-2 and PG 1632+177. Compare against independent gravitational redshift differences and spectroscopy. | DR4 coverage documented in their Table and orbit plots. Already measured with this technique. |

### Frozen comparisons

Keep both stars regardless of archive fits or catalogue orbit flags. The question is whether *predicted motions* are present. An orbit alone cannot establish a black hole or a white dwarf. Gaia DR2 and DR3 mean positions and proper motions informed Xiao's fit. Explicitly separate scans later than JD 2457902.5 (after May 2017) from this overlap. Compare on later scans without adjusting the forecast on them. The earlier scans determine position, parallax and linear motion, with the proposed orbit included or omitted. Evaluate both per-visit and half-year losses. Keep the full-mission shape tests separate. The new scans share calibration and hardware.

| Prior | Period (d) | e | Reflex ω (deg) | Periastron JD−2400000 | Test |
|---|---:|---:|---:|---:|---|
| [Xiao et al. Table 3](https://arxiv.org/abs/2512.20087), CY Ari | 1974.5 | 0.526 | 85.6 | 58036 | K 7.87 km/s, i 85.6°, Ω 317°, parallax 3.052 mas. Compare dark vs 0.92 times the orbit. |
| [Xu et al. Table 5](https://doi.org/10.3847/1538-4357/ade152), CY Ari | 5.39 yr | 0.42 | 1.48 rad | 48207 | 1.22 AU projected, fit orientation. Check time and angle conventions. |
| Xiao et al., V Pup | 5126.08 | 0.4587 | 202.55 | 60860.6 | K 11.353 km/s, i 87.9°, Ω 4.6°, parallax 2.40 mas. |
| [Qian et al. 2008](https://arxiv.org/abs/0806.4944), V Pup | 5.47 yr | 0.45 | −63 | 28213 | 3.14 AU projected. Reject a *dark* reflex orbit only if even favorable phasing/orientation fails and injections show sensitivity. |
| [Li et al. Table 1](https://doi.org/10.3847/1538-4357/ae4de8), V Pup | 5200.4 + 15099 | 0.31, 0.60 | 200.6, 232.1 | 61365, 68204 | Test 4.04 and 4.94 AU projected. Vary unknown nodes and light. A short arc cannot determine the whole architecture. |

- Use [public joint samples](https://doi.org/10.5281/zenodo.17986248) where possible, including correlated orientations. Verify the sign, time system and scan convention against published BH3 astrometry before scoring. A timing orbit with unknown node needs an orientation fit and cannot count as a fixed forecast. Compare timing curves with updated eclipse times, distinguishing genuinely additional epochs from overlapping fits.
- Require Gaia-only recovery of [BH1](https://arxiv.org/abs/2209.06833) and [BH2](https://arxiv.org/abs/2302.07880) within 15% on a 100–3500 d blind search. Use [BH3](https://arxiv.org/abs/2404.10486) as the long-period geometry check. Use ≥12 neighboring comparison stars per brightness class without orbit screening, plus injections on the observed visits. Preserve confused cases. Use accepted astrometric-field CCDs aggregated by transit, repeat with broader masking and robust residuals. Estimate uncertainty at visit and half-year level and check deletion of dominant seasons.
- After forecast tests, fit the astrometry without timing to the extent the coverage permits. Profile over orientation, period, eccentricity and phase. Compare with no motion, acceleration, annual aliases and flux- or scan-dependent offsets. For CY Ari, measure the orbital term times inverse relative total flux using contemporary Gaia G. If light comes from the third body, eclipses should exaggerate its pull on the photocenter. Include a fixed contaminating light source, color dependence, geometric motion of the inner binary and spot-driven timing shifts as alternatives. Test a projected orbit inferred from timing alone, with uncertainties. Report any limit as conditional on the light and distance model.
- Treat an absolute forecast that misses as a failure even if a refit works. For a positive measurement seek Δχ² >25 vs the competing null and performance beyond real controls, with independent support in timing or later scans. Require evidence for the added physical effect itself before advocating a companion class. Use empirical floors and downgrade if sensitivity or coverage fails. No novelty claim without checking the evolving record. Keep both systems in one report if any survives.

### Additional timing holdout · frozen before extracting new light curves

The 360 published CY Ari minima end at BJD 2459498.71. MAST lists later coverage in sectors 58, 70, 71 and 85 and earlier overlap in 18, 42 and 43. TESS-SPOC light-curve product headers are available for all seven sectors (TIC 247003050). Use the earlier ones only for time-system and morphology calibration. Compare each later sector's primary and secondary midpoints to the published timing prediction with no free post-2021 timing zero point. Contrast with a secular quadratic from the earlier epochs alone and an orbit with timing fit independently of astrometry. Keep both signs of any alternating timing shift. A common delay should move both eclipses together. Allow for spot-dependent shapes, cadence integration, passband offsets and between-sector scatter. Use sectors, not each 0.38 d orbit, as the repeat unit. State failures and limit any extrapolation. V Pup's published timing record reaches sector 88, so its test is explicitly the new astrometry.

### Before measuring sectors 58, 70, 71 and 85

Gaia BH1/BH2 blind periods were 184.71 and 1308.66 d. BH3 gave the correct orientation and scale (0.991). The later Gaia forecasts improve in all six bins for V Pup, but CY Ari's published orientation fails in multiple bins. An exploratory CY Ari fit with Xu's timing elements shows a possible flux-dependent motion. This makes the shape of the independent delay curve particularly useful.

The overlapping TESS sectors show that Xu’s tabulated O−C is in heliocentric days. Subtracting 71, 68 and 67 s from BJD midpoints gives the corresponding scale. Adopt 69 s with 5 s systematic for subsequent TESS. Primary and secondary show different offsets, so average both, keeping the difference as a systematic. Use SAP, four-day blocks, separate symmetric eighth-order eclipse fits within ±0.15 cycles of the linear ephemeris integrated over each cadence. Compare ±0.11 and a free local linear tilt. PDCSAP is a check only (severe distortion in sector 18). Take sector medians, with ≥50 s scatter allowance plus half the eclipse difference and the fit-variant spread. No new zero point. Indicative predictions in seconds at approximate sector centers are below. The refitted timing-only model uses a 50 s individual and 45 s seasonal noise floor, with the season floor applied to each year's weighted mean.

| Sector | Xiao samples | Independent fit to published timings | Quadratic only |
|---|---:|---:|---:|
|58|899|804|−89|
|70|964|935|28|
|71|927|918|37|
|85|587|575|181|

The first two predictions share historical data and differ by less than plausible spot errors in most sectors. The test primarily distinguishes an orbital delay from the simple quadratic. No inference from counting adjacent eclipses as independent.

### Independent spectral test added after the astrometric fit, before opening RVS spectra

The flux-dependent orbit for CY Ari suggests ~5% third light at maximum, qualitatively consistent with the published Gaia VIMO solution (found on cross-check). The four additional TESS delays have the right sign but fall below the published forecast. Gaia flags the system as a suspected double-lined source throughout, with all 20 single-star velocities invalid. Do not use those velocities to establish an orbit.

A cool star could imprint *narrow* absorption on the rapidly rotating contact pair. Try the public barycentric [RVS transit spectra](https://gea.esac.esa.int/archive/documentation/GDR4/). The three Ca lines (vacuum ~849.80, 854.44, 866.45 nm) should shift together. The timing sign selects ω ≈92°, so the third star should follow −(1.4/0.67) times the binary's ~7.6 km/s outer velocity about an unknown systemic velocity. Compare with a stationary line, the reverse track and broad absorption only. Search ±150 km/s for the common zero point, accounting for that search in noise trials. Use a narrow instrumental profile (~12–20 km/s Gaussian σ), independent amplitudes by line as a diagnostic, and check injected recovery on the real spectra. Adjacent pixels and lines share a spectrum. Require stable evidence across transits, a control-calibrated peak and discrimination from stationary or inner-binary lines to assign a velocity to the companion. A miss at poor sensitivity cannot exclude a cool star.
