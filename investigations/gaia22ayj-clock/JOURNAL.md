# Can a magnetic white dwarf keep slowing at the same rate?

## Before light curves · 27 December 2026 UTC

The maintainer authorized autonomous selection in this session. One target, one primary test. Only literature, archive documentation, identifiers, footprints and coverage counts have been consulted. No light curves, individual measurements, pulse phases or pixels have been opened for this study.

### Opportunities considered

- **Gaia22ayj.** Did the slow-down of this flashing white dwarf already operate four years earlier? [Kato](https://arxiv.org/abs/2203.13975) found a double wave. [Rodriguez et al. §4.7](https://doi.org/10.1088/1538-3873/adb0f1) used 2018–24 timing. ZTF DR24 lists 145 g and 339 r measurements. Gaia DR4 lists 803 G CCD measurements in 39 visibility periods. Fit ZTF first, challenge with Gaia. Calibrate on ZTF J0538+1953, J1539+5027 and J0651. A persistent drift would extend the interval over which angular momentum loss needs explaining.
- **RX J2133.7+5107.** Is gas still accelerating this white dwarf unusually fast? [Breus et al.](https://arxiv.org/abs/2501.01940) give 570.811470 s and a 148,300-year spin-up scale. One year implies a 107 s displacement from a tangent, against possible tens-of-seconds spot motion. Test TESS phases against ZTF and the ground-based maxima, with FO Aqr and BG CMi as benchmarks. MAST lists eight sectors ending at 84, largely overlapping the ground campaign. Little new temporal leverage.
- **Gaia14aae.** Are two remnants drifting apart as one feeds the other? Compare Gaia epochs and TESS eclipse times against published high-speed timing, benchmarking on YZ LMi and J0651. [The recent study](https://arxiv.org/abs/2604.06460) already reaches 2024. A derivative of 10⁻¹³ s/s yields only 1.7 s in a decade from a tangent. Gaia has 595 G CCD samples, but few eclipses, and even the short full frames in the 39 TESS footprints integrate for 200 s. Disk asymmetry could dominate seconds of timing. Defer.

### Primary experiment and limits

Gaia22ayj = ZTF19aagmvuk = Gaia DR3/4 5697000580270393088 at 126.360534°, −22.536761°. Kato's 0.00649910257 d and the published optical period derivative +2.89 ± 0.12 × 10⁻¹² s/s are inputs, never discoveries here. A steady and a slowing pulse train tangent in 2021 diverge by about 92 s at six years (½ Pdot Δt²/P). The dominant half-period repeats every 281 s. A drift of 0.05 full cycle from spot geometry or color would mimic 28 s. The timing origin and mean frequency must be fit separately under both hypotheses, so 92 s is a sizing estimate only. The picture is a season-by-season arrival-time plot with steady and changing forecasts, predictive bands and the earlier Gaia measurements.

1. **Calibration.** On independent ZTF DR24 light curves search 4–20 min without supplying benchmark periods to the solver. Include the fundamental and first harmonic and report factor-two confusion separately. Require at least two of the three controls recovered within 0.1% including a documented harmonic, and at least one at the full period. Use night-preserving random phases for chance coherence and injections of asymmetric double pulses into real cadence with steady, slowing and shifting-profile alternatives. Require recovery of the correct sign on at least 80% of eligible high-contrast slowing injections, and measure false selections under steady and changing shapes. If inadequate, report limitations before any new interpretation.
2. **Training.** Use all usable public ZTF DR24 observations within 2″. Identify field and band offsets, flags, saturation, cadence and missing detections. Use unflagged positive-error points. Separate the 2022 eruption, excluding 1 March–7 April 2022 UTC from primary fits given discrepant calendar descriptions. Show the actual bright dates and sensitivity to exclusion. Work in barycentric TDB with exposure integration. Compare steady, published-rate and free quadratic timing over ±0.02 s around Kato's period at MJD 59000 and ±15 × 10⁻¹² s/s. Check competing cycle counts and daily aliases. Fit a two-harmonic waveform with band-dependent levels and amplitudes. Vary harmonics, color phases and season dependence. Report ZTF-only leverage honestly.
3. **Withheld test.** Commit ZTF-cohort fits and uncertainty forecasts before retrieving Gaia epochs. Gaia was plotted previously and is independent of the ZTF timing fit. The pre-2018 observations extend its time baseline. Allow a common G phase offset and waveform fitted on the 2018 onward overlap only. If poorly constrained, marginalize or profile offset equally for all clocks and limit the claim. Score earlier visits as whole groups. Primary contrast is held-out weighted residual improvement for the published rate over steady, with clock and shape uncertainties propagated for both. Require positive improvement robust to each early observing-season deletion, beating 99% of at least 1,000 phase scrambles and a steady-clock injection false-selection fraction below 5%. A failed gate does not disprove a signal. No switching harmonic, epoch or test set after seeing Gaia without labelling it retrospective.
4. **Interpretation.** Check residuals, blends, amplitude and pulse shape, orbital sidebands, the eruption and phase jumps before attributing drift to torque. Use observing seasons for uncertainty and independent visits for Gaia. Report whether the data exclude simple clocks and what changes physically if the modulation tracks spin. No claim of a uniquely determined spin torque from timing alone. Check complete priority and variability history before any novelty claim. Keep outcomes and stopping reasons even on failure.

### Implementation choices before target fitting

Blind control scan 72–360 cycles/day. Rank distinct local maxima of summed normalized Lomb–Scargle power at the fundamental and twice that frequency, on a six-sample grid per inverse baseline. Center each object ID by its median and use catalogue magnitude errors plus 0.06 mag in quadrature for this ranking. Recovery includes the full period when both harmonics are present. No injected waveform or known timing solution guides this scan. It tests clock identification, not a derivative.

Use magnitude fits as primary, with a 0.15 mag floor for profile variability. Compare flux and a larger floor. Retain all qualified bands and allow independent harmonic coefficients per band. The training search centers on 561.522462048 s and includes a free quadratic term in phase. Test each shortlisted alias with exact exposure attenuation of its harmonics. Compare fitted periods at the same epoch, never an arbitrary catalogue epoch. Use integer UTC nights offset by half a day for ZTF groups, July–June seasons for deletions and light travel time to the Solar System barycenter. Calibrate timing with the actual timestamps and uncertainties before inspecting the target fit. Any use of later Gaia results to change these rules will be marked retrospective.

### Control results and archive accounting

No period supplied to the finder. The highest joint peak returned the full period in all three cases. The observations span 2018–25. The values locate a peak in a stationary grid and do not estimate period errors or claim spin evolution.

| Binary | Reference | Accepted / returned | Highest period, s | Next period, s |
|---|---|---:|---:|---:|
| ZTF J0538+1953 | [Burdge et al.](https://doi.org/10.3847/1538-4357/abc261), 14.44 min | 674/803 | 866.603 | 433.301 |
| ZTF J1539+5027 | [Burdge et al.](https://arxiv.org/abs/1907.11291), 6.91 min | 1,601/1,652 | 414.790 | 829.581 |
| J0651 | [Hermes et al.](https://arxiv.org/abs/1208.5051), 12.75 min | 1,340/1,475 | 765.203 | 382.602 |

A preliminary pass treated the downloaded MJD as midpoint. Its heliocentric time was early by exactly half an integration (10–150 s), despite the [general timestamp note](https://irsa.ipac.caltech.edu/data/ZTF/docs/ztf_extended_cautionary_notes.pdf). This was caught before the target fit. Adding half the actual integration brings the computed heliocentric times within 0.016 s of the HJD column on all 3,615 control rows. The top periods were unchanged at the printed precision. The corrected convention must pass the same check per target.

The pre-screen counted all catalogue observations. IRSA DR24 nobsrel gives 87 g and 307 r released points, of which 80 and 279 respectively pass catflags = 0, matching ngoodobsrel. The remaining 90 catalogue points are outside the public time series. All 359 good timestamps pass the HJD check to 0.003 s. These counts precede the eruption exclusion. Gaia epoch data remain unopened.

### Synthetic clock recovery before inspecting the target timing solution

The March–early April 2022 cut removes three observations, leaving 356 measurements. Using those times, bands, uncertainties and nightly groups, inject two unequal Gaussian pulses in linear flux and integrate over each exposure. Fit two harmonics in magnitudes. Each of three arms uses 256 realizations with free phases, colors, independent scatter and 0.07 mag nightly noise. The full grid resolves 0.05 ms and 0.5 × 10⁻¹² s/s plus the published value. Seed 8431.

| Simulated underlying clock | Positive best grid derivative | Published rate beats steady | Gain >20 |
|---|---:|---:|---:|
| Constant, stable shape | 64 | 0 | 0 |
| Published slowdown, stable shape | 256 | 256 | 256 |
| Constant, shifting spots | 101 | 57 | 55 |

The last arm deliberately shifts both peaks by a common Gaussian 0.035 cycle rms each season and varies their ratio. It can readily fool a timing-only interpretation. A successful forecast would support a coherent optical clock over the extended baseline. Inferring a secular spin torque additionally requires the profile and season checks. This calibration assumes complete observations at the retained cadence. It does not simulate phase-dependent loss at the detection limit. Gain >20 is a scale diagnostic, not the reserved Gaia gate.
