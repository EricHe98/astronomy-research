# Which star in HD 5980 keeps time every six hours?

## Design before retrieving light curves or images · 2026-12-29 UTC

I compared these projects with published parameters and archive metadata.

* **What kind of dead star powers MWC 148?** One gamma-ray binary, Gaia DR4 against [317-day spectroscopy](https://arxiv.org/abs/2411.12499), with PSR B1259−63 as a timed control and interferometry as a check. Roughly 0.1 mas against a 0.03 mas systematic stress. A [December deposit](https://doi.org/10.5281/zenodo.25157659) already targets this exact measurement.
* **Did the wind in WR 22 change?** Recover the [three BRITE eclipses](https://arxiv.org/abs/2111.09400) and compare the TESS inventory of eight sectors against X-ray absorbing columns. Only a few 80-day cycles. A tenth change in wind density gives several parts per thousand, similar to clumps and uncertainties in the companion's light.
* **Which star in HD 5980 makes the six-hour wave?** One unresolved Small Magellanic Cloud system. A pulsation riding on a moving star should arrive early and late according to that star's independently measured velocity. The unseen partner should have the opposite sign. An unrelated clock could stay still. Eight TESS sectors sample different parts of both orbits. This can test the proposed extra close pair, even without spatially resolving it. Choose this question.

### Prior information and sensitivity

[Sterken & Breysacher's oscillations, Hillier's tidal interpretation and the later eclipse argument](https://www.cambridge.org/core/journals/proceedings-of-the-international-astronomical-union/article/lowmetallicity-binary-black-hole-progenitor-prototype-hd-5980/AFA2194E3D6DCCB0BBD033713F8F7630) precede this project. [Kołaczek-Szymański et al. §3.1](https://arxiv.org/abs/2012.11559) measured 0.252527(15) d and considered a hidden binary at twice that period. VSX 236169 also records 0.505054 d as uncertain. A wave visible through both eclipses does not on its own identify the source. [Koenigsberger et al. 2014, Tables 6–7](https://doi.org/10.1088/0004-6256/148/4/62) supply independent spectroscopic templates.

| Source | Period (d) | Eccentricity | Periastron HJD | Expected projected light time |
|---|---:|---:|---:|---:|
| A / B | 19.2654 | 0.27 | 2451424.97 | 181 / 169 s, opposite signs, A in front at primary minimum |
| C | 96.56 | 0.815 | 2451183.40 | 208 s, ω = 252° |
| D | same | same | same | opposite C, scaled by C/D mass ratio |
| unrelated steady clock | — | — | — | zero |

For a 4 ppt sinusoid a 200 s shift produces up to 0.23 ppt in quadrature, twice or more for a light D. At 1–2 ppt quadrature scatter per cycle and roughly 600 useful cycles, ideal precision is 0.04–0.08 ppt. Wind noise, correlated phase changes and leakage of the 19-day waveform can cost much more. Check the sign against published receding velocities. Use the [phase modulation method](https://arxiv.org/abs/1404.5649) and [orbital delay curve](https://arxiv.org/abs/1504.05098). One picture should put the measured clock residuals against all predicted curves, and show where in the image the six-hour light comes from.

### Rules for calibration, discovery and validation

1. Before scoring the target, take TIC 160582982 in all 12 available S14–26 SPOC sectors. Recover a strong 4–70/day pulsation without a seed. Measure its phase in short pieces and search 20–160 d without supplying an orbital period. Require the strongest delay period within 5% and the projected time within 30% of [Dholakia et al. Table 2](https://arxiv.org/abs/2410.19729). Inject known positive and negative delays into a separate synthetic clock sampled through real gaps. Measure the full-search false-positive rate with shuffled blocks of phase residuals. A benchmark failure needs diagnosis before interpretation.
2. Develop on TESS sectors 1, 2, 28, 67, 68 only. Count failed sectors explicitly. Keep 94–96 untouched until recording a numerical forecast. Recover the eclipse spacing and six-hour wave without feeding the published answers to broad period searches. Use quality-zero images, local sky, a fixed small aperture and a larger-aperture check. Reference time is barycentric TDB. Compare the six-hour variable image with the eclipse image and nearby stars. Check unequal alternating cycles at twice the period.
3. Primary timing measurement outside eclipses (±0.08 cycle about primary, ±0.07 about phase 0.36, using 2443158.705 + 19.2654 E). Remove slow light changes simultaneously with the wave. Fit the fundamental in short segments (about two days) with harmonics for shape, and compare with a direct flux fit. Allow one phase per campaign (2018, 2020, 2023, 2025) and a common frequency. Test constant, signed A, B, C and reversed C (D, scale 1–5) templates. Test separate slopes, changes of aperture, harmonic and eclipse masks, alternative cycle counts, and ±2.5 d C periastron uncertainty. Compare fixed predictions before interpreting a free amplitude.
4. Calibrate on the target's residuals with whole multi-day blocks and injections of the competing delays. Require correct sign and gain over constant in both development and reserve, combined evidence beyond 99% of the best rival improvements in shuffled nulls and separation from alternative hosts robust to systematics for a host assignment. Inspect Gaia epoch photometry independently if available. Measure same-field spatial offsets even if timing fails. A localized contaminant or an unexpectedly stable limit deserves separate validation. Non-detection alone cannot prove a background source. If precision or repeatability fails, keep the physical identification open.

## Calibration before measuring HD 5980

The 193,793 quality-zero PDCSAP measurements of TIC 160582982 yielded a 36.03794/day mode. Its 143 phase measurements gave a blind 89.41 d sinusoidal peak, then an eccentric solution at 89.57 d, e = 0.545 and projected time 144.9 s versus 89.27 ± 0.05 d, 0.55 ± 0.01 and 145.7 ± 0.9 s. No larger sinusoidal peak in 2,048 random orders of three-segment blocks. This tests the benchmark alone. A noisy, two-harmonic artificial clock through those same time gaps returned −2.989, +0.009 and +1.008 for injected C-delay multipliers −3, 0 and +1. The derivatives of the A and B delay templates at HJD 2455510.521 give +363 and −124 km/s including the 111 km/s line zero, matching the signs and ordering of +386 and −142 in the 2014 paper's Table 3. Hence use ω = 314° for A and 134° for B.
