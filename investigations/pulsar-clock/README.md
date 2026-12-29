# J1912−4410 · Established change in the fundamental beat of a white dwarf pulsar

A white dwarf, the remnant of a dead star, turns once every **319.4 seconds**. Its companion moves a little farther round their orbit during each turn. It takes **326.6 seconds** for the same side of the white dwarf to face the companion again. The fundamental component of this rhythm, called the *beat*, was weak in July 2023. **By July 2025 it was about as strong as the spin pulse. By June 2026 it was weaker again.**

**Probable** — in 2025 the fundamental beat rivalled the spin pulse. TESS measured the change in one band. An independent ground survey saw the strong 2025 beat peaking at the same phase. A wave at twice the beat frequency was already present when the fundamental was weak.

**What survived.** The changing optical signal is established. Its physical origin remains unresolved. We noticed the TESS pattern while testing a different question. We [wrote down the prediction](JOURNAL.md#unexpected-optical-beat-change--independent-test-frozen-before-asas-sn) before checking ASAS-SN. The ground data support a change in beat amplitude, but the predicted change in the **ratio** is inconclusive there. Our original attempt to measure the long-term slowing of the star also failed. **Priority unresolved.**

![TESS beat and spin compared in three seasons, the separate ground detection against a sampling alias, 2014–26 history, two TESS pulse maps and the simultaneous XMM-Newton blue and X-ray test](pulsar-clock.png)

*Each pulse strength is the semiamplitude of its fundamental sinusoid, half the peak-to-trough swing. The ground points in B have other fitted waves removed. The two colours in C have different bandpasses. D shows the same sky pixels and scale for both waves. E compares two cameras over the same hours. F tests how much a prompt echo could change the balance.* [Numerical ledger](ledger.csv) · [Methods and checks](JOURNAL.md) · [Offline replay](REPRODUCE.md)

## What the measurements add

| Earlier work | What was known | Comparison here |
|---|---|---|
| [Pelisoli et al. 2023](https://arxiv.org/abs/2306.09272), Figs 2, 5 and supplementary Fig. 2 | Discovery. Optical spin and twice the beat, no clear beat fundamental. A possible flare. Their short-baseline spin estimate was 319.34903(8) s. | The fundamental is strong in 2025. The discovery frequency fits the later TESS data poorly. |
| [Schwope et al. 2023](https://arxiv.org/abs/2306.09732) and [Pelisoli et al. 2024](https://arxiv.org/abs/2311.05558) | X-rays around 319.4 s. Hubble had already seen the lower beat in far-UV light. | The **visible** beat changes even in the same TESS passband. No claim to discovering the beat itself. |
| [Woudt 2026, slides 23–25, timing by E. Meintjes](https://events.saao.ac.za/event/13/contributions/577/attachments/155/246/Woudt%20LowRes%20Transient%20and%20Compact%20Objects%20AfAS%202026.pdf) | Preliminary radio spin 5.32339227(5) min, period derivative (2.34 ± 0.64) × 10⁻¹² s/s. | The radio period supports the 319.404 s identification. The timing estimates need a common epoch for precision comparison. |
| [Hodge et al. (2026), MNRAS, 21 December](https://doi.org/10.1093/mnras/stag2455) · [arXiv v1](https://arxiv.org/abs/2611.34642v1) | Simulated equal-amplitude Gaussian spin and beat pulses to explain timing structure. We checked this in v1. | Here the measured fundamental beat amplitude changes between seasons. Its 2025 strength **probably** rivalled the spin. |
| [Meintjes et al., HEASA 061](https://doi.org/10.22323/1.514.0061) and [Minnie, Meintjes & Maritz, 062](https://doi.org/10.22323/1.514.0062) | MeerKAT radio spin near 319.404 s and an orbital-sampling caveat for the beat. A separate tentative Fermi-LAT signal near 320 s. | Neither measures the change in optical beat strength across TESS seasons. |

| TESS window | Used / available | Spin | Beat | Beat / spin | First / second half |
|---|---:|---:|---:|---:|---:|
| 1–25 Jul 2023 · S67 | 8,731 / 11,719 | 3.06 ± 0.15 | 0.55 ± 0.18 | **0.18 ± 0.07** | 0.27 / 0.13 |
| 29 Jun–24 Jul 2025 · S94 | 9,509 / 10,902 | 3.19 ± 0.18 | 3.60 ± 0.21 | **1.13 ± 0.15** | 1.28 / 0.98 |
| 18 May–13 Jun 2026 · S104 | 16,008 / 19,167 | 2.13 ± 0.04 | 0.75 ± 0.05 | **0.35 ± 0.10** | 0.40 / 0.30 |

Spin and beat are in extracted electrons/s with day-block errors. Throughput differs by aperture. Compare ratios across rows. Their uncertainty scale takes the largest of day and three-day deletion errors, half the split difference and extraction/model shifts. It is a sensitivity range. We cannot establish that the beat exceeded the spin. The weak S67 beat alone misses the four-frequency control threshold. The S94 ratio exceeds S67 and S104 by 0.949 and 0.775 against quadrature sensitivity scales 0.165 and 0.178. A separate joint fit adding twice the beat gives 1.77 ± 0.39, 3.20 ± 0.43 and 1.29 ± 0.10 electrons/s in S67, S94 and S104, conditional on exposure integration. S13 and S27 retain only 5–6% of the spin wave after exposure averaging.

**Could the beat just have slipped out of step?** A strong signal that changes its arrival time from day to day can nearly disappear when weeks are averaged together. We let each day find its own pulse phases. The beat-to-spin ratio of root-mean-square amplitudes still rose and fell, **0.34 → 1.11 → 0.39**. This retrospective check weakens the case for cancellation between days. It cannot rule out changes within a day.

### Independent check and strongest objection

The 200 s camera sampling can turn a 326.6 s wave into an apparent **516 s** wave. S94 alone fits both nearly equally well. We therefore tested each frequency on the ground, where exposures arrive at different intervals. Across 260 ASAS-SN g measurements in 74 observing days within ±60 days of the S94 midpoint, the beat peaks at **0.319 ± 0.025 cycles** against **0.318 ± 0.011** in TESS. The competing 516 s signal fits poorly. TESS’s 120 s data in 2026 also separate the two.

The **pre-specified unsigned flux comparison** gives +0.077 ± 0.017 mJy for 2025 against pooled 2023 and 2026 (day blocks, error rounded up). Fitting the comparison years separately gives +0.086 ± 0.017 against 2023 and +0.057 ± 0.024 mJy against 2026. The latter contrast alone falls short of three standard errors. The ground amplitude is 0.093 ± 0.013 mJy, 0.079 with subtraction and 0.073–0.104 omitting one camera. Projecting retrospectively along the TESS 2025 phase gives +0.080 ± 0.020 mJy allowing fortnight blocks. The projected ratio difference is only 1.84 ± 1.05. The 2023 ground spin is consistent with zero. Exact S94 overlap leaves 58 points and 0.059 ± 0.047 mJy. Daily aliases at ±1 cycle/day and possible orbital phase drift of 0.014–0.04 cycle limit comparisons.

**Exploratory brightness clue.** Across nine ASAS-SN g seasons the beat follows mean flux (Pearson r = 0.89, Spearman ρ = 0.90), while spin gives r = −0.14. In 2020, 2023, 2025 and 2026 the arithmetic mean went 0.28 → 0.15 → 0.20 → 0.14 mJy. The neighbour stayed at 0.29–0.31 mJy. Beat/mean spans 0.08–0.46. Changing brightness or accretion state could affect the beat. The small sample, shared photons and camera changes preclude a causal inference.

### Two cameras saw different pulses

On 18–19 September 2024, [XMM-Newton](https://xmm-tools.cosmos.esa.int/external/xmm_mission_plan/odf_pps/catstrip_4501_4600.shtml) watched this star in blue light and X-rays at the same time. **Which pulse stood out depended on the camera.** In blue light the beat was about 1.7 times the spin. In X-rays the spin stood out and the beat was too weak to establish separately. A change of season cannot explain a difference measured during the same hours.

| Matched intervals | Spin (counts/s) | Beat (counts/s) | Beat / spin | Ratio after flare cuts |
|---|---:|---:|---:|---:|
| Blue · Optical Monitor B | 0.438 ± 0.061 | 0.733 ± 0.049 | 1.68 ± 0.25 | 1.65 |
| X-rays · EPIC-pn | 0.0184 ± 0.0045 | 0.0030 ± 0.0046 | 0.16 ± 0.23 | 0.18 |

Compare ratios across cameras. Bars measure sensitivity to deleting groups of exposures together. The last column uses a fresh X-ray extraction during quiet intervals. Every blue exposure carries a quality warning, but counting raw photons reproduces the ordering. Particle flares make the early part inconclusive on its own.

**Probable** — the two bands are seeing more than a simple echo. A few seconds of extra travel time would barely change the balance of two rhythms this close in period. The measured difference exceeds the limit even allowing a full minute of spread in travel times in each band. This test assumes a stable response throughout the orbit. A beam sweeping across the companion, changing viewing angle or slower thermal response could evade it. One visit cannot locate the emission or date the change in the redder TESS band. [Test and alternatives](JOURNAL.md#simultaneous-blue-and-x-ray-pulses)

## Physical interpretation and method

| Quantity | Value and interpretation |
|---|---|
| Distance | 237 ± 5 pc, about 773 light-years, from the discovery paper. DR4 parallax 4.34 mas gives ~230 pc by direct inversion. |
| Stars | HST fit 11,485 ± 90 K and 0.59 ± 0.05 solar masses for the white dwarf, versus the earlier dynamical estimate of 1.2 ± 0.2. Companion roughly M4.5. Neither mass enters the pulse comparison. |
| Orbit and beat | Orbit 4.035 h. Subtract its frequency from the spin frequency to get 264.556 cycles/day. The opposite sideband lies near 276.45 cycles/day. |
| Light scale | The g beat corresponds to roughly 3–4 × 10³⁰ erg/s in isotropic-equivalent νLν at 480 nm and 237 pc. This is a modulation in one band, with extinction and anisotropy uncorrected. |

We fitted sines and cosines together at spin, spin minus one and two orbital frequencies, and spin plus one orbital frequency. Four slow orbital harmonics, camera/field offsets or six-hour TESS levels absorb slower changes. All waves use barycentric arrival times, with exposure averaging on the fast waves. We retained signed fluxes, including 18 negative measurements in the 2025 ground window. Whole days were the basic resampling unit.

**Could the companion simply reflect the same flash we see?** Changing only the brightness of a fixed pulse would give equal waves on either side of the spin frequency. In 2025 TESS measured 0.85 above and 3.60 e⁻/s below, a difference of 2.75 ± 0.31. For any mix of direct and reflected copies of that same flash, we estimate a minimum timing swing of **21 ± 2 seconds** either side of a central time. Even allowing **8 seconds** each way for light travel across the binary falls short. A model allowing the pulse time to change freely predicts eight of nine omitted observing blocks better. [Delay bound and assumptions](JOURNAL.md#can-a-moving-reflector-imitate-this-effect)

A rotating beam could still sweep across the companion at a different angle from the one we see. Accretion, changing emission geometry and a delayed response in plasma also remain viable. In a two-sinusoid illustration the changing mixture alone shifts the apparent peak by tens of seconds at many orbital phases. That matters for measuring spin loss from flash arrival times. It does not establish a bias in published pulse timings.

**Suggestive clue to the pulse shape.** A mirror-symmetric beat waveform puts its first two Fourier components in a specific phase relation. In 2026 they miss the nearest symmetric alignment by **0.200 ± 0.034 cycles of the faster wave**. The mismatch survives both halves of the observations. The 120 s sampling alone admits an almost equally good slower wave. The simultaneous 200 s images favor twice the beat, an internal check using overlapping photons. This retrospective test assumes that frequency identification. A changing mixture of pulses could mimic one asymmetric pulse. [Calculation and sampling check](JOURNAL.md#phase-and-pulse-shape).

## External Handoff

1. Ingrid Pelisoli and Callum Hodge at Warwick could compare the 27–28 June 2025 ULTRACAM runs with the start of S94.
2. Patrick Woudt and Emil Meintjes at Cape Town could supply a common-epoch MeerKAT radio spin prediction.
3. Axel Schwope’s XMM-Newton team could check the blue and X-ray pulse ratios in independent orbits with stable pointing.
4. Compare optical polarimetry, X-rays and both sidebands against simultaneous radio timing in different beat states.
5. A stable radio pulse alongside moving optical crests would favour changing emission geometry.
