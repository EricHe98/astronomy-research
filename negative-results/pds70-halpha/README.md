> **Why this stopped** — February missed the three-error threshold for a high state (2.39). The March visit recovered only 1 of 140 high-state trials.<br>
> Only contemporaneous archival line and continuum measurements could separate gas emission from reflected light in February 2025.

# PDS 70 c · Probable February excess, inconclusive evidence of continued brightening

Hubble saw a red spot beside a young star 367 light-years away. It fell within one camera pixel of the predicted position of the outer planet, **PDS 70 c**. When the telescope turned, the spot followed the sky better than a blemish fixed relative to the star on the camera. It ranked first among 29 directions in each of two disjoint groups of February images. These groups test different camera angles during the same observing run.

**Did the planet stay bright? Inconclusive.** Hot hydrogen can glow as gas falls onto a planet. Dust can also reflect the star’s light into the very same filter. A point source gives a brightness close to the 2024 high, but a wider patch fits better and the old low misses by only 2.39 combined errors. We required three. A week later Hubble had too little sensitivity to settle it. [Close et al. (2026)](https://doi.org/10.1117/12.3102677) report a 2024 peak and a return to dimmer hydrogen emission from 2025. Hubble’s filter also passes reflected light. A bright spot in that filter can coexist with a weaker hydrogen line. The inner planet b is lost in residual starlight in both 2025 epochs.

Why this matters for other searches — at c’s distance from the star, a point as bright as in 2024 cleared our amplitude threshold in 137 of 140 February trials. A point near the 2018 level did so in just 32. These are five variants at 28 overlapping locations. They show how a survey can miss a faint planet, without measuring how often planets brighten.

![Four Hubble search maps, fixed-position fluxes against the published high and low values, and a comparison of models fixed on the sky or detector. Only one March camera angle is available.](planets.png)

*Top, evenly sampled search directions in a ring from 120 to 260 milliarcseconds (mas). The colors show correlations with a small source after subtraction of the star, relative to other directions at each radius. They are neither flux nor Gaussian significance. North up, east left. Bottom left, signed flux before any recentering. Bottom right, larger is a better fit. Each model can move by up to 40 mas. “Fixed” means at constant offset from the star in detector pixels. The controls share pixels. [Numerical data](evidence.npz) · [Exposure ledger](ledger.csv)*

## What was known and what we measured

[Keppler et al. (2018)](https://doi.org/10.1051/0004-6361/201832957) found b. [Haffert et al. (2019)](https://doi.org/10.1038/s41550-019-0780-5) reported c and hydrogen emission from both planets. [Zhou et al. (2025)](https://arxiv.org/abs/2502.14024) established that c had brightened. Our contribution is a February 2025 measurement and a March sensitivity test in their wake. **Priority unresolved** for these observations. The Hubble programs explicitly targeted accretion.

Fluxes below are in 10⁻¹⁶ erg s⁻¹ cm⁻². Hubble F656N values assume a narrow Hα line at 656.3 nm. The 2018 MUSE spectrum subtracts the continuum. Hubble does not. Comparing them directly can therefore exaggerate a rise. The two reference bands in the figure test the original decision rule and are not interchangeable line measurements.

| Epoch and instrument | Prior b | Prior c | Our b | Our c |
|---|---:|---:|---:|---:|
| Jun 2018 · [VLT/MUSE, Hashimoto et al.](https://arxiv.org/abs/2003.07922) | 8.1 ± 0.3 | 3.1 ± 0.3 | — | Low reference |
| Feb–Jul 2020 · [HST, Zhou et al.](https://arxiv.org/abs/2104.13934) and [Sanghi et al.](https://arxiv.org/abs/2112.10777), c limit from Zhou et al. 2025 | 16.2 ± 2.2 and 17 ± 3 | <3.04 (95%) | 14.07 ± 3.74 | 2.17 ± 1.39 |
| Mar 2024 · [MagAO-X, Close et al.](https://doi.org/10.3847/1538-3881/ad8648) | 3.64 ± 0.87 | 4.78 ± 0.46 | — | Independent earlier detection |
| Apr–May 2024 · HST, Zhou et al. 2025 | 4.0 ± 3.7 | 7.3 ± 1.3 | 3.91 ± 4.07 | 5.88 ± 2.17 |
| 24–25 Feb 2025 · HST, eight visits | — | — | 13.64 ± 7.33¹ | **8.30 ± 2.15** |
| 4 Mar 2025 · HST, one visit | — | — | −10.08 ± 9.34¹ | 6.30 ± 5.89 |
| 2022–26 · [MagAO-X, Close et al., SPIE, 19 August 2026](https://doi.org/10.1117/12.3102677), abstract | Dimmed then brightened | Fainter again from 2025 | — | Exact overlap with February unknown |

¹ Raw coefficients only. The February b estimate sits just 0.48 angular noise scales above the local background. The negative March coefficient illustrates the size of the subtraction errors. Neither supports a b/c ratio. The comparisons in 2020 and 2024 reuse the published Hubble photons. The design used Zhou et al. (2025)’s 16.5 ± 2.0 for 2020 b. The earlier paper gives 16.2 ± 2.2 in its photometry section. We retain the fit made at each decision, then [track shifts](JOURNAL.md) when later images enter the stellar fit.

## Methods and decisive checks

We measured all 666 F656N exposures in 39 visits. The same stellar quality cuts rejected 72 exposures in three failed 2024 pointings. In our recorded commit sequence the 2020 and 2024 calibration precedes the February result, and the March forecast precedes the March result. The known benchmarks b and c ranked first in their respective full-ring searches. Method development knew both identities. See the [design and audit](JOURNAL.md) and [replay](REPRODUCE.md).

We modeled the star in the original detector pixels with a common light pattern and seven maps describing changes with epoch, focus and image shape. Each planet’s model followed the sky as the camera turned. We fitted both planets and the stellar patterns together, allowing each planet a different brightness per epoch. Rotating the pair by multiples of 10° tests spurious signals at the same radius. We excluded positions within 80 mas of either planet. The final error uses the largest of the formal error and scatter by visit, orientation, day or angle, then adds 10% for calibration and 15% for profile and position in quadrature.

* **Probable sky signal.** The February peak was 27 mas from c. All four rolls gave positive estimates. No comparison among 28 was as strong, even allowing the same 40 mas search. The descriptive rank floor is 1/29, or 2/29 allowing for both planets. The positions overlap. The two retrospective roll pairs also ranked c first separately, at 2.74 and 3.09 angular scales. Training the stellar pattern only on earlier years gives 2.90. These checks share an instrument.
* **Suggestive motion.** An orbiting spot fits better than a knot fixed relative to the star. Between the two bright epochs the expected shift is only 7.8 mas, a fifth of one detector pixel. With the same adjustment for position in both models and no light from c in 2020, the moving model’s advantage drops from 32 to 8 score units. Even a spot that follows the planet could be reflected light from its own dust.
* **Inconclusive origin.** For a point, the best sky fit improved the weighted score by 564 versus 485 for a detector feature. For a patch broadened by 94 mas the gains were 829 and 720. At fixed coordinates 11/140 artificial point trials gave as strong a preference for broadening. Fitting both together leaves no required positive point contribution. The ±2.15 uncertainty assumes the point model and cannot cover this ambiguity.
* **Inconclusive state.** February differs from the high by 0.40 and the low by 2.39 combined errors. Subtracting the median signal at other angles gives 7.68 ± 2.08 rather than 8.30 ± 2.15, just 2.18 errors above the MUSE value. In the fit through February the apparent rise over 2024 falls from 1.24 to 0.69 electrons/s (0.80 errors). The April and May 2024 camera angles also give markedly different values, so instrumental effects and variability can trade places. The March value lies 0.32 combined errors from the constant-flux prediction, but only **1/140** injected high signals cleared the March threshold. Agreement says little about persistence.

## Physical scale and strongest objection

| Quantity | Value or implication |
|---|---|
| Host | V1032 Cen, variable K5 star. [Gaia DR3](https://vizier.cds.unistra.fr/viz-bin/VizieR-5?-source=I/355/gaiadr3&Source=6110141563309613056) parallax 8.8975 ± 0.0191 mas, simple inverse 112.4 pc. |
| February b and c | Adopted sky separations 145 and 205 mas, or 16.3 and 23.0 au projected. Zhou et al. assumed 3.2 and 7.5 Jupiter masses and two Jupiter radii each. We do not measure masses. |
| February c under the point model | (6.89 ± 1.79) × 10⁻⁴ of the stellar aperture rate. Isotropic equivalent 4πd²F = (1.25 ± 0.33) × 10²⁷ erg/s before extinction or continuum correction. |
| Broader rival | Added Gaussian full width at half maximum ≈10.6 au. This is a test profile, not a measured physical diameter. |

**Could reflected light be this bright?** A perfect reflector scattering equally in all directions would need a radius of **1.78 ± 0.23 au** at the [adopted 34 au orbit](https://arxiv.org/abs/2507.21970). That dwarfs the planet and exceeds the ≲1.2 au radius of the [millimeter source measured by Benisty et al.](https://arxiv.org/abs/2108.07123). Yet fitting a smooth disk background brings the requirement down to 1.23 au. Small grains can extend farther. [Close et al., Fig. 9](https://arxiv.org/abs/2502.14038) saw a possible optical arc around c in 2024 with a deprojected radius near 3.5 au. A reflecting area that large could supply the full signal at roughly 26% efficiency if fully exposed to the star. Neither this size comparison nor the position isolates hydrogen emission.

Correlated starlight or disk structure could therefore produce a bright region without strong planetary Hα. Even the 2024 c benchmark, independently seen in line light, prefers the wider template here. A smooth angular background reduces February’s point coefficient by up to half. [Close et al., Table 3 and Fig. 12](https://arxiv.org/pdf/2502.14038#page=34) estimated that continuum made b’s Hubble flux 54% higher than its line alone. Applying the same illustrative factor 1/1.54 gives 5.39 ± 1.40 for c. There is no proof that c needs that correction. We cannot infer a gas supply rate. A new line image can test the mechanism. Only contemporaneous archival data could settle the February state directly.

## External Handoff

1. Yifan Zhou’s University of Virginia Hubble team could compare GO 17427 with its own stellar subtraction.
2. Laird Close’s MagAO-X team at the University of Arizona could compare the dates and fluxes behind the reported decline with Hubble’s 24–25 February window.
3. Sebastiaan Haffert’s MUSE collaborators could test for a spatially compact hydrogen line at the predicted orbit.
4. Obtain multiple orientations and simultaneous adjacent continuum at ≲30 mas resolution, targeting a line error below 1 flux unit.
5. A compact line moving with c supports planetary growth. Light spread over the disk or removed by continuum subtraction favors scattering.
