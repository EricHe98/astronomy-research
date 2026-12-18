# Inconclusive — Can we tell whether a second black hole is feeding in CID-42?

**Maintainer’s brief · Inconclusive · 18 December 2026 · Feasibility record**

A merging galaxy has two bright centres. The southeast one contains a known active black hole. A change in light from the northwest centre could point to another one. The problem is how little of that light might come from the black hole.

We worked out a concrete example from published measurements. Suppose a hidden source shines through at 5% of the known source’s brightness, then changes by a tenth. The light from surrounding stars is strong enough that a half-percent mismatch between images could imitate **more than that whole change**. This held for three aperture sizes. We stopped before comparing the target brightnesses. There is no evidence here for or against a second black hole.

**The main objection** is that a good subtraction may calibrate the images much more accurately. Our calculation sets a requirement. It does not measure the accuracy these images actually achieve. An expert would want other galaxy centres in the same exposures to demonstrate that precision. Next in importance is the single later exposure per Webb date, which makes it hard to tell a tiny change in the shape of a star’s image from a real change in light. Even a genuine flare could have another cause, such as a supernova. A spectrum isolating the northwest centre would help decide.

![Schematic of the two nuclei and the predicted residuals from scale, image width and centring errors relative to a weak change in the northwest nucleus.](feasibility.png)

## Specialist report

### Prior work and comparison

| Prior source | Earlier constraint | This calculation |
|---|---|---|
| [Civano et al.](https://arxiv.org/abs/1205.0815) and [Blecha et al.](https://arxiv.org/abs/1205.6202) | X-rays concentrate in the southeast (SE). The northwest (NW) 3σ limit is about 4% of the total X-ray flux | No conversion of this limit to optical or infrared flux. The 5% case is a design assumption |
| [Li, Zhuang & Shen, Model A](https://arxiv.org/abs/2307.05852) | Webb F115W SE point source 21.28, SE bulge 20.19, NW bulge 19.49 AB mag, each ±0.01 formal | 11.17, 30.48 and 58.08 µJy integrated. Modelled NW aperture gives 18.66 µJy in equivalent point-source units after local background subtraction |
| [Li et al., same work](https://arxiv.org/abs/2307.05852) | Stellar bulges around both nuclei disfavor a recoiling SE black hole. NW activity remains uncertain | A change confined to SE would not distinguish a dual system. No measured NW change or upper limit |
| [Alard & Lupton](https://arxiv.org/abs/astro-ph/9712287) | Match the image responses before differencing | Required control of residual scale and width estimated below. No fitted kernel or difference image |
| [MacLeod et al.](https://arxiv.org/abs/1004.0276) | Variability depends on source properties, wavelength and elapsed time | 5%, 10% and 20% hypothetical changes, without a probability distribution for this object |

### Physical parameters

| Quantity | Adopted value | Basis and limitation |
|---|---:|---|
| Redshift and projected separation | 0.359 and 0.495″ = 2.46 kpc, about 8,000 light years | Prior imaging and spectroscopy. The three-dimensional distance is unknown |
| Stellar bulge mass, SE and NW | (1.0 ± 0.2) × 10¹⁰ and (7.1 ± 0.6) × 10⁹ solar masses | Li et al. stellar population fits. These are stellar masses, with additional model uncertainty |
| F115W half-light radii | 0.44 ± 0.01 and 0.41 ± 0.01 kpc | SE and NW, about 0.089″ and 0.083″. Assumed circular profiles |
| F115W Sérsic indices | 2.37 ± 0.04 and 2.47 ± 0.02 | Model A central concentration. Formal errors exclude host-model choices |
| Observer and rest-frame interval | 737 and 757 days observed, about 542 and 557 days in the galaxy | April 2023 to April and May 2025, divided by 1 + redshift. Both pairs share the earlier date |
| Assumed NW variable light | 0.558 µJy compact source, changing by 0.0558 µJy | Example at 5% of SE with 10% variability. The NW point-source flux is unknown |

### Methods

[Original plan and detector correction](PLAN.md) · [Selection and tolerances](SELECTION.md) · [Input inventory](inventory.json) · [Webb header audit](coverage.json)

The archive region query returned four F115W mosaics. The 10 April 2023 mosaic misses the target. On 21 April 2025 a coverage-only check showed 88% valid central area. Inspecting headers across all eight short-wave detectors in each of eleven exposures left four on 15 April 2023, one on 21 April 2025 and one on 11 May 2025. Five missed the centre. The first comparison would use two early frames on A2 and A4 against one on A1. The other would use the remaining A2 and A4 frames against one on B2. Later clearances are 38.33 and 37.96 pixels. STScI describes [F115W undersampling](https://jwst-docs.stsci.edu/jwst-near-infrared-camera/nircam-observing-strategies/nircam-imaging-recommended-strategies). The three detector choices on different dates cannot supply a contemporaneous dither set.

The initial Roman footprint screen found 52 exposures. The [two-band selection](inventory.py) kept 34 in F062 and F158 for repeated comparisons, excluding the other 18 from this design. Of the 34, 16 on WFI10 in October and November were cached. The December reserve contains 18 including WFI02, 03, 08, 09, 10 and 11. The metadata-only stop leaves **zero measured brightness differences** across the six Webb and 34 Roman opportunities. Extra exposures could improve empirical calibration, but no Roman date repeats the same 2023–25 variation.

Use the published magnitudes and Fν(µJy) = 3.631 × 10⁹ × 10^(−0.4m). The [calculation](feasibility.py) integrates two circular Sérsic profiles and an SE point source through a Gaussian point spread function. It omits disks, tidal features, diffraction structure and pixel-phase response. The primary template is F115W. Hubble F606W and Webb F150W parameters serve as approximate colours for F062 and F158, respectively. Adopt a [Webb empirical width](https://jwst-docs.stsci.edu/jwst-near-infrared-camera/nircam-performance/nircam-point-spread-functions) of 0.040″ and [Roman design widths](https://roman.gsfc.nasa.gov/science/WFI_Technical.html) of 0.058″ and 0.128″, adding pixel variance of 0.110²/12 arcsec² to the Roman Gaussian. These proxies do not reproduce individual exposures.

At each centre sum the light inside a radius of 0.062″ for Webb or 0.165″ for Roman and subtract the mean background in the annulus from 1.5 to 2 times that radius. Divide by the nominal response to an equal-centred point source. Integrate the offset Gaussian over each disk using the noncentral χ² distribution with two degrees of freedom. Average over the host flux distribution by quadrature in enclosed light and azimuth. Doubling both orders from 96 to 192 changes any perturbation by less than 0.000051 µJy. This checks numerical integration only.

### Error budget and stopping rule

Absolute point-source-equivalent changes in µJy at the NW position, one perturbation at a time. The table uses the larger of the two signs for width and position. The ratio of incident compact light to SE is fixed at 5% here.

| Band | Hypothetical 10% change | Scale +0.5% | Width ±1% | Shift ±0.03 pixel | Maximum relative scale error if it consumed the whole five-error budget |
|---|---:|---:|---:|---:|---:|
| F115W | 0.0558 | 0.0933 | 0.0309 | 0.00234 | 0.060% |
| F062 proxy | 0.0630 | 0.1201 | 0.0241 | 0.00913 | 0.052% |
| F158 proxy | 0.0778 | 0.2262 | 0.1750 | 0.04824 | 0.034% |

For Webb, varying the radius by ±25% gives a 0.066–0.118 µJy false change at 0.5% scale mismatch. The allowable differential scale error spans **0.048–0.084%**. The nominal 1% width perturbation also exceeds the 0.0112 µJy allowance for a five-error detection. These are tolerances. Neither the perturbations nor the [absolute calibration specifications](https://jwst-docs.stsci.edu/jwst-calibration-status/nircam-calibration-status/nircam-imaging-calibration-status) are measurements of differential errors in this field. No statistical error bar, detection probability or limit can be obtained by combining these scenarios in quadrature.

The [252 response rows](profile_effects.csv) include both locations, the baselines and all scale, width and shift choices. The [135 signal cases](variability_grid.csv) include 1–20% NW fractions and an SE comparison. In F115W the most favourable NW case, a 20% change in a source 20% as bright as SE, gives 0.447 µJy. The 10% SE change alone gives 1.117 µJy. The failure at the weak reference case cannot exclude much stronger variability.

### Adversarial assessment and reopening

A joint fit to the actual stellar profiles and full host could outperform simple apertures. This comparison therefore stops the proposed weak-source test, with no claim that the data are intrinsically unusable. Reopen with independent control galaxies of similar central concentration and detector placement, a measured differential error well below 0.011 µJy, sufficient dithers, or compelling independent evidence for a brighter variable nucleus. Demand recovery at both locations, including the nulls. A repeated compact NW detection, with spectroscopy addressing star formation and transients, could support an *Astrophysical Journal* study. The present calculation is a research record.

### Reproduction

Run from the repository root with Python 3.12 and the [pinned packages](../../requirements.lock). All inputs are transcribed in the script from the cited table. Both commands are offline and require no target image files.

```sh
python investigations/cid42/feasibility.py --check --convergence
python investigations/cid42/illustrate.py
```

[Journal](JOURNAL.md) · [Original archive selection](inventory.py) · [Per-exposure coverage](exposures.py) · [Credits](../../CREDITS.md)
