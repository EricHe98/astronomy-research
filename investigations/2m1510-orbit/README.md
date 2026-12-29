# 2M1510 AB · The brown dwarfs’ motion agrees with their eclipses

**Established for the two proposed clocks.** Every three weeks, one of these two young brown dwarfs partly covers the other. Astronomers watching the eclipses and astronomers measuring the pair’s motion had reported periods just 14 minutes apart. After six years, that small difference puts the stars about a day apart in their predicted orbit.

We went back to the spectra. **The eclipse period predicted the motion more accurately on all ten nights held aside in 2023.** The root-mean-square error in velocity separation was **0.41 km/s** versus **5.44 km/s** for the longer period. The independent clock check is the light curve. The spectra-only period lies 0.09σ from the eclipse period and predicts the eclipse −0.50 ± 1.47 h from the observed time. Keck checks amplitude and shape inside the training span (0.41 km/s RMS).

**The remeasured velocity separations give no evidence for the proposed polar planet.** They also lack the precision to rule it out. A slow turn of the orbit inspired the proposal of a planet circling over the brown dwarfs’ poles. These measurements can distinguish the two periods easily but cannot distinguish that slow turn from no turn. The pair’s mass also depends on how much light comes from other sources.

[Triaud et al.](https://doi.org/10.1038/s41550-020-1018-2) discovered the eclipsing pair. [Millward & Kunovac](https://arxiv.org/abs/2510.14801) measured the shorter period and diagnosed the mixed MJD/BJD dates. We find discrepancies up to 21.75 km/s in the velocity separations themselves and four rows matching the wide star’s `S1510B` exposures. **Priority unresolved** because the SIMBAD history could not be retrieved.

![The two peaks in a 2019 spectrum, competing predictions on ten later nights, Keck’s independent velocity check and the weak sensitivity to orbital turning](orbit.png)

**How to read the evidence.** In A the two peaks show the shifts needed to match the absorption lines of each brown dwarf. The dashed comparison keeps the published separation but can re-center by ±18 km/s. This largest discrepancy, ESO `ADP.2020-06-08T15:46:54.581`, points 3.14″ from AB and 3.68″ from C. At 24.86 km/s it narrowly misses the 25 km/s screen. A separate fit gives negative central-template coefficients (−11% to −4%), offering no evidence of a third peak. B shows every later night. The squares and triangles are forecasts made before extracting those spectra. In C the sign tracks which set of lines is redder. In D both proposed rates sit near the bottom of a broad curve. The [research record](JOURNAL.md) includes the failed randomization diagnostic.

## What changes

These two brown dwarfs are young enough to test how rapidly objects below the hydrogen-burning limit cool and shrink. **Probable** — the change from 69.5 to 77.3 ± 2.1 Jupiter masses restores Triaud’s mass scale, conditional on two matching spectral templates. Template mismatch may bias the separation. The period result is stronger than the mass revision. A third source contributing similar absorption lines could bias the mass appreciably.

| Source | Period in days | Eccentricity | Combined mass in Jupiter masses | What it measures |
|---|---:|---:|---:|---|
| [Triaud et al. 2020](https://arxiv.org/abs/2001.07175), Tables 1, S1–S2 | 20.9022 (+0.0059/−0.0056) | 0.309 ± 0.022 | 79.3 | Discovery orbit, spectroscopy and one eclipse |
| [Baycroft et al. 2025](https://doi.org/10.1126/sciadv.adu0627), Tables 1–3 | 20.907495 ± 0.000088 | 0.36035 ± 0.00051 | 69.5 | Precessing spectroscopic fit, −343 ± 126 arcsec/yr |
| [Millward & Kunovac 2025](https://doi.org/10.1093/mnrasl/slaf111), Table 1 and §5.2 | 20.897782 ± 0.000036 | Fixed at 0.309 | — | SPECULOOS and TESS eclipses. Retiming published velocities left a poor fit |
| This work, VLT/UVES alone | **20.89785 ± 0.00074** | **0.315 ± 0.007** | **77.3 ± 2.1** conditional on two spectra | Consistent timing and fresh line separations, constant orbit |

| Physical quantity | Value and assumption |
|---|---|
| Distance | About 118 light-years from Gaia DR4 parallax 27.600 ± 0.075 mas (DR3 gave 119 light-years) |
| Inclination and sum of radii | 88.466 ± 0.030° and 0.3145 ± 0.0057 solar radii from the eclipse fit, with geometry assumptions in that paper |
| Relative velocity semi-amplitude | 34.14 ± 0.32 km/s |
| Relative semimajor axis | 0.06227 ± 0.00056 AU, about 9.3 million km |
| Periastron direction | 268.9 ± 2.8° in the primary convention. Exchanging labels changes it by 180° |
| Combined dynamical mass | About 0.074 solar masses from the period, eccentricity, inclination and **cube** of the relative velocity amplitude. Absolute separation alone gives no mass ratio |

## Methods and decisive checks

**Measurement.** Use all 32 public UVES red spectra of the pair, covering 29 nights. Two additional coadds point to the wide companion. Convert exposure midpoints from UTC to BJD TDB. Measure how far apart two shifted copies of Wolf 359 best match five absorption bands. The same wavelength zero-point shift moves both copies together. No period, predicted velocity or component ordering enters the extraction. On injected spectra, 283 of 285 pairs with 16–36 km/s separation cleared 15 km/s and no single among 57 simulations did. These reuse 19 backgrounds. Adopt a conservative 1 km/s error per night, increased to 5 km/s below 15 km/s.

**Forecast.** Fit the first 19 spectra separately at each proposed period with the same free phase, eccentricity, periastron direction and amplitude. Both forecasts here are non-precessing so that only the period choice differs. The [numerical forecasts](https://github.com/EricHe98/astronomy-research/commit/66b82cdffd74f4411641fb70b0af067ef0561a0c) were committed before the [13 later measurements](https://github.com/EricHe98/astronomy-research/commit/1e6d38911608188dbded0bf7a4d11d15bc9666db). The published velocities were already known. The later data change season and spectrograph setting but share a telescope and reduction family.

| 2023 comparison | Short period | Long period |
|---|---:|---:|
| Ten night means, forecast χ² including shared parameter error | 0.35 | 134.77 |
| Seven nights above the blend threshold | 0.29 | 132.19 |
| RMS on those seven nights, km/s | 0.21 | 5.06 |

The small winning χ² reflects generous errors. The difference remains at least 89 after deleting any one night. Shuffling nights never matched the shorter clock’s absolute fit in 32,768 tries, yet **most shuffles produced even larger differences between two bad fits**. The difference alone is a poor detection statistic. The absolute agreement and independent measurements carry the conclusion.

**Physical cross-check.** Fit all 29 night means leaving the period free. The orbit places the 2017 eclipse 0.50 ± 1.47 hours early relative to the photometric ephemeris. The signed Keck differences from Triaud Table S2 agree within 0.61 km/s without fitting any offset. Those spectra use another instrument and wavelength range, though their published analysis shares some assumptions about the two stars. Errors combine the larger of the working fit error and a four-season jackknife with the largest shift across extraction and blend checks, in quadrature.

**What could overturn this?** A second independent extraction showing the two peaks in A arise from the instrument or other stars, or new velocity pairs missing the shorter orbit by several km/s, would challenge the reconciliation. A stationary third set of lines with 10% of the pair’s correlation strength changes the inferred mass by about 5 Jupiter masses in a stress test. We see no such central peak. A spectrally different contaminant remains possible. When the eclipse clock is imposed and the orbital ellipse is allowed to turn, the 1/5 km/s resolved/blended floors give +138 ± 2,539 arcsec/yr (Δχ² = 0.036 for −343 relative to best). Scaling both errors to the measured scatter gives +138 ± 926 arcsec/yr (Δχ² = 0.27). Both include zero and Baycroft’s shaded range in D. A longer baseline with substantially finer velocity precision is needed.

### Could Gaia see the planet tug on the pair?

**Inconclusive for the proposed planet.** Gaia measures motion across the sky. A massive companion far from the pair can make the pair’s light appear to wobble. The two example planets in Baycroft et al. would move it too little for Gaia DR4 to decide. A much heavier, slower example would have stood out.

| Circular, dark companion | Predicted wobble (mas) | Largest fitted upper envelope across checks (mas) |
|---|---:|---:|
| 10 Earth masses, 100 days · Baycroft example | 0.002 | 0.91 |
| 100 Earth masses, 400 days · Baycroft example | 0.050 | 1.35 |
| 1 Jupiter mass, 1,000 days · sensitivity example | 0.29 | 1.09 |
| 5 Jupiter masses, 2,000 days · sensitivity example | 2.23 | 1.41 |

Retrospective checks on 83 visits allow any sky orientation and phase. The envelope encloses the single-period 95% Gaussian fit region under each error model. These four examples cannot exclude all possible planet orbits.

**Could a planet large enough to turn the orbit escape Gaia?** Sometimes. Imagine a planet with a 1,300-day year passing over the poles of the two brown dwarfs. A planet that comes closer for part of each circuit can turn the orbit of the pair with less mass. That makes its pull harder to see on the sky. The score below measures how much worse the sky positions fit when the planet is included. Smaller is better.

| Example producing about the proposed turn | Mass (Jupiters) | Extra Gaia χ² relative to no planet |
|---|---:|---:|
| Circular, best of 32 starting configurations | 2.18 | +43.37 |
| Elongated, eccentricity 0.60, one selected configuration | 1.10 | +1.58 |

The circular examples fit Gaia poorly. The elongated one is hard to distinguish from no planet. Both fit the velocities about equally well. This [retrospective three-body test](JOURNAL.md#two-planets-with-the-same-year) assumes a dark, exactly polar companion. The elongated example falls outside Baycroft’s initially circular models.

**Can eclipse times settle it? Inconclusive.** The elongated orbit would shift the first TESS eclipse by 7½ minutes, a quarter of one exposure. [Refitting all four recorded eclipses](JOURNAL.md#what-the-four-eclipses-can-tell-us) lets each clock adjust its start time and period. A steady clock wins by just 0.21 weighted squared-error units, far short of the nine required. When we inserted 4% eclipses into the star’s nearby light curve, neither clock won decisively in any of 256 trials per clock. Both examples survive this timing test. Gaia still disfavors the circular examples.

**A different companion would be harder to hide.** [Calissendorff et al.](https://arxiv.org/abs/1906.05871) reported a candidate about four Earth–Sun distances away in projection. If its true separation equaled that projection, a 17.68-Jupiter-mass object on a circular orbit with 10% of the optical light would worsen Gaia’s fit by Δχ² = 74.6, over 31 across the checks. More distance along our line of sight or similar shares of mass and light could hide it. This tests one geometry of a possible contaminant, separate from the planet hypothesis.

[Replay the analysis](REPRODUCE.md) · [All measurements](velocities.csv) · [Frozen predictions](forecast.json) · [Controls, alternatives and citations](JOURNAL.md)

## External Handoff

- Amaury Triaud’s Birmingham group could check target identities and the original UVES exposures.
- Thomas Baycroft and the DOLBY-SD team could compare the 28 May 2019 line profiles and velocity labels.
- Sebastian Millward and Vedad Kunovac could check the spectroscopic eclipse prediction against their individual timings.
- The SPECULOOS team could extend the baseline with precisely timed secondary eclipses.
- A VLT/UVES or Keck/NIRSPEC team could target both velocity extrema and the steep flanks with independent reductions.
