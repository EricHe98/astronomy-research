# KIC 6449358 · A faint star moves more than twice as fast as its eclipsing partner

**Established motion, probable masses.** Every 5.78 days two stars cross in front of each other. A third spectrum contributes so much light to the spectrum that the two easiest stars to see are not the eclipsing pair. We traced the much fainter lines moving the other way. The faster star appears to weigh **about 0.73 Suns** and the brighter one **about 1.7 Suns**.

The key test was to [write down eight velocities](https://github.com/EricHe98/astronomy-research/blob/449966690ef18c92a4f37ce0cb8132b4ca32a6c8/investigations/small-stars/JOURNAL.md#plate-7441-forecast) before fetching those eight spectra. The strongest remaining cool-star peak fell within one instrument resolution element of the prediction every time. The prediction was 113 km/s for the speed amplitude. The eight visits alone gave 112. TESS also saw proportionally more red light vanish when the small star went behind the bright one.

Cunningham and colleagues had already spotted a possible third peak. Windemuth and colleagues had already predicted almost exactly this mass ratio from stellar models and light. **The advance is a direct velocity test of that prediction.** The eight spectra share an instrument and reduction with the first 17. A separate Gaia search missed the faint lines, and Gaia gives a lower speed for the bright star. The third star's gravitational connection to the pair remains **inconclusive**. Priority for a direct measurement remains unresolved.

![Opposite velocity curves and a nearly flat third one. The reserved curve peaks at the predicted speed, TESS sees a redder eclipse and both eclipse times drift.](orbit.png)

*A* shows local velocity fits initialized on the joint orbit. Bars use the larger of formal error and the observed residual scatter for each star. *B* removes the velocity exclusions used for discovery. Scores measure a template match, not significance in Gaussian standard deviations. *C* compares the shallow eclipse with the deep one. The shaded interval was predicted for TESS. *D* shows offsets from the published ephemeris. Bars show reduction differences with display floors of 0.1 min for Kepler and 1 min for TESS, not confidence limits. The curve is a descriptive fit.

## What the earlier work got right

| Prior measurement | This analysis |
|---|---|
| [Cunningham et al. 2019, §3.4 and Tables 2–4](https://arxiv.org/abs/1907.00095) found a nearly stationary peak and a possible fainter one. They suggested a mass ratio near 0.45 with degenerate fits around 0.3–0.67. Their strong infrared ratio of 0.392 includes the nearly stationary spectrum. | The faint component B travels opposite A. Their velocity ratio gives B/A = 0.429. C, the more prominent contaminating spectrum, does not follow the inner orbit. |
| [Windemuth et al. 2019, Tables 3–5](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/MNRAS/489/1644) inferred 1.647 and 0.713 solar masses, ratio 0.432, radii 2.014 and 0.661 Suns from photometry, stellar evolution and an assumed two-star light budget. | The velocity ratio agrees within 1%. Kepler fits with extra light allow a somewhat larger secondary radius. The agreement does not establish a radius anomaly. |
| Cunningham Table 2 reports mass function 0.126 ± 0.002 solar masses. [Their 14 primary velocities](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/AJ/158/106/table4) give 47.82 km/s with a free zero and 0.53 km/s RMS. | Those points imply **0.0655** and our spectra 0.0658. The printed value would require 59.49 km/s. The cause is unresolved. The fitted Table 4 zero, +68.70 km/s, is on a different scale from the barycentric velocities. |
| [Gaia DR4](https://gea.esac.esa.int/archive/) lists a single-lined 5.77669-day orbit at 44.57 ± 1.46 km/s. Its mass table adopts 1.915 Suns and gives a lower bound of 0.688 for B. | Including C in our fit to Gaia spectra raises A from 44.26 to 45.99 km/s. It does not close the gap to APOGEE. Gaia alone does not establish B's speed. |
| [Niraula et al. 2022](https://arxiv.org/abs/2203.07312) found visible B/A light ratio 0.01072 and an unexpectedly large twice-orbital brightness wave. [Prša et al. 2022](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/ApJS/258/16) give TESS depths 0.129 and 0.018 in sectors 14–15. | The eclipse-depth ratio rises from 0.089 in Kepler to 0.143 in ten TESS sectors. The later eight alone give 0.143. The velocity mass ratio makes the twice-orbital wave plausible. |
| Cunningham reported ~52 seconds of eclipse drift in Kepler. [Justin Test, 10 December 2026, unreviewed Table A2](https://doi.org/10.6084/m9.figshare.35272750.v1) reports +34 minutes with TESS. | We reproduce ~35 minutes by 2024. Both eclipses shift. The catalogued Gaia orbit is the inner pair. We find no separate Gaia outer solution. |

## How the velocity test works

The stars move around the same center of mass, so the smaller one's speed divided by the larger one's speed equals the inverse mass ratio. We used the eclipse clock and nearly circular orbit from Cunningham. A positive velocity means recession. At orbital factor *u* = cos(ν + ω) + e cos ω we fit velocities γ + Kₐu and γ − Kᵦu. A constant spectrum at a separate velocity accounts for C.

1. **Calibration.** All six other systems in the seven-solution paper recovered both speeds within 5 km/s or 8% after tuning on those controls. The solver had eclipse clocks and no input speeds. On eight fresh fields at the target cadence, none passed with no faint star. At 3% injected line strength, seven passed with diluted field light but only two passed with a full extra field spectrum. Eight nulls cannot calibrate a very small false-alarm rate.
2. **Prediction.** From the 17 discovery visits remove the best-fitting bright and stationary template combinations per detector. Mask velocities within 26 km/s of either, then stack the cool-star residuals along each possible B track from 20 to 180 km/s. All three detectors support 113. None of 9,999 phase shuffles repeating the whole speed search scored as high. The predicted track ranked first among all 40,320 assignments on plate 7441. The closest swap nearly ties. Allowing a stationary feature at *any* velocity with the masks removed gives 7.80 against 28.39 on the predicted track.
3. **Measurement.** Refit all 25 visits at native sampling, with free line strengths per detector and visit, separate velocity zeros and rotationally broadened [PHOENIX](https://doi.org/10.1051/0004-6361/201219058) spectra. This retrospective fit gives 47.90 and 111.77 km/s. The [velocity table](velocities.csv) keeps every visit. Four whole-plate deletions give jackknife scales 0.11 and 0.82 km/s. Detector and template differences are larger. The ranges below span 47–49 and 109–115 km/s, with a separate Gaia stress. They are sensitivity ranges, not probability intervals.

## Physical scale

| Quantity | Working value | What limits it |
|---|---|---|
| Distance, brightness | 887 pc or ~2,890 light-years, G = 11.58 | Inverse DR4 parallax 1.1280 ± 0.0050 mas, RUWE 0.96, no parallax zero-point correction. All three spectra contribute light. |
| Mass ratio B/A | 0.429, range 0.409–0.450 | Adopting Gaia's uncorrected single-lined velocity amplitude instead gives 0.399. |
| A and B masses | 1.71 and 0.73 Suns | 1.59–1.86 and 0.68–0.79 with APOGEE. Substituting Gaia gives 1.64 and 0.65. |
| Center separation | 18.24 solar radii or 12.7 million km | 17.81–18.74 solar radii. Inclination near 88° makes projection small. |
| A and B radii | ~1.98 and 0.69 solar radii | 1.89–2.10 and 0.65–0.73 allowing 0–20% third light in Kepler and the velocity spread. |
| Approximate surface temperatures | A 6,200–7,400 K, B ~3,900–4,400 K | An atmosphere and colour scale. Combined-light temperatures disagree. The H-band line strengths do not directly measure the continuum split. |

The mass function is PKₐ³(1−e²)³ᐟ²/(2πG) = Mᵦ³ sin³i/(Mₐ+Mᵦ)². For Mₐ replace Kₐ³ in the numerator with (Kₐ+Kᵦ)²Kᵦ and divide by sin³i. We fit integrated spherical eclipses with quadratic limb darkening. Forcing zero other light gives B/A radius ratio 0.329, allowing 20% gives 0.364. Residuals barely change (149 vs 144 parts per million). The data weigh B better than they separate the stars' light.

## What could overturn it?

**Could C or imperfect models manufacture B?** A stationary residual cannot follow the predicted reversals. A template-free fit learns the line patterns from the first three plates. With weak regularization it overfits noise and predicts the last plate worse than A+C. Shrinking the faint spectrum to plausible line strengths reverses that result. This caution and Gaia's failed test matter more than another shuffle. Spectra from a different infrared instrument finding a different moving peak at both velocity extremes would challenge the mass directly.

**Does the right light disappear?** From local linear baselines and median central depths, the Kepler ratio is 0.089 ± 0.001 and the redder TESS ratio 0.143 ± 0.005 (quarter or sector scatter). We predicted ~0.14 using atmosphere colours. The two-minute reduction gives 0.148 ± 0.003 on overlapping photons. The ratio suppresses constant dilution. A redder eclipse supports a cool companion but cannot identify its velocity by itself.

**Did the earlier brightness puzzle go away?** Only partly. Niraula et al. measured −740 ± 4 parts per million at twice the orbital frequency against −335 ± 80 expected. A simple equilibrium tide with the velocity ratio gives −704 at intermediate limb and gravity darkening, −479 to −1,153 across the tested values. Their beaming signal of +306 ± 4 is below our illustrative +355 to +559. Our own reductions give +326 to +400 with large quarter scatter. Additional light, atmospheric response or a shifted heating wave could matter. Neither diagnostic by itself proves the mass.

**Could the late eclipses be light travel time?** The curvature corresponds to a line-of-sight acceleration of about +0.22 km/s per year if entirely geometric. That is testable. A changing inner period can mimic it. The nearly stationary spectrum alone cannot establish that C is bound. See the [decision record and failed checks](JOURNAL.md) and [offline replay](REPRODUCE.md).

## External Handoff

1. Joni Marie Clark Cunningham and the APOGEE/Kepler binary team could compare the original broadening functions with the [25 visits](velocities.csv).
2. The Kepler Eclipsing Binary Working Group could test the mass ratio and third-light degeneracy in a joint light and velocity fit.
3. The Habitable-zone Planet Finder team at McDonald Observatory could observe both quadratures near phases 0.25 and 0.75.
4. Look for B near +100 and −124 km/s while A moves the opposite way and C stays near −10 km/s on the 2013–14 scale.
5. Repeat over several years to test whether the inner pair and C accelerate in opposite directions. That would distinguish an outer orbit from an unrelated blend.
