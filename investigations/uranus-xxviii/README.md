# Uranus XXVIII · How many times did a tiny moon circle Uranus?

**Probable — 614 complete turns and another 14° in 247 days.** One lap took about **9 h 39 min 42.45 s**. Two sightings in 2025 left several possible lap counts. Missing just one lap would have put the moon almost on the opposite side of Uranus a year later. In images taken to calibrate Webb's camera, a moving point of light appears where the 614-turn prediction put it.

**Established** here is the moving signal on 8 October 2026. Both camera modules see it. The identification and period are **probable**. The signal disappears in our test on the ordinary long exposures. We had to split the detector readouts into shorter intervals to follow it. Two of three reference moons missed our original position check, and the period assumes a nearly circular orbit with a stable average rate.

[Maryame El Moutamid and colleagues](https://www.cbat.eps.harvard.edu/iau/cbet/005500/CBET005593.txt) discovered this moon. [David Jiménez Alba](https://doi.org/10.5281/zenodo.25512386) already linked the 2025 images and listed 614 among 14 possibilities. Our contribution is a test of the different predictions with **later light** and a [table of 22 positions](astrometry.csv). Priority for a refined orbit remains unresolved.

![Seven positions around Uranus, two independently exposed images of the moving source, the seven scores and the 22 observed-minus-calculated longitudes](orbit.png)

*Read B like a camera following a runner. Each strip adds light along the predicted path. The cyan marks were set by 2025 alone. The stretched axes, smoothing and trail shape have nothing to do with the size of the moon. C tests the predictions before refitting. D shows residuals after fitting all three dates.*

## What changes

An observer can aim a search at a small part of the orbit instead of combing the rings. A modeler can test the neighborhood of the measured orbital frequency. [Xavier et al. (2026), Fig. 8](https://arxiv.org/html/2608.16078v2#S5) placed the satellite at 56,000 km and spaced nearby test particles by 20 km. Our circular guiding radius is about **225 km farther out**, roughly eleven of those steps. A rerun should match the frequency in the same gravity model before comparing orbital elements. These images cannot establish stability over 250,000 years.

| Earlier work | Earlier number or result | Comparison here |
|---|---|---|
| [El Moutamid et al., CBET 5593](https://www.cbat.eps.harvard.edu/iau/cbet/005500/CBET005593.txt), 2 Feb 2025 | 56,250 ± 250 km, 896 ± 1°/day, 0.402 day | 894.244°/day, 1.76°/day slower than the preliminary central value. Our ±5°/day search included both. |
| [Time-critical follow-up, DDT 9482](https://www.stsci.edu/jwst-program-info/download/jwst/pdf/9482/), 7 Oct 2025 | Second targeted arc | A further 14.36° modulo whole turns. A fit allowing slight eccentricity and tilt actually prefers 615 over 614 by just 0.56 in χ² on 2025 alone. |
| [JPL mean elements](https://ssd.jpl.nasa.gov/sats/elem/) and [Horizons](https://ssd.jpl.nasa.gov/horizons/), 75052, URA184 snapshot | 57,844 km, eccentricity 0.039. Metadata periods 0.4201 and 0.4210 day differ. | We used the actual vectors for comparison. Offsets from the 614 track were 0.057″ and 8.13″ in the 2025 arcs, 5.15″ at the diagram time. This discrepancy does not measure an acceleration. |
| [Jiménez Alba, 22 Dec 2026](https://doi.org/10.5281/zenodo.25512386), unreviewed, claim 3 | 56,301 ± 104 km, 606–619 turns, 0.40258 day for 614 | 0.4025747 day. The seven other counts outside our initial seven also miss in a retrospective check. |
| [Brozović et al., DPS 2026](https://baas.aas.org/pub/2026n7i105p01) | Inner-moon orbit work already announced | No numerical solution from that work available to us for comparison. No priority claim. |

## The deciding observation

In our recorded commit sequence, the [seven predictions](https://github.com/EricHe98/astronomy-research/commit/bcce9783ea4ad562223d73052ab2e269b82e5151) preceded inspection of the 2026 images. We specified the [secondary model](https://github.com/EricHe98/astronomy-research/commit/6bacedb85690daa66b107689a226a9569b4ffce4) after seeing coverage and noise but before scoring the tracks. This was a targeted recovery with a known approximate rate. See the [dated record](JOURNAL.md) for amendments.

| Whole turns | 2025 fit χ²¹ | 2026 module A | Module B | Combined at fixed position | Secondary orbit |
|---:|---:|---:|---:|---:|---:|
|612|30.92|−0.16|−1.55|−1.13|−1.12|
|613|17.19|+0.51|−4.69|−2.78|−2.48|
|**614**|**10.09**|**+9.16**|**+7.31**|**+11.59**|**+8.85**|
|615|9.53|+0.98|−1.28|−0.24|+0.54|
|616|15.40|+0.25|+0.25|+0.38|+0.12|
|617|27.61|−0.81|−1.40|−1.43|−0.17|
|618|46.03|−0.82|+0.05|−0.45|+0.40|

¹ Six parameters, 26 degrees of freedom, smaller is better. The other columns measure light in units of empirical scatter at comparable longitudes. Higher is brighter. A score of 11.59 is **not** a Gaussian significance.

- **Primary test passed.** Shift all seven predictions together through a full circle and keep the best score each time. Only 3/3,600 rotations match or beat the unshifted result, including the original. Adjacent steps overlap the same light. This is a rank, with no implication of 3,600 independent trials. The brightest point lies 0.1° from forecast (~7 milliarcseconds). Beyond ±5° the best score along that orbit is 2.71.
- **Sensitivity matters.** The secondary orbit gets 42/3,600, narrowly missing the 1% rule. Allowing a phase search of ±3° or ±7° gives 61 or 141/3,600. These flexible tests fail. Searching both sets of fixed predictions together gives 6/3,600. We keep the primary result because the coordinates were specified in advance.
- **Why trust the short readouts?** A 16-minute exposure smears the moon across ~23 pixels. The standard whole-exposure trail score is −0.39. Fitting ten disjoint slopes per exposure also lets us subtract fixed ring light. A different slope estimator and simple aperture recover +5.52, using the same photons. Removing any one exposure leaves ≥9.83 on the primary test. Both modules have separate detectors and times but share the telescope, pointing method and reduction.

## Physical measurements and uncertainty

| Quantity | Result | What limits it |
|---|---|---|
| Mean sidereal period across 2025–26 | **34,782.45 s**, working sensitivity about **0.03 s** | 34,782.431–34,782.466 s across model and one-date deletions, conditional on turn assignment. No formal long-term interval. |
| Circular guiding radius and speed | ~56,225 km from center, ~30,666 km above the equator, 10.16 km/s | Derived from the frequency and assumed gravity. Individual projected radii span 56,018–56,308 km. |
| Eccentricity and inclination to equator | **Inconclusive**. Best first-order fit 0.00091 and 0.24° | χ² falls from 23.37/42 degrees of freedom (circular) through 21.73/40 (eccentric) to 17.34/38 (tilted). Four extra parameters buy only 6.03. |
| Size and brightness | Discovery estimate 4–5 km radius, 70 ± 10 nJy near 1.5 µm | Assumed reflectance 0.05–0.10. Our background filtering was designed for position. No new flux, mass or size estimate. |

### Methods

We fit the center from the first angular harmonic of two inner ring bands, with a separate second harmonic. The moon never sets the center. We project distortion-corrected detector positions into the equatorial plane using the negative of the adopted IAU pole and the light-time-corrected direction of Uranus from Webb. **Times are TDB at the observer and at emission**, both supplied in the ledger. The ~2.6-hour light time amounts to about 100° of orbital motion.

All 160 targeted integrations enter the 2025 search. We subtract the temporal median, suppress spatial backgrounds and shift each frame for trial motion before adding it. In 2026 ten of 40 detector products intersect the search region. At the predicted position 58 of their 100 time slices contribute. Seven exposures contribute positive sums. Six have at least five usable slices and supply the 2026 positions. That last coverage cut is retrospective and only affects the centroid fit and image display. The score uses every valid slice.

We measure a Gaussian center on a sloping background per exposure. We fit both coordinates jointly with a separate 110 km scatter per exposure and a 90 km shared offset per coordinate per campaign. Within-campaign coordinate residuals are 59–103 km. The low-eccentricity fit includes first-order radial and vertical motion with precession from Uranus's oblateness. At 500 km for **each** error term the 614 fit costs 0.82 versus 181.05 for the closest tested rival, 616. Relaxing the local orbit bounds brings that rival to 171.80. These comparisons assume the same object on all dates. They do not replace the image test.

### How this could be wrong

**First, a moving artifact or ring structure.** A stationary background star cannot cross 8.56″ of sky during these observations. Static, reversed and four wrong forward rates all peak below 3.73 in the 2026 comparison. A compact co-orbiting dust clump or common registration error is harder to exclude. A short-exposure sequence with independent pointing and ring reduction would be decisive.

**Second, an imperfect orbit model.** Only Bianca passed the original absolute reference check on both dates. Ophelia recovered against an alternative published rate, Cordelia still missed. We therefore treat the period as probable. The early 2023–24 tests are inconclusive. Mutual perturbations and long-term changes in mean motion remain unmodeled. A new arc displaced by several degrees should trigger a joint refit before anyone extrapolates this clock further.

[Reproduce the measurement](REPRODUCE.md) · [Forecasts, failed checks and priority search](JOURNAL.md) · [Detector inventory](products.csv)

## External Handoff

1. Maryame El Moutamid and the SwRI discovery team could compare the 22 offsets to their independent reductions.
2. Marina Brozović and the JPL satellite dynamics team could test 614 against their full interacting orbit solution.
3. Varun Bajaj and the STScI NIRCam calibration team could check the short-ramp signal for detector artifacts.
4. Richard French and the Uranus ring team could test the planet center against independent ring geometry.
5. A future fast NIRCam sequence could distinguish a persistent compact moon from shifting ring structure by measuring the predicted position and shape.
