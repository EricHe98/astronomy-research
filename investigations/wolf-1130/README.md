# Four nearby white dwarfs · What the red stars’ orbits tell us

**Probable · Wolf 1130’s white dwarf weighs considerably less than 1.24 Suns.** A heavier partner would make the visible red star trace a larger loop. Gaia measured a loop about seven-tenths that size. The measured orbit predicted the red star’s maximum speed along our line of sight to within 7 km/s and its timing to within five minutes in infrared spectra. Our estimate is about **0.6 solar masses**, rising to **0.8–0.9** in tests that let Gaia understate the motion. [Fanjing Luo](https://doi.org/10.5281/zenodo.25779078) already reported the lower mass from the same Gaia observations. This is a replication.

**The more open question is LHS 1817.** Two published estimates put the white dwarf at 0.64 or 1.03 Suns. The heavier estimate assumes that the two brightness peaks per orbit come entirely from the red star stretching under gravity. In a reserved TESS season those peaks came **8.3 minutes later** than the first season predicted. A small error in the orbital period could account for much of the shift. Gaia favors about **0.75 Suns** on our reference scale, but the mass distinction remains **inconclusive**. New spectra could separate the clocks by tens of kilometres per second.

[O’Brien et al.](https://doi.org/10.1093/mnras/stag1195) detected all four white dwarfs in ultraviolet light. We use their complete four-system sample to compare the sizes of the orbits against the velocities of the visible stars, without assuming that the stars spin in step with their orbits. **Established** here means the periodic sky motion at the known periods. Exact masses depend on the angular scale and how much light comes from each star. Priority for the LHS 1817 comparison remains unresolved.

![Wolf 1130’s measured sky ellipse is smaller than the heavy model. Its predicted velocity follows the spectra. The four mass estimates shift under attenuation. The last LHS 1817 brightness measurement falls between two predictions and the varying pixels center on the target.](orbit.png)

**Reading the figure.** A shows fitted paths from one-dimensional scans, with east to the left. One milliarcsecond (mas) at Wolf 1130 is 2.48 million km. B shows both possible velocity signs of the sky prediction. Phase starts at barycentric MJD 57754 TDB. Most individual spectral errors are smaller than the symbols. C shows conditional ranges at cost increments 1 and 3.84 including the red-star mass brackets. The purple marks test an instrument effect, even where it fits poorly. D plots the angle of the twice-per-orbit wave. A 360° turn takes half an orbit. The open forecasts include training uncertainty. E maps the cosine coefficient in Sector 73, with the target marked by a yellow cross.

## What was known and what the orbits add

| System | Prior measurement or assumption | Our comparison |
|---|---|---|
| Wolf 1130 AB, also GJ 781 | [Mace et al. 2018](https://arxiv.org/abs/1802.04803) inferred 1.24 (+0.19/−0.15) M☉ from aligned, synchronous spin. [Luo 2026](https://doi.org/10.5281/zenodo.25779078), unreviewed, gives 0.59 (0.53–0.66) with a calibration warning. | 0.63 M☉. The heavy fit predicts a 0.682 mas photocenter orbit against 0.486 measured. The smaller orbit is hard to reconcile with the published rotation speed. |
| G 203-47 | [Gaia DR4](https://gea.esac.esa.int/archive/) gives 0.596 M☉, 114.81°, light ratio 0.039. [El-Badry et al., Fig. C2](https://arxiv.org/abs/2612.30798) recover the orbit. | 0.595 M☉, equivalent tilt 65.34° and 4.0% of total light. Treating the companion as dark adds about 110 in fit cost. This is a same-mission check. |
| GJ 207.1 | [Baroch et al. 2021](https://arxiv.org/abs/2105.14770) infer 0.63 (+0.20/−0.13) M☉ assuming spin alignment. | 0.62 M☉. A nearly circular sky image makes the tilt and velocity phase from the ellipse alone unstable. |
| LHS 1817 | [Winters et al. 2020, §4.2.1](https://arxiv.org/abs/2004.11225) find 0.64 (+0.25/−0.14) M☉ from spin and 1.03 ± 0.08 from the brightness wave. They explicitly warn about spots. | 0.745 M☉, or 0.763 using their 0.290 M☉ red star. Extra cost 1.94 at 0.64 vs 9.99 at 1.03 on the reference model. A reduced astrometric response almost erases the latter penalty. |

### Physical parameters

| System | Usable / total Gaia visits | Distance (ly) | Period (days) | Speed amplitude (km/s) | Sky semiaxes (mas) | Acute tilt | Red star → white dwarf (M☉) | Conditional range¹ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Wolf 1130 | 77/82 | 54.1 | 0.49670418 | 121.52 | 0.486 × 0.333 | 43.4° | 0.308 → 0.631 | 0.52–0.74 |
| G 203-47 | 80/88 | 24.6 | 14.909777 | 51.53 | 9.693 × 4.063 | 65.3° | 0.27 → 0.595 | 0.58–0.62 |
| GJ 207.1 | 61/61 | 51.4 | 0.60417356 | 35.13 | 0.501 × 0.471 | 14.0° | 0.49 → 0.620 | 0.53–0.71 |
| LHS 1817 | 116/122 | 53.2 | 0.30992678 | 125.33 | 0.360 × 0.308 | 32.7° | 0.27 → 0.745 | 0.64–0.87 |

¹ Sky axes and distances are free-ellipse measurements. Tilts and masses include spectroscopy. The last column spans a unit cost rise at each trial red-star mass. The ranges widen to **0.47–0.82, 0.58–0.62, 0.48–0.79, 0.58–0.96** at 3.84. These are sensitivity bands at the adopted noise scale. Neither includes an unknown multiplicative calibration, systematic velocity shifts or the entire family of possible atmospheres. Digits identify the fits.

## LHS 1817 · Are we timing a tide?

A tidally stretched star presents its broad side twice each orbit, near the fastest approach and recession. We measured the timing of that component without forcing it to peak there. Positive angles mean later maxima. The reference uses the published 7.44-hour period and our fit to the published TRES velocities.

| Observations | Cosine / sine (parts per thousand) | Angle | Check |
|---|---:|---:|---|
| MEarth, 2011–16 | 4.29 / −1.18 | −15.4° | 176 observing nights. Two telescopes separately give −14.1° and −16.8°. |
| TESS 19+20, 2019–20 | 4.68 / +0.22 | +2.7° | First reference season |
| TESS 59+60, 2022–23 | 4.25 / +1.65 | +21.2° | Sets the drift forecast |
| **Reserved TESS 73**, Dec 2023 | 4.38 / +1.26 | **+16.1°** | 11 blocks, 9,124 usable readings. All three apertures give 16.1–16.3°. |

At the 3° allowance per season, the reserved point misses the fixed and linear forecasts (2.7°, 27.3°) by 4.47 and 3.74 working errors. **Including the earlier seasons’ uncertainty reduces these to 3.16 and 2.20.** A common TESS phase costs 20.32 on two degrees of freedom. A fitted straight line costs 4.86 on just one. Including MEarth gives 5.12 on two for a free line, with a different passband and a multi-year average.

**Suggestive** evidence against assigning the entire wave to an unchanging tide on the published clock. Spots could contribute. The once-per-orbit sine term even switches sign between the first two TESS seasons. But a tilt estimate cannot be corrected by subtracting the observed phase shift. A period increase of 0.195 seconds would align those two seasons, and Gaia’s free ellipse penalizes it by only 0.60. The 24 velocities give χ² 31.06 instead of 26.08, on only three dates. Dropping the date with 18 measurements leaves a poorly conditioned fit and raises the inferred mass to 0.87. The two effects could coexist.

### A test with new spectra

On **15 January 2027**, the red star should cross from recession to approach near the times below. Each circular fit uses the same TRES observations with its own phase and systemic velocity. These are **barycentric Julian dates in TDB**, not local exposure times.

| Clock hypothesis | Period (days) | Zero crossing, BJD TDB | Delay | Period-only scale |
|---|---:|---:|---:|---:|
| Winters period | 0.309926780 | 2461420.73489 | — | 6.7 min |
| Straight drift through the first two TESS seasons | 0.309929036 | 2461420.75691 | +31.7 min | 7.3 min |
| All four photometric epochs tied to the velocity reference | 0.309928238 | 2461420.74912 | +20.5 min | 2.1 min |

The extreme predictions differ by **54 km/s** at the first crossing. Date deletion adds a separate **10.4 min** phase sensitivity. Allow at least an hour on either side and measure both velocity extrema on multiple nights. A later crossing would support revising the period. A stable spectroscopic clock with shifting brightness peaks would implicate changing surface light. These are retrospective forecasts, with no new spectra in the fit.

## Methods and strongest objections

**Calibration and independence.** A period-blind search recovered LHS 1610 at 10.59263 vs 10.594724 d. No neighboring control out of 24 exceeded a gain of 25 at Wolf’s period. Of 3,072 implants each at 0.40 and 0.69 mas, 2,698 and 2,832 both passed and recovered size within 20%. These injections test extraction at a known period. They cannot expose a scale error already present in Gaia. The sky-only [record](prediction.json) for Wolf gives 128.2 ± 7.4 km/s against 121.5 ± 0.4 from 40 IGRINS velocities on 14 dates. The nearer node misses by 4.1 minutes, within the 5.2-minute semester-deletion scale. We knew the published period and speed. The prediction preceded our individual-velocity fit in our recorded commit sequence.

**Orbit fit.** Take the median of the usable Gaia positions along each transit’s scan direction. Fit position, proper motion, parallax, four circular coefficients projected onto each scan and, in the revised fit, a free multiple of the published field correction. For mass trials, the red star’s orbital radius in au is $a_1=P_{yr}^{2/3} M_2/(M_1+M_2)^{2/3}$. The measured speed fixes $\sin i=KP/(2\pi a_1)$ in consistent units. Multiply $a_1$ by parallax and by $1-\beta(1+M_1/M_2)$ for companion light fraction $\beta$. Profile both senses of motion, sky orientation and nuisance terms at each mass. Cost is the sum of squared scan residuals divided by the squared working error. Gain is the decrease in cost. We adopt 0.20 mas per visit despite residual RMS of 0.040–0.050 mas. Correlated calibration remains possible.

**Could a heavy star hide?** Yes, if the scale is sufficiently wrong. Wolf needs 23% of the visible light from its orbiting companion to fit 1.24 M☉ at full response, versus under 1% in our white dwarf model. A stationary contaminant would need about 30% of the total light. The nearest separate Gaia source is 8.4″ away and 8.6 magnitudes fainter. A spot on the red star can move its light by at most the stellar radius, 0.085 mas, short of the 0.20 mas discrepancy. A completely free angular scale reduces the heavy-model penalty from 41.9 to **1.94**. Combining an 18% response loss, a brighter companion, a heavier red star and 0.35 mas errors leaves only **2.64**. The equivalent LHS 1817 penalty is effectively zero.

**What still fails?** Wolf’s aligned synchronous rotation would give 21.1 km/s projected, versus 14.7 ± 0.7 published. This unresolved discrepancy matters. Reassess the rotation broadening and spin alignment before adopting a precise mass. The optical light corrections use model ultraviolet brightness at O’Brien’s assumed parameters. We did not refit Hubble spectra. The [research record](JOURNAL.md) gives all variants, controls and priority limits. [Replay instructions](REPRODUCE.md) separate offline checks from archive extraction.

## External Handoff

1. Jennifer Winters and the TRES team at the Center for Astrophysics could test the LHS 1817 crossing and extrema on several nights.
2. The MEarth team could compare simultaneous red photometry with the new spectroscopic phase to isolate spot evolution.
3. The O’Brien et al. HST team could refit both ultraviolet spectra allowing the lower gravities and measure the optical dilution.
4. Gregory Mace and the IGRINS team could remeasure Wolf 1130’s rotation using empirical templates and separate magnetic broadening.
5. Gaia DPAC’s non-single-star team could test short-period amplitude recovery with similarly red binaries of independently known angular size.
