# CH Cygni · Gaia challenges two proposed paths for a hidden star

**Probable tension with both published orbits. A third star remains an open question.** This red giant already has a white dwarf companion that takes about 16 years to go around it. Spectra also show a much faster rhythm, roughly every two years. Another star pulling on the giant could produce that rhythm. So could gas moving across the giant's surface.

Three infrared observations once suggested where the extra star might be. Combine those proposed paths with the speed measured in the spectra and we can ask a different question. **How far should the giant swing across the sky?** Gaia sees only about one to two tenths of the expected motion in the predicted directions. Changing how we account for the giant's shifting surface raises that to about a quarter in some fits. Zero is plausible.

**The strongest objection is the orbit itself.** An orbit seen nearly edge-on still fits. The three infrared positions allow considerable freedom, and the latest spectra disagree with the old timetable. The result challenges the specific link between the infrared feature and the velocity signal. It cannot establish what causes that signal.

![The infrared positions and two proposed orbits, velocities, Gaia sky shifts and recovery on 32 other giants](wobble.png)

*A shows the proposed companion relative to the giant. Crosses are the central positions of a brightness feature with large errors, using the nearer 2005 solution. B and C ask whether the giant follows the eccentric prediction. A perfect match runs up the orange diagonal. B removes the slow orbit and observer means. Gaia velocity bars show formal errors only. C projects out position, proper motion, parallax and acceleration from both axes using the same noise model. D shows both models. Darker colored points with bars represent CH Cyg, gray and green dots represent the same 32 comparison stars before and after injection. Vertical jitter separates the dots.*

## What was already known

| Evidence | Previous work | This test |
|---|---|---|
| Giant's speeds | [Hinkle, Fekel & Joyce 2009](https://arxiv.org/abs/0811.0631) measured 5,689.2 ± 47 and 750.1 ± 1.3 days and favored pulsation for the short wave. [Mammadov et al.](https://www.tsijournals.com/articles/photometric-and-spectral-variability--of-the-symbiotic-star-ch-cyg-15971.html) reported 751.8 days in velocities and 750.8 in light. | Their short-period evidence predates this work. We recover 750.08 days in Hinkle's table, then test a forecast on 235 later optical spectra and 21 Gaia velocities. |
| Infrared asymmetry | [Pedretti et al. 2009](https://arxiv.org/abs/0905.0120), Tables 4–5. Separations of 7, 8 or 32, and 6 milliarcseconds (mas) in 2004–06. Two orbital fits and a surface interpretation. | At the printed orientations, a dark companion producing the entire velocity wave predicts a 1.55 or 1.37 mas orbit of the **giant**. |
| Wide orbit | [Mikołajewska et al. 2010](https://arxiv.org/abs/0910.5176) resolved the wide pair at 42 ± 2 mas and position angle 24° ± 2°. | A short orbit along this same direction is still viable. Variable light from the wide pair can also shift the apparent center along it. |
| Gaia | [Mowlavi et al.](https://arxiv.org/abs/2612.06074) list a 911-day **brightness** period. [Decin et al.](https://arxiv.org/abs/2612.08306) specifically warn that correlated surface motion leaves CH Cyg's orbit unconstrained. [Li & Wang](https://arxiv.org/abs/2612.07955) already test companions across a large sample of giants. | The question here is narrower. Do the two externally specified sky tracks work on this bright, interacting star? A free orbital search is much less decisive. **Priority unresolved** ([search record](JOURNAL.md)). |

## What the velocities say

**Suggestive recurrence, inconclusive timing.** The main comparison keeps both old velocity forecasts fixed. Lower residual scatter is better. A scale of one means full predicted amplitude at the predicted phase. Each series gets its own zero point.

| Data | Slow orbit only, RMS km/s | With eccentric short orbit | With circular short orbit | Short-wave scale, eccentric / circular |
|---|---:|---:|---:|---:|
| ARAS, 175 observer-nights, 2013–20 and 2025–26 | 2.77 | 2.40 | 2.35 | 0.86 ± 0.23 / 0.82 ± 0.22 |
| Gaia RVS, 21 visits, 2014–19 | 1.65 | 1.62 | 1.47 | 0.51 ± 0.14 / 0.56 ± 0.12 |

These are one-year deletion errors conditional on the old clocks. Refitting the earlier infrared data with one year omitted adds a sensitivity of 0.25 and 0.12 respectively to the eccentric scales. Gaia and ARAS overlap in time and can see the same surface disturbances. The fixed eccentric gain in Gaia is smaller than its year-to-year uncertainty. Allowing the circular wave to arrive 0.15 cycle late cuts Gaia scatter to 0.75 km/s. The best ARAS sine is at 766 days. The nine latest ARAS nights alone give a negative eccentric scale. **The old waveform does not pass the full timing test.**

## The test on the sky

We use 75 Gaia DR4 visits over 5.1 years. The instrument measures one direction at a time. For each visit we project the expected orbit onto that direction. Positive cost below means the proposed orbit makes the fit worse than a smooth sky path. Cost is the increase in −2 log likelihood, refitting the noise in every model. No conversion to discovery odds.

| Prediction for a faint companion | Eccentric | Circular |
|---|---:|---:|
| Period, inclination, relative node | 750.1 d, 146°, 337° | 749.8 d, 138°, 347° |
| Signed scale in Gaia, year deletion | 0.11 ± 0.16 | 0.17 ± 0.22 |
| Cost with the full printed orbit | +35.1 | +25.3 |
| Allow slow cubic curvature, color, instrument-field drift and variable-light motion together | +17.2 | +9.8 |
| Refit just the three infrared positions with a stellar mass constraint, then test that path in Gaia | +6.0 | +3.0 |
| Nearly edge-on alternative along the wide pair, selected retrospectively | −7.2 | −5.6 |

**Why the distinction matters.** In a retrospective search over both clocks and many orientations, 267 of 8,192 correlated-noise simulations improved as much as the data. That calibration fixes the noise and covers this search grid only. Hipparcos measurements from the 1990s mildly disfavor the printed paths but are too imprecise to decide the edge-on case. In the infrared refit, both solutions stop at the low end of the assumed giant-mass range. The uncertain infrared positions alone cannot pin down the orientation.

### Methods and error budget

- **Velocities.** Cross-correlate three red absorption intervals against iterated templates. Separate atmospheric oxygen from the moving star, correct Earth's motion, then median by observer and night. Of 235 eligible spectra from 1,069, 226 pass quality cuts, giving 191 observer-nights. Five observers meet the sampling rule. Period searches without supplied periods recover EG And and T CrB to better than 0.2%. The observed target scatter exceeds both benchmark floors. We carry year-level scatter throughout.
- **Astrometry.** Take per-transit medians of 662 usable Gaia detector positions, all at median gate 4. Fit two positions, two proper motions, parallax, and two accelerations. The orbit scales with the fitted parallax. Following [Decin et al., equation 3](https://arxiv.org/abs/2612.08306), allow extra white noise and a two-dimensional, exponentially correlated sky displacement. The smooth fit gives 0.25 and 0.60 mas with a 159-day decay time. Formal scale errors of 0.12 and 0.13 are smaller than the six-block errors above. The sign reversal, Gaia processing flags, two fields of view and color tests are in the [journal](JOURNAL.md).
- **Would we see it?** We recover [T CrB's published 0.468 mas track](https://arxiv.org/abs/2612.35597) at 0.46–0.48 mas. Adding either CH Cyg track to 32 other bright red variables gives scales above 0.7 in all 32. Only one has larger scatter than CH Cyg. Scaling their residuals to CH Cyg's scatter still gives minima of 0.64 and 0.67. This checks sampling and real residuals. An organized surface pattern that cancels the orbital signal is outside that test.

### Physical scale

| Quantity | Value and interpretation |
|---|---|
| Distance and size | Fitted parallax 4.64 ± 0.11 mas, about 216 pc or 704 light-years. Gaia catalogue 4.628 ± 0.048 mas. Pedretti's 8.74 mas uniform-disc diameter gives a radius near 0.94 au, about 203 Suns. The photosphere varies with wavelength. |
| Spectroscopic mass function | 0.00150 / 0.00184 solar masses (eccentric / circular), calculated from 2.87 km/s and the periods. The numbers in Pedretti Table 5 appear tenfold too small. |
| If the giant weighs two Suns | Companions of 0.37 / 0.32 solar masses would require relative axes of 10.0 / 9.9 mas. The estimated giant Roche lobes at closest approach are 0.76 / 1.15 au. The eccentric version would put the giant beyond this approximate limit for retaining its gas. |
| Taking the published angular axes literally | At 4.64 mas parallax, 6.3 / 7.1 mas implies **total** masses of 0.59 / 0.85 Suns by Kepler's law, below Hinkle's 1.5–3 solar masses for the giant alone. These angular axes come from three uncertain features. |

The center of light can move differently from the star. At the reference masses, an inner source contributing 15% / 14% of the light would cancel the reflex motion. The reported infrared features carried only about 1% of the giant's flux, and the Gaia band samples different light. A much smaller variation in the distant white dwarf's share could matter. Resolved tracking of a point source and simultaneous velocities in deep photospheric lines could overturn the interpretation.

[Replay and data dictionary](REPRODUCE.md) · [Decision record, controls and limitations](JOURNAL.md)

## External Handoff

1. The CHARA Array team could test whether the infrared feature recurs at the same position after two years.
2. The VLTI/PIONIER community could compare a separate source with a moving bright region on the giant.
3. The ARAS symbiotic-star observers could pair red velocities with simultaneous blue photometry during the next cycle.
4. The KU Leuven HERMES team could test whether deep and shallow absorption lines shift together.
5. The Gaia DPAC long-period-variable team could test the predicted directions in a later epoch release. A repeatable point source and matching reflex motion would favor an orbit. Changing surface structure without that motion would favor pulsation.
