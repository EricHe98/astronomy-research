# V907 Sco · Two stars’ eclipses change pace together

**Established timing pattern · Probable gravitational effect of the known third star.** Two hot stars eclipse each other roughly every two days. From April to June 2025 their eclipses slipped from early to late and back again, spanning **7.8 minutes** relative to steady clocks. The velocity-based prediction of that swing was committed before the 2025 timing results.

As the pair moves around a third star, its light has farther to travel at some times than at others. That alone missed the observed timings by **2.64 minutes** on average (weighted RMS). Letting the third star also speed up and slow down the pair’s own orbit cut the error to **13 seconds**. Switching how we locate the middle of an eclipse raises that last figure to as much as **37 seconds**. The change of pace survives.

**Could the extra light travel alone do it?** That would require a change of at least **57 km/s** in the pair’s motion toward or away from us. Two spectrographs independently put the entire swing at just **26–27 km/s**. Even getting the date of closest approach wrong cannot bridge that gap. This [speed check](#a-speed-check-without-a-three-body-fit) assumes the spectroscopic amplitude carries over to 2025.

**What was actually predicted?** The curvature, including its sign, size and timing. We fitted the mean timing and drift of each type of eclipse to the new data. Observers would still need an updated timetable for individual eclipses. Only **31 of 42** eclipse windows passed. Both windows nearest the predicted peak failed the quality cut. All three sectors together span just over half an outer orbit.

![V907 Sco. Spectroscopic velocities, individual deepening eclipses and TESS difference contours above the timing test. Both kinds of eclipse follow the green three-body prediction much more closely than the dashed travel-only curve.](timing.png)

*A* shows the inner pair’s center-of-mass velocity after subtracting two instrumental zero points. *B* shows one primary eclipse of median selected depth in each of three sectors. *C* shows a 17 × 17 pixel field, about 6 arcminutes across. *D* compares the measured times with four fixed forecasts. Each has two traces because primary and secondary eclipses have separate reference lines. *E* magnifies the residuals for the joint forecast. Thin vertical lines include one center between sectors. [All times, uncertainties, flags and plotted values](times.csv) · [Frozen predictions](forecast.json) · [Methods and tests](JOURNAL.md) · [Replay](REPRODUCE.md)

## Why it matters

For decades at a time these stars stop passing in front of each other from Earth. A tilted third orbit can turn the pair’s orbital plane, changing how much of each star we see blocked. The same gravity should also disturb the pace of the eclipses over **months**. We can test that second prediction without waiting for another decades-long disappearance.

Spectra taken years apart disagree on where in that outer orbit the system should have been in May 2025. The eclipse times independently pick out the **later** encounter predicted by combining the spectra. A future orbital solution has to explain the timing swing as well as the changing depths and velocities. CHIRON spans only 199 days and barely distinguishes 142.01 from 143.24 days (χ² 15.4 versus 13.8). Gaia spans 1,826 days and gives 143.61 days in its catalogue. A single 143.89-day orbit connects the 2014–19 and 2022 velocities. Slow turning of the ellipse, for example +1.1° per year, fits at least as well. These periods answer different fitting questions. Lacy’s 11-year velocities and 2018 APOGEE data were outside this two-instrument fit.

## Prior work and the measurement

| Source | Already known or predicted | Check here |
|---|---|---|
| Strohmeier et al. (1964), [Lacy, Helt & Vaz (1999)](https://doi.org/10.1086/300710), [Borkovits (2022)](https://arxiv.org/abs/2201.01243) | Eclipses, triple interpretation, historical ~99 d estimate and return expected around 2030 ± 5. Borkovits recognized their earlier return in TESS 13 and 39. | The 2019 stack has a shallow primary (~0.12%). Selected eclipses reach median depths of 5.0% in 2021, 13.3% in 2023 and 22.6% in 2025. |
| [Zasche, Vokrouhlický, Barlow & Mašek (2023)](https://doi.org/10.3847/1538-3881/acae95), Tables 1–3, A1 and Figs. 10–11 | Outer period 142.01 ± 0.05 d. Predicted dynamical variations exceeding 10 min on a longer baseline and a 63.5 yr nodal cycle. | Their gravity prediction is borne out qualitatively. Our shorter arc and fitted reference lines remove part of the excursion. Their printed orbit with phase reconstructed from CHIRON misses the new timings by 2.33 min RMS. |
| [Gaia DR4](https://gea.esac.esa.int/archive/), source 4042267470644838784, `nss_multiple_orbits` SB2SB1 | A double-lined inner and single-lined outer orbit. Outer period 143.6106 ± 0.0258 d, eccentricity 0.443, velocity amplitude 13.04 km/s. | Its elements give 1.17 min RMS. The joint velocity fit gives an effective period near 144 d and 0.22 min RMS. |

The contribution is the **2025 timing measurement and discrimination between independently specified forecasts**. Credit for the third star, returning eclipses and predicted effect belongs to the earlier work. **Priority unresolved** for any first timing detection. The [search record](JOURNAL.md#priority-and-credits) lists inaccessible material.

## How the test works

**Spectra.** From each pair of velocities we estimated the velocity of the inner pair as a whole, weighting the heavier star by the published mass ratio 1.072. We used 26 ordered Gaia pairs and 64 complete [CHIRON pairs](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/AJ/165/81). We fitted a Kepler orbit with separate systemic velocities and included the Gaia covariance and 1.0/0.4 km/s Gaia/CHIRON floors. The fitted line-of-sight displacement divided by light speed gives the travel delay. Its derivative must give the measured velocity divided by light speed.

**Gravity.** We integrated three point masses for 88 days around the test arc and found minima of the inner pair’s projected separation. We added the travel delay separately. The outer phase and speed come from spectroscopy. Stellar properties, orientation and approximate inner phase draw on earlier photometry. The [design](JOURNAL.md) and [three forecasts](forecast.json) were committed at `353e7e2` and `8004a1c` before the sector 91–93 results in `952b89c`. S39 and S66 timing checks were already part of calibration when the joint forecast was designated primary. Git records the order of commits and cannot prove blindness. Their shared masses and geometry make this a comparison of outer clocks, not three independent confirmations.

**Eclipse times.** We used the full-frame images for uniform sky and aperture checks across all six sectors. The SPOC inventory for TIC 261030551 has no 20 s or 120 s product in S91–93. Earth-based barycentric corrections leave a 1.3–3.0 s offset against spacecraft-corrected QLP times. We summed TESS pixels within 2.55 pixels of the target using only quality-zero cadences. In each window we fitted a symmetric profile integrated over the cadence plus a local quadratic baseline. At least 60% of each flank had to be sampled. Eighteen catalogued neighbors inside the nominal radius sum to 18.4% of the target’s Gaia RP light. The actual TESS dilution depends on color and aperture losses. Formal timing errors include a further allowance in quadrature equal to the largest shift from two aperture changes, two baseline changes or MIT’s Quick-Look Pipeline, with a 15 s minimum in 2025. These are extraction checks on the same photons. We fitted separate straight lines for each kind of minimum in every model, allowing for uncertain period and opposite shifts from rotation of the inner ellipse.

| Model on the same 31 times | Weighted RMS miss | χ² after nuisance trends |
|---|---:|---:|
| Two straight clocks | 2.188 min | 1,935 |
| Joint travel only | 2.641 min | 2,819 |
| Joint travel plus separate quadratic drifts and a common cubic | 1.268 min | 650 |
| 2023 elements + gravity and travel | 2.332 min | 2,198 |
| Gaia catalogue + gravity and travel | 1.166 min | 549 |
| Joint velocities + analytic gravity and travel | 0.466 min | 87.7 |
| **Joint velocities + numerical gravity and travel** | **0.224 min** | **20.3** |

There are 27 nominal degrees of freedom, 24 with the cubic. The errors are correlated, so χ² measures discrepancy here. We do not convert these differences into odds. Fitting an optional multiplier on the extra gravity signal gives **1.04** where the forecast is 1.00. The three-sector deletion jackknife gives a rough scale error of **0.12**. The two eclipse types separately give 1.04 and 1.03. Leaving out each entire sector while fitting the reference lines, then predicting it, gives 0.31 min combined RMS with gravity versus 7.64 min without.

### A speed check without a three-body fit

Imagine that the eclipses keep perfect time, but the pair moves farther away. Each extra second of delay then means another 300,000 km for the light to travel. The rate at which the delay grows measures the pair’s average speed away from us. Compare that rate from TESS sectors 91 to 92 with the rate from 92 to 93. Subtraction cancels any constant error in the assumed eclipse period.

| Change in rate expressed as a velocity | Primary | Secondary |
|---|---:|---:|
| Required if all the timing curvature came from distance | −57.4 km/s | −67.8 km/s |
| Distance alone, at the phase predicted by the joint spectra | +14.3 km/s | +14.8 km/s |
| Timing response including gravity, in the same units | −56.8 km/s | −65.5 km/s |

These are **equivalent** velocities. The stars need not actually accelerate by that much if the interval between eclipses changes. The two clocks sample different dates. Both exceed the full available velocity range even with alternative eclipse shapes (magnitudes 52–56 and 63–67 km/s). A bias that moves the middle sector’s timings opposite to both flanking sectors by a few minutes could still mimic the effect. This is a retrospective check on the same timing data.

### Did the stars also cover more of each other?

**Suggestive.** The third star should tilt the pair as well as change its pace. In the first 2025 TESS sector, the first and last usable primary eclipses blocked **21.26% and 22.12%** of the light. That is a 4.0% increase in depth, close to the predicted 3.8%. The secondary eclipses deepened by 5.3% against 5.0% predicted. Reversing the direction of the tilt predicts shallower eclipses instead.

This [retrospective test](JOURNAL.md#which-star-is-in-front-and-does-the-overlap-change) compares **changes** in depth. The model misses the absolute depths. It uses the same images as the timing test, and without that first sector a straight trend fits better. The result needs another well-observed close approach.

## Physical scale

| Quantity | Value and interpretation |
|---|---|
| Target | V907 Sco = HD 163302 = TIC 261030551. Gaia G = 8.55. About 1,430 light-years away (DR3 439 ± 6 pc). |
| Inner pair, adopted from Zasche et al. | 2.56 and 2.74 Sun masses, 2.53 and 2.68 Sun radii, both near 10,000 K. Separation scale 17.79 Sun radii. Orbit 3.7762049 d, eccentricity 0.008. |
| Gaia DR4 `nss_masses` | 2.180 + 2.056 solar masses and 4.237 + ≥0.803. The adopted eclipse and velocity analysis constrains the changing tilt directly. Gaia's lower 2014–19 projected velocities also depend on inclination and potentially on RVS line blending. With the Gaia inner masses and a third mass consistent with the joint velocities, the numerical RMS is 12–17 s. |
| Viewing angle | 90° is edge-on. Approximate disk fits give 73.2° in 2019, 76.66° in 2021 (published 73.37°, 76.57°/76.61°), 80.1° in 2023 and ~83° in 2025. Varying dilution alone gives 82.8–83.9° in 2025. |
| Third star | Published ~1.06 Sun masses and 26.2° mutual tilt. The joint spectroscopic mass function is 0.02575 Sun masses, implying a minimum of ~1.01 for the adopted pair. Enforcing the velocity amplitude at the assumed outer inclination gives ~1.11 and a timing RMS of 0.21 min. |
| Outer orbit | Static fit 143.89 d, eccentricity 0.459, amplitude 13.50 km/s. Allowing the outer ellipse to turn by −1.35 to +3° per year gives 143.76–144.19 d. Removing entire velocity campaigns gives ~0.30 d jackknife scatter. These are model sensitivities, not a new precision period. |

## What could overturn it?

The 2021 value of e cos ω no longer predicts the relative spacing. The secondary eclipse came roughly 15.0, 20.8 and 24.7 minutes before the midpoint between primaries in S39, S66 and the combined 2025 data. The integrated forecast gives 16.0 minutes in 2025. Separate lines absorb this mismatch. Moving the inner angle to 149–157° gives 14.5–15.0 s RMS, so the measured common swing survives.

1. **A biased eclipse center.** The two clean times flanking the predicted peak are especially important. Letting in predicted stray light retrospectively recovers the two missing central events within 2 and 17 s, but another is 73 s off. None enters the score. Alternative stellar profiles move individual centers by up to 3.5 min. Their inferred gravity scales stay between 0.97 and 1.02. The measured velocities put the lighter star behind at primary eclipse, opposite to the description in Zasche et al. §2.1. Trying both assignments changes the inferred gravity scale by less than 0.001. The velocity-based disk model moves partly sampled half-cycles 770 and 783 by −2.23 and +2.08 min. Omitting both improves the original RMS to 0.209 min. A resolved profile analysis showing the same time-dependent asymmetry in both eclipse types would weaken the interpretation.
2. **A spacecraft or brightness artifact.** Permitting separate sector jumps and slopes still leaves 0.63 min RMS for travel alone versus 0.14 with gravity. Neither library of timing errors can produce the observed gain of 2,799 even at ten times its scale. Zero exceedances in 8,192 draws per library are therefore guaranteed. This tests a limited set of systematics. Flipping the six actual half-sectors gives **1/64** as extreme, the smallest possible count. The planned sub-percent false-alarm calibration was **not achieved**.
3. **An incomplete outer orbit.** The joint velocities forecast closest approach near 3–4 May, roughly 6 days later than Gaia and 13 later than the reconstructed 2023 solution. Later fitting the phase to the eclipses moves it another 0.8 d. Only one turn in the timing curve is observed. Fresh spectra and timings through another closest approach could distinguish slow rotation of the outer ellipse from a fixed clock and check the gravity amplitude. A repeat with no common swing despite the same velocity motion would challenge this model.

## External Handoff

1. Petr Zasche and David Vokrouhlický at Charles University could compare these times with their full precession solution.
2. Brad Barlow’s CHIRON team could check the velocity zero points and add another observing season.
3. Tamás Borkovits and colleagues could test both eclipse sequences in a joint three-body light-curve fit.
4. The Gaia non-single-star spectroscopy team could examine the outer-period difference and component assignments.
5. The FRAM team could time both eclipse types across the next well-covered outer pericenter from southern sites.
