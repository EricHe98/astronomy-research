> **Why this stopped** — A gap near minimum and dark patches on either star could mimic part of the timing shift.<br>
> Complete multicolour eclipses and spectra that separate the neighbour could test whether the orbit itself changed.

# Suggestive — The interval between two eclipses appears to have changed

**Maintainer’s brief · Suggestive · Research record · 18 December 2026**

One eclipse used to arrive about 23 minutes before the halfway point between successive primary eclipses. Later it came roughly half an hour after that point. A prediction based on optical data matched newly examined Roman images. The older and newer observations make this short-period binary worth monitoring.

**Can we say the orbit turned?** A specialist would first ask whether a darker patch on a star could move the deepest part of an eclipse. It could. A gap near minimum also matters. Plausible Roman fits put the delay between about 22 and 32 minutes. The extra images cover the same two events. Spectra and complete eclipses in several colours would distinguish a changing orbit from uneven light.

![Eclipse timing measured in four groups of OGLE observations and one Roman series. The secondary eclipse changes from early to late. The Roman light curves below show the fitted centers.](spacing.png)

The vertical bars show sampling uncertainty. They exclude the model shifts discussed below. The dotted reference marks equal spacing. The two coloured curves below fit the observed dips separately.

![Roman field and measured light loss at both eclipses, showing the neighbouring star that dilutes the signal](../eclipses.png)

The upper row of these field images identifies the eclipsing peak A. The nearby peak B is the main source of dilution. This earlier imaging uses the same eclipse pair.

## Why this system is worth following

One orbit takes just 23 hours and 19 minutes. At such short periods, repeated tidal interactions can make the orbit nearly circular. For a circular orbit and symmetric stellar surfaces, the two eclipses should fall almost exactly half a cycle apart. An offset that changes sign is particularly interesting because a fixed error in the reference time moves both eclipses together.

If the orbit is slightly elliptical and its long axis turns, the stars pass each other at changing points along the orbit. That rotation is called **apsidal motion**. Measuring it can help constrain how mass is distributed inside the stars. [Previous work in the LMC](https://arxiv.org/abs/2008.08362) demonstrates the method. A [recent review of binaries with periods under one day](https://arxiv.org/abs/2609.26036) also shows how easily light curves can mislead us about eccentricity. The useful finding here is a specific, resolved system for those tests.

## Prior work and new measurements

The [2016 and updated OGLE records](../catalog.json) supply the orbital clock and eclipse depths. Neither record tabulates a sequence of secondary-eclipse timings. The zero below is a physical reference for symmetric eclipses in a circular orbit. It is not an OGLE measurement.

| Quantity | Earlier value or prediction | New measurement |
|---|---|---|
| Period | 0.9717379 d in 2016, 0.9717279 d in the update | Adopted the updated value for all groups |
| Primary / secondary depth | 0.620 / 0.074 mag in 2016, 0.638 / 0.422 mag in the update | 24.8% / 21.7% median loss in the 1.5-pixel [Roman F146 windows](roman.json), a different band and blend |
| Primary-to-secondary interval | 699.64 min for a circular orbit | About 676.9 min in 2014–20 and 731.5 min in 2023–24 |
| November 2026 timing | [Optical-only prediction](PREDICTION.md) of roughly −0.002 / +0.020 cycles for the two centres | −0.00197 / +0.01935 cycles from 136 reserved frames |
| Secondary delay | [Best zero-mean optical sinusoid](clock.json) predicted +27.95 min | Roman measured +29.83 min, with a resampling range of +25.9 to +36.7 min |

## Physical parameters

| Parameter | Value | How to interpret it |
|---|---:|---|
| Reference primary epoch | HJD 2,460,000.1305 | Updated OGLE reference |
| Orbital period | 23.3215 h | Adopted, not fitted here |
| Largest grouped optical displacement | +0.022741 cycles | OGLE I, 2023–24 |
| Projected eccentricity, *e* cos *ω* | +0.03572 in 2023–24, +0.03348 in 2026 | First-order estimate if the minima mark conjunction |
| Eccentricity scale from the fitted oscillation | 0.0383 | Assumes pure apsidal motion and the 0.02436-cycle sinusoidal amplitude |
| Candidate rotation timescale | 17.6 or 19.2 years | Sensitive to allowing a free offset, less than one cycle covered |

**How strong is the eccentricity constraint?** In a nearly edge-on orbit with symmetric eclipses, [equation 33 of Winn](https://arxiv.org/pdf/1001.2010#page=7) gives *e* cos *ω* ≈ π*D*/2. Since the magnitude of a cosine cannot exceed one, the largest observed absolute projection gives a nominal floor **e ≳ 0.036**. The [2023–24 fit](profiles.json) gives 0.03572 before rounding, with a central 95% resampling range of 0.0320–0.0395 for the projection. The best-fitting apsidal model has **e > 0.036** at its central value. The observations alone do not establish that strict inequality at 95% confidence. A shift in surface brightness could move a minimum away from conjunction and invalidate the inference entirely.

Run [eccentricity.py](eccentricity.py) to convert the saved timings, bootstrap percentiles and model amplitudes to these conditional scales. The 95% range belongs to the chosen season. It does not account for selecting the largest offset.

## Methods

We folded each survey at the updated period and fitted the two eclipse centres separately. The optical analysis used [local profiles](profiles.py) within 0.13 cycles of each expected centre, with free depth, width and shape. We subtracted the primary shift from the secondary shift and converted to minutes by multiplying by 1,399.29. We resampled entire OGLE nights 800 times and used blocks of three usable Roman exposures to preserve short-range correlations. We fitted alternative clocks to the optical data, then checked their predictions with the reserved Roman exposures. The [reduction instructions](REPRODUCE.md) cover the mask, profile and alias tests.

## Error budget and review status

The table gives within-survey resampling ranges. Alternative Roman profiles and apertures move the fitted delay down to 22.3 minutes, below the nominal 25.9-minute lower endpoint. The 136 frames cannot measure event-to-event scatter. Dropping one optical season changes a forecast by about 21 minutes. Neither a single formal interval nor the conditional eccentricity estimate captures all these effects.

A timing survey in *Monthly Notices of the Royal Astronomical Society* would need repeat eclipse pairs, a test for surface structure and an independently selected sample of short-period binaries. Complete multi-colour ingress and egress plus radial velocities would reopen the orbital interpretation of this example.

This review applies the later reporting standard retrospectively. No pre-observation science or story score is claimed.

## What the observations say

The [earlier Roman localization](../README.md) showed that both dips occur at the same light peak, 0.62″ from a bright contaminating neighbor. The [updated OGLE catalog](https://www.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/ecl/) gives a period of 0.9717279 days. Half of that is 699.64 minutes. We fitted the two dips separately and subtracted half a cycle from the primary-to-secondary interval. We call that signed difference, expressed in orbital cycles, **D**.

| Observations | Measurements | D (cycles) | Offset (minutes) | Central 95% resampling range (minutes) |
|---|---:|---:|---:|---:|
| OGLE I, Mar 2010 – Mar 2014 | 618 | +0.00122 | +1.7 | −9.4 to +11.9 |
| OGLE I, Aug 2014 – Mar 2020 | 293 | −0.01628 | −22.8 | −34.3 to −13.3 |
| OGLE I, Aug 2022 – May 2023 | 2,453 | +0.01688 | +23.6 | +20.4 to +27.1 |
| OGLE I, Aug 2023 – May 2024 | 2,406 | +0.02274 | +31.8 | +28.5 to +35.2 |
| Roman F146, 29–30 Nov 2026 | 136 | +0.02132 | +29.8 | +25.9 to +36.7 |

Each optical row pools the available observations over its date range. It is not a timing for each individual orbit. The table counts all measurements in the groups, including points outside the fits. The optical intervals resample whole observing nights. Roman resamples blocks of three usable exposures. Neither range includes every possible systematic error.

Roman caught the **secondary first** and the next primary 669.82 minutes later. That is 29.83 minutes *shorter* than half an orbit, equivalent to a late secondary in the table's convention. The two fitted centers on the heliocentric UTC-based scale are HJD 2461374.65841 and 2461375.12356. The digits permit recalculation. The measurement uncertainty is several minutes.

## What was tested on fresh data?

The pattern emerged while examining the earlier localization study. All OGLE light curves and 123 exposures of the same Roman eclipse pair were already available. The [optical screening plan](PLAN.md) required an early-to-late change exceeding 0.010 cycles and five bootstrap standard deviations, with agreement in direction between two methods. From the first to the last optical group the change was **+30.1 minutes**, with a night-resampling standard deviation of 5.6 minutes. This was an exploratory screen on a selected system. The larger sign reversal between the middle and late groups is a separate descriptive comparison.

We then [recorded a prediction](https://github.com/EricHe98/astronomy-research/commit/81a4fa7) and selected **136 unopened WFI14 exposures** by pointing and time. The prediction placed the primary near −0.002 cycles and the secondary near +0.020 relative to their nominal centers. The [measurements](roman.json) gave −0.00197 and +0.01935. All six [predefined checks](PREDICTION.md) passed.

- The smaller aperture retained all 136 measurements. The fits used 65 around the primary and 68 around the secondary, with at least 31 on each outer flank. At least 25 comparison stars contributed to each exposure at either radius.
- The two radii and three symmetric profile fits give offsets from 29.4 to 31.6 minutes. The neighboring peak changed by less than 0.3% in the nominal test.
- These are independent detector samples of the **same events**. The optical and infrared observations come from different surveys and different years. The Roman subsamples alone cannot establish recurrence. The failed depth checks in the earlier localization study remain failed.

## Could something else produce this pattern?

**Sampling near a one-day period.** [Tests at the actual observation times](diagnostics.json) preserved the cadence and eclipse shapes, allowed a shared shift each season and imposed constant D of either zero or 0.020. None of 500 synthetic first-to-last changes under either model reached the observed change. These conditional simulations exclude many simple sampling artifacts. They do not give a survey-wide probability. Solar-day, sidereal-day and annual aliases predict the held-out optical fluxes less well. Doubling the period fits almost as well, as expected when a model can repeat the same pattern twice. Both odd and even cycles show the reversal separately.

**Seasonal coverage and crowding.** Requiring an observation near the other eclipse within 15 days retains a middle-to-late reversal from −0.0135 to +0.0227 cycles. Masking the predicted eclipses of OGLE-LMC-ECL-12694, the nearby binary, gives −0.0145 and +0.0222. [Time overlap checks](overlap.json), [separate profiles](profiles.json) and crossings at several brightness levels all support the change. The much sparser OGLE V data do not independently measure both late centers.

**Missing measurements near minimum.** One gap in the reserved Roman data runs from 27 minutes before the fitted primary center to 2.4 minutes after it. When the two wings can have different widths, the inferred offset falls to 24.9 minutes, or 22.3 with the larger aperture. Adding the already inspected images fills some gaps and gives 29.3 and 31.7 minutes under that same asymmetric fit. These [post-test checks](gaps.json) illustrate the sensitivity to shape. The positive sign is more secure than the precise number of minutes.

**Surface brightness.** Unequal wings move the first OGLE estimate by about 17 minutes. The middle and both late estimates retain their signs under that model and after removing smooth orbital modulation outside eclipse. [The tests](asymmetry.json) cannot remove every effect of evolving bright or dark regions. [Starspots can mimic opposing timing shifts](https://arxiv.org/abs/1305.4639) in some binaries. A second unresolved variable closer to the eclipsing peak than Roman can distinguish also remains possible.

## What would settle the orbital interpretation?

A sinusoid fitted to the optical fluxes alone favors a period near 17.6 years. Allowing an arbitrary mean moves it to 19.2 years. The optical record covers less than one such cycle. A quadratic change in spacing also fits much of the optical trend. Removing one dense season changes the sinusoid's November 2026 extrapolation from about +28 to +7 minutes. The [model comparison](clock.json) gives no secure precession period.

For scale, if the system is nearly edge-on and each minimum traces conjunction, the [first-order timing relation](https://arxiv.org/pdf/1001.2010#page=7) gives e cos ω ≈ πD/2, about +0.033 in 2026. This conditional estimate combines eccentricity and orientation. It is not an orbital solution.

**A useful next observation is a well-sampled pair of eclipses in late 2029.** The two candidate clocks disagree on whether the secondary eclipse should still be late by then. The difference between those scenarios is not a forecast interval. Resolved measurements of both wings, recorded in multiple filters, would test the predicted turnover and whether the shift depends on wavelength. Spectroscopy that separates the nearby star could test eccentricity directly.

[How to reproduce the analysis](REPRODUCE.md) · [Prior work, archive checks and journal](JOURNAL.md) · [Original localization report](../README.md)

The catalog identification predates this study. We found no earlier report of this object's changing eclipse interval in the sources searched. Discovery priority remains unverified.
