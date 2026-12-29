# GX 301−2 · How a neutron star’s motion can look like a change of spin

A neutron star flashes about once every eleven minutes. Every six weeks it sweeps past a blue hypergiant, catches gas and brightens. Just before the flare, the flashes seem to speed up. That pattern helped make the case that the neutron star spins **backwards** relative to its orbit.

**Probable · Much of the apparent surge comes from orbital motion.** The pulse archive already subtracts the effect of the star approaching and receding. If that correction is a couple of days out of step, it can leave a large, spurious change in the measured spin. A clock built from earlier Swift flares and a published INTEGRAL passage time predicts almost exactly the distortion in later Fermi pulses. It uses no Fermi frequencies. A gas stream that gives the star the same kick every orbit predicts those pulses less well.

**Inconclusive · Which way it spins, and exactly how fast the orbit shrinks.** The best joint pulse fit and Swift flares separately favor about a minute lost per year. The pulse estimate changes sharply when we exclude the flares. Both measurements depend on how the gas behaves. Neither settles the direction of rotation.

![The neutron star orbits Wray 977. Timing offsets favor slower decay. Later Fermi pulse rates follow a distortion predicted by earlier Swift flares, and removing it reduces the pre-flare spin-up.](motion.png)

*A* shows the orbit from above. *B* shows passage times relative to a steady orbit fitted on earlier pulses. Flares are shifted by the early fitted lag. Bands show one-year deletion scatter in the pulse forecasts. *C* compares the same later Fermi frequencies with a prediction from a different telescope and with a repeating spin pattern learned from earlier Fermi data. *D* shows how the inferred spin derivative changes. Points in C and D share photons. Bars are conditional on the clocks and group data by orbit. The [journal](JOURNAL.md) gives the larger errors from retraining.

## What the earlier work found

| Question | Published evidence | This test |
|---|---|---|
| What orbit does the monitor remove? | [Koh et al. 1997](https://doi.org/10.1086/303929) measured a 41.498 d orbit with BATSE. [Doroshenko et al. 2010](https://arxiv.org/abs/0907.3844) linked earlier passages to INTEGRAL and obtained a period derivative of −3.70 ± 0.50 in units of 10⁻⁶ s/s, about 117 s lost per year. [Fermi](https://gammaray.msfc.nasa.gov/gbm/science/pulsars/lightcurves/gx301m2.html) uses that faster decay. | With that exact correction, the best common shift of the later pulse data is **+2.27 d**. Even giving the faster rate a new starting time and period leaves a +0.68 d shift. |
| What do the flares say? | [Manikantan et al. 2024](https://doi.org/10.1093/mnras/stad3090) found −1.98 ± 0.28 from flare peaks across five monitors, about 62 s/yr. Their Fig. 5 quotes 2.7σ ranges. They used BATSE and Fermi pulsed **flux**, among other data. | We fit pulse **frequencies** from 1991–2026. Separately, the 2005–26 Swift hard-band recurrence gives −1.82 ± 0.47 using annual groups. The earlier Swift years overlap that paper. |
| Does the flare reverse the torque? | [Mönkkönen et al. 2020](https://doi.org/10.1093/mnras/staa906) inferred backwards rotation from spin-up before and spin-down after the flare. They tested orbital uncertainties. [Liu 2020](https://arxiv.org/abs/2006.09632) argued for forward rotation from infrequent disk episodes and proposed reflected X-rays. | We test the accumulating orbital error against later data. The apparent spin contrast nearly vanishes with a clock calibrated independently of Fermi. A residual waveform remains. |

The contribution is the two-way forecast and its effect on the spin interpretation. This is a reanalysis of a known pulsar. Priority for this particular comparison remains unresolved.

## Which clock predicted the next four years?

In our recorded commit sequence, the [design](https://github.com/EricHe98/astronomy-research/commit/6d5fe9d6ca32a5fc9c5f0841362e38aa15b6880b) and [numerical pulse forecasts](https://github.com/EricHe98/astronomy-research/commit/bd36ce5b87007d15939bf59991fe179095665b2b) precede scoring the later data. The **reverse test** using Swift to predict the effect on spin was developed afterwards. The dates were already public.

| Clock trained through MJD 59927 | Fermi cost | Fermi shift (d) | Swift cost | Swift shift (d) |
|---|---:|---:|---:|---:|
| Free decay | 1,276.3 | −0.06 | 0.489 | +0.16 |
| Slower published rate | 1,274.9 | +0.09 | 0.519 | +0.34 |
| Faster published rate | 1,322.6 | +0.68 | 0.756 | +0.99 |
| No decay | 1,325.3 | −0.59 | 0.534 | −0.40 |
| Monitor as supplied | 1,842.2 | +2.27 | 1.066 | +1.58 |

Lower cost means smaller squared misses. A positive shift means the data arrived later than forecast. No shift was applied to earn the scores. Each rate got its own epoch and period fit except the supplied monitor. The Fermi column uses the larger 0.25 µHz noise floor. Swift tests the original 0.08 µHz pulse forecasts, giving each its own early flare shape and lag. Both versions and per-orbit scatter are in the [replay](REPRODUCE.md).

The original free clock beat the refitted faster rate in **22 of 25** well-covered later Swift cycles. The faster clock missed by **0.99 ± 0.23 d** across the stack, allowing for retraining and two-year deletions. Fermi alone is less decisive, with **21 of 35** pieces favoring the free fit. Both prefer it to a steady orbit in total cost. These are comparisons of specified forecasts. They do not measure the odds of a physical model.

## What happens to the spin-up?

We used **only Swift through the cutoff** to measure the recurrence period and drift of the flares. We anchored closest approach to INTEGRAL at MJD 53531.65, kept Koh’s orbital shape, and predicted the error left by the monitor. Fitting an overall multiplier to the later Fermi distortion gives **0.97 ± 0.15** where 1 means the full prediction. Allowing a common timing shift gives **0.00 ± 0.37 d**. Neither adjustment is used in Panel C. These errors include deleting and refitting whole years or pairs of years. They assume the gas stream keeps its phase.

In units of 10⁻¹³ Hz/s, three days before the expected flare the mean apparent change is +20.4 and at the peak it is −21.1. **The contrast drops from 41 ± 11 to 2 ± 6** with the Swift-based correction. This is a difference of two rates of change, measured on identical Fermi intervals. With a five-harmonic repeating spin pattern allowed in *both* models, the later pulse cost still falls from 1,445 to 1,257. Letting that pattern change between years could absorb real motion too.

This does not reconstruct the exact 2020 analysis. Over its date range we get +8.6 before and −4.4 after the peak in today's archive, changing to +0.8 and +7.9. We used different bins, retained spin excursions and lack a frozen copy of the authors’ input. Their physical conclusion merits a fresh pulse-arrival fit with an independent orbit.

## Physical scale and error budget

| Quantity | Value and limits |
|---|---|
| System | BP Cru, Gaia DR3 6054569565614460800. Parallax 0.2506 ± 0.0160 mas, about 13,000 light-years by direct inversion. No zero-point adjustment. |
| Blue hypergiant | Wray 977, about 18,100 K, radius near 62 solar radii, estimated mass 39–68 Suns. [Waisberg et al. 2017, Table 1](https://doi.org/10.3847/1538-4357/aa79f1). |
| Pulsar orbit | Eccentricity 0.462, projected radius 368.3 light-seconds, velocity amplitude about 218 km/s. At 50 solar masses total, separation ranges from about 0.46 to 1.26 au. |
| Fixed-shape pulse fit | Passage MJD 53531.82 ± 0.11, period 41.4770 ± 0.0011 d there, derivative −1.74 ± 0.54 in 10⁻⁶ s/s. One-year deletion errors. This would shorten the period by 55 ± 17 s/yr and the semimajor axis by about 1,300 km/yr at fixed mass. |
| Main systematic | Moving the spin-fit boundaries or cutting high spin variation gives −1.18 to −2.50. A separate BATSE phase gives −0.99 ± 0.88. Removing intervals touching a 2.9-day window around the flare gives **−4.14 ± 0.81** and leaves just 15% of the local timing information. These spreads exceed the quoted statistical errors. |

## Methods and strongest objection

**Pulses.** Of 746 BATSE intervals, 615 have usable detections. Fermi adds 2,393. Separate straight lines absorb the unknown spin and its drift in 41.48 d pieces with at least four points. The combined fit retains 3,002 frequencies. The test period evolves as `T(n) = T₀ + P₀(n + ½ Ṗ n²)`. For each interval we average the Kepler light-time derivative across the observing span. If the archive removed velocity `v₀` and the trial orbit has velocity `v` in units of light speed, the expected fractional residual is `(v₀ − v)/(1 + v)`. We project the same local trends out of the model and the data. The working cost is a weighted sum of squares. It is overdispersed even with the larger noise floor (5,153 for 2,533 degrees of freedom), so we use blocks for uncertainty.

**Flares.** Of 7,095 Swift/BAT 15–50 keV daily bins, 6,979 pass quality checks. We fit eight harmonics to the earlier days and allow a new baseline and nonnegative amplitude per later cycle with ≥24 days. The cost sums squared count-rate residuals, in (counts cm⁻² s⁻¹)². The last qualifying cycle ends in January 2026. The separate direct recurrence fit uses a common waveform and free baseline per cycle. The forecasts use only earlier data for training. The direct fit uses all qualifying years.

**Could the gas fool both clocks?** Yes. Flares track the densest wind, which can move. Infall can change the star’s spin and alter pulse shapes. With only Swift data after MJD 55058 (August 2009) the fitted derivative falls in magnitude to −0.34 ± 0.51. BATSE alone even favors lengthening. A stable repeating response cannot explain the full later Fermi distortion, but a changing response is still viable. A multi-epoch orbital solution from pulse arrival times with variable torque and optical velocities would test the correction without using flare times. The [journal](JOURNAL.md) records the failed and incomplete checks.

## External Handoff

1. The Fermi/GBM Pulsar Project at NASA Marshall could compare pulse arrivals with both clocks before updating any orbital correction.
2. Juhani Mönkkönen and colleagues could repeat the original torque analysis with its actual spin-up exclusions and pulse templates.
3. Hemanth Manikantan and colleagues could test the early Swift lag in independent hard and soft MAXI observations.
4. The VLTI/GRAVITY BP Cru team could test periastron phase with a multi-epoch orbit and absorption-line velocities.
5. If the spin contrast survives an independently measured orbit, model its torque and scattering. If it disappears, reconsider the spin-direction inference.
