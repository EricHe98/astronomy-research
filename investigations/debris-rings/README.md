# ZTF J0328−1219 · A dead star’s 11.37-hour rhythm across nearly two months

**Established — the repeating dimming.** In September 2026 a white dwarf about 142 light-years away followed a distinctive routine. Its light sank to a deep minimum, recovered partway, dipped again, then rose sharply. We used that shape to predict what a different telescope would see. The October measurements still lined up with the September prediction, across a span of about a hundred cycles. In November and December the prediction failed.

**Probable — the obscuring debris produced a weaker signal over time.** The signal decreased within each TESS camera. Palomar measured a drop from about 28% to 15% in the strength of the repeating wave. Measuring the same images another way gives a smaller drop, from 21% to 14%.

**Inconclusive — how many bodies made it.** Four previously reported dips could equally well be every third trip around the star on one orbit or every second trip on another. A telescope several time zones away could catch the missing return.

[Vanderbosch and colleagues](https://doi.org/10.3847/1538-4357/ac0822) discovered the recurring transits. [Siyi Xu’s Webb program](https://www.stsci.edu/jwst-program-info/download/jwst/pdf/12507/) already gave **11.35 hours** and dips up to 35% in its March 2026 overview. We tested how long this rhythm could predict **later** dimming on another telescope. We cannot connect individual clouds back to March. Priority for the comparison remains unresolved.

![TESS saw the same two dips on two cameras. Palomar followed the prediction in September and October but scattered around it later. The last panel shows where two possible orbits coincide during the four reported observing nights.](debris.png)

*Read across the middle row. The curve comes from space. The points come from Palomar. Only the height of the wave and a baseline for each filter are fitted on the ground. The dotted October-strength comparison in E shows what persistence would look like. C and D use separate brightness measurements centered on the star in each image (PSF photometry). E uses the same fixed-position method for both the late data and the October reference. A uses a different flux normalization for each camera. B shows where the varying light came from, with the color scale shared. F uses both months. G is a reconstruction of observing times from 2025, with no fit to the original brightness readings.*

## What changed

| Earlier measurement | This test |
|---|---|
| [Vanderbosch et al. 2021, Table 5](https://arxiv.org/abs/2106.02659) found two periods, called A and B. In 2018 they measured 9.9314 and 11.549 h. In 2020 they measured 9.9243 and 11.162 h. | Searching 6–14 h without supplying those periods returns 9.934 and 11.261 h in 2018, missing the reported secondary, then **9.924 and 11.162 h** in 2020. |
| [Aungwerojwit et al. 2024](https://doi.org/10.1093/mnras/stae750) found a fade of roughly 0.3 mag between 2011 and 2015. [Gary & Kaye](https://doi.org/10.3847/2515-5172/ad5d71) saw nearly equal depths in two optical colors. [Korth et al.](https://doi.org/10.3847/2515-5172/ae9e29) found similar dips in the i band. | We measure repeating structure within each month. The long-term mean and an absolute extinction curve are outside this test. |
| [Guidry et al. 2026, Table 1 and Fig. B.2](https://arxiv.org/abs/2611.13136) saw A and B exchange dominance in 2025. B was 11.17 ± 0.07 h. A possible third period C was 7.64 ± 0.04 h for four nights. | B dominates twice in 2026. A second peak near 10.02 h fails one repeatability check. C fails in both cameras. We could easily miss four nights of C. |
| [Webb program 12507, p. 2](https://www.stsci.edu/jwst-program-info/download/jwst/pdf/12507/) gives 11.35 h. [Mathur’s unreviewed February Webb analysis](https://doi.org/10.5281/zenodo.25104175) reports warm silicate emission. | **11.34–11.38 h** across time splits and waveform fits. The agreement with 11.35 h is good. A shift of one physical body from the 2025 orbit remains unproven. |

## Why the October prediction matters

We call September 11–October 4 “September” and October 5–31 “October” after the usable TESS dates. Gaps in each window last up to several days. In our recorded commit sequence we specified the numerical September prediction before opening October, then fixed the Palomar comparison before analyzing its photometry. The [journal](JOURNAL.md) separates those steps from the later checks.

| Test of the dominant wave | September · sector 108 | October · sector 109 |
|---|---:|---:|
| Period from each camera, hours | 11.3698 ± 0.0067 | 11.3781 ± 0.0109 |
| TESS fundamental, % of corrected median | 19.5 ± 1.4 | 4.84 ± 0.77 |
| TESS amplitude in a common 2.2-pixel radius, electrons/s | 5.41 ± 0.44 | 2.59 ± 0.45 |
| First → second half, same camera, electrons/s | 6.01 → 4.68 | 3.32 → 1.93 |
| Palomar at the star’s position, % of reference | 28.4 ± 2.0 | 15.2 ± 2.7 |
| Palomar forced signal, % of its reference | 20.6 ± 1.5 | 14.5 ± 2.3 |

A fundamental is the smooth wave that repeats once per cycle. Its amplitude is half its peak-to-trough range. The October low point of that wave came **0.033 cycles early**, about 23 minutes. This is a phase comparison. The individual clouds have irregular edges, and the deepest instant can shift. Keeping September’s phase saves 714 units of residual scatter in October. Allowing any phase saves 746. Even with free phase the older 11.162, 11.17 and 11.549 h periods save only 96, 84 and 88. The approximate 11.35 h period does well at 705. These are scaled reductions in squared residuals, with no chi-square probability attached.

For a harder retrospective comparison we gave **each** period six harmonics in September and carried those curves unchanged into October. After removing slow trends and the two other fitted periods in TESS and per-filter means at Palomar, with a free positive scale, 11.3698 h explains 32% of the remaining October TESS variance and 65% of the Palomar variance at the star’s position. At 11.35 h those numbers are 21% and 52%. Neither 11.17 nor 11.162 h explains more than 3% in either telescope. The evidence separates the two families much better than it separates 11.35 from 11.37 h.

## How much did it fade?

A raw comparison of corrected TESS percentages would suggest a fourfold drop. The corrected median itself rose from 32.4 to 57.5 electrons/s and a TESS pixel spans 21 arcseconds. Nearby light and camera response matter. We therefore measured the oscillating light in the detector images. Within each camera we allowed both the shape and the phase to change halfway through. The fitted amplitude fell by **1.33 ± 0.36** and **1.39 ± 0.35 electrons/s**, respectively. This retrospective check retains the direction at all three aperture sizes. It is the strongest evidence for weakening.

**The ground test cleared the planned threshold.** We retrieved all 102 Zwicky Transient Facility image catalogues. Of the 86 exposures in the two windows, 82 passed the cuts, covering 22 and 16 nights. The wave weakened in all three colors. The pooled drop of 13.2 ± 3.4 percentage points is 3.9 times the night-based uncertainty. No comparison star among 30 on those images gave a signal larger than 1.6%. No random shift of the nights in 8,192 trials per month matched the predicted pattern.

The row labeled “forced” uses a second extraction of the same exposures at a fixed position. That position is about 1.6 arcseconds from the moving star. The drop shrinks to 6.1 ± 2.8 points. The difference between methods is why we report **probable weakening** and give both scales. Neither amplitude is the fraction of all dust lost.

The ground test establishes the **average pattern**. Only 13 and nine nights in the primary reduction overlap the good TESS measurements closely enough to check individual fluctuations. They show positive correlations after subtracting the pattern, but the October test missed its ten-night minimum.

Projecting the October shape into the later Palomar forced photometry gives **2.6 ± 3.4%** in 53 usable measurements on 28 nights. Of 8,192 random shifts of the nights, 1,826 score at least as well. Two alternative TESS periods fail too. The later observations still sample both predicted highs and lows. Dust could thin out, spread around the orbit or simply fall out of step. The failed forecast cannot distinguish them.

## The missing dip that would decide between two orbits

The 2026 Palomar series has a striking second peak at **7.71 h**. Put a wave containing only the TESS B pattern at the actual observing times and the same peak appears. A telescope observing mainly at night can confuse a wave with one that fits in one extra cycle per day. Subtract the predicted B shape and the maximum variance explained anywhere from 7.50 to 7.80 h drops from 46% of the original variance to 13% of the much smaller residual variance.

There is a separate, exact ambiguity in the four-night 2025 example. **Three trips of 7.64 hours and two trips of 11.46 hours both take 22 hours 55 minutes.** Starting at the reported phase near 0.6, the four centers fall inside the reported observing runs on October 29–November 1. Every intervening center falls outside. The next two nights also miss the centers. The nearest miss is only 19 minutes, so the wings or the exact timestamps could matter. We reconstructed the observing windows, without fitting those light curves. We have neither disproved C in 2025 nor measured an 11.46-hour orbit.

If a similar dip returns, observe continuously for at least 13 hours starting just before it, preferably at two longitudes. Look again **7 h 38 min and 11 h 28 min after that dip**. Repeating the sequence would guard against a single missed or changing cloud.

## Physical scale and competing explanations

| Quantity | Value and interpretation |
|---|---|
| Star | Gaia DR3 5161807767825277184, TIC 93031595. G = 16.62. Parallax 23.04 mas gives about 43.4 pc or 142 light-years by simple inversion. |
| Atmosphere and size | [Guidry et al., Table 2](https://doi.org/10.3847/1538-4357/aec146) give 7,310 ± 100 K, 0.662 ± 0.020 solar masses and 0.0107 ± 0.0002 solar radii. |
| If 11.37 h is circular orbital motion | Radius 2.23 ± 0.02 solar radii, about 1.55 million km. Speed about 238 km/s. A nominal 11.17 h orbit is only 1.2% smaller in radius. |
| Duration | A point crossing the stellar diameter at that speed takes about 63 seconds. Each hour of obscuration spans about 857,000 km along a circular path. An extended distribution of obscuring material naturally gives hours of changing light. |
| Temperature and survival | A perfectly absorbing, uniformly reradiating grain there would be about 360 K. Smaller grains can be hotter. The fluid Roche estimate of Vanderbosch et al., Eq. 1 gives a minimum density near 1.2 g/cm³ for a strengthless circular parent. Neither its composition nor its survival is measured. |

**Could this be a rotating star or a moving blend?** The measured centers of the variations lie within 0.13 pixel of the propagated white dwarf on both detectors. A faint star 10 arcseconds away is unresolved by TESS. It supplies only about 4% as much Gaia G light. Palomar resolves both it and a redder neighbor 38 arcseconds away. The absolute signal changes within each camera, and the much shorter ten-hour wave does not change in proportion. A single rigid star with permanent spots would struggle to do that. Evolving spots are harder to exclude. The established circumstellar gas and changing transit shapes favor debris. A month-long, stable 11.37-hour modulation of stellar spectral lines even when the dips are gone would challenge that interpretation.

## Methods and uncertainty

- **Selection.** One known system, all four TESS seasons. The 2018 full-frame data and 2020 two-minute series calibrate the search. For 2026 we retain 11,658 and 11,930 two-minute readings in 2,395 and 2,459 ten-minute bins. A 20-second remeasurement shares the photons. It gives 11.369 and 11.372 h.
- **Search.** Fit slow piecewise-linear trends and a sinusoid for each proposed family, allowing the other two their first three harmonics. Fit frequencies iteratively. For each band reverse residual signs by whole one- and two-day blocks, scanning the band again on every draw. Require gain ≥25 and at most 26 of 8,192 draws as strong in **both** block sizes and cameras, plus agreement within one independent frequency interval. B passes. A fails at 91, C at thousands. Field stars, exact two-day counts and injection losses are in the [journal](JOURNAL.md).
- **Uncertainty.** Use the larger error from deleting successive two- or four-day blocks for the space measurements. Different half-season and harmonic fits set the wider period range above. Palomar errors delete entire nights. In each month a six-harmonic TESS template fixes the shape and phase. Each ground filter gets its own constant, with a shared amplitude. Repeated reductions of one exposure count once. The reported scatter does not cover arbitrary evolution of the source.
- **Replay.** [Instructions, inputs and units](REPRODUCE.md) · [offline data](observations.npz) · [numerical checks](verify.py). All three proposed signals and the failed late test are included.

## External Handoff

1. Joseph Guidry and the RVO and HAO observers could check the time-stamped 2025 light curves for the two predicted sets of dip wings.
2. Siyi Xu and the JWST 12507 team could compare the February infrared transit profile with the later optical shapes.
3. Zachary Vanderbosch and colleagues could test for a recurrent 11.35–11.38 h state in their longer optical record.
4. Two observatories at different longitudes could cover both predicted returns after a new deep dip and repeat the sequence.
5. A repeat only at 7.64 h would support a separate short orbit. A repeat only at 11.46 h would favor the longer one. Missing both would leave the identification open.
