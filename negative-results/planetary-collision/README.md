> **Why this stopped** — TYC 5360-1167-1 really faded. The infrared test depends on image interpolation, and the star had a bright dust disc and deep dips years before 2019. A planetary collision remains **inconclusive**.<br>
> **What could reopen it** — Spectra during and outside a dip could expose accretion. Simultaneous optical and resolved infrared monitoring could test whether fresh dust appears before a new fade.

# A dusty star that keeps fading · Inconclusive evidence for a collision

A collision between growing planets could throw hot dust into orbit. The dust would shine in infrared light and might later block our view of the star. We checked 5,243 stars for long fades and followed the eligible ones in infrared light. The search recovered [HD 166191](https://arxiv.org/abs/2203.02366), a published impact candidate. **We found no convincing new collision.**

One result is worth keeping. A star in Lepus, about 2,160 light-years away, lost a typical **12% of its visible light** in the daily bins we could check in spring and summer 2019. A second telescope saw it too. Its infrared light rose in the same year. We fitted the star and its neighbour separately in a decade of infrared images. The extra light falls close to the fading star. The crucial missing observation is an infrared measurement during the 131 days spanned by the main Gaia dips.

- **Established** — Repeated, almost colourless fading. Gaia and ASAS-SN agree. Earlier ASAS observations show similar episodes in 2001 and 2005.
- **Probable** — Infrared brightening associated with this star. The September 3.4 µm change reaches 3.02 times the empirical scatter with bilinear interpolation and 2.15 with a stricter mask and cubic interpolation. The four-measurement test is fragile.
- **Inconclusive** — A new impact. Changes in an existing disc can both obscure the star and alter how much starlight the dust absorbs. The data cannot establish their order.

![ASAS-SN and Gaia dimming, a decade of infrared changes, the retrospective rank, and two September difference images with the star and neighbour marked](figure.png)

*In A, dashed lines mark WISE observations. The three off-scale losses are 0.64, 0.93 and 3.23 mag. The first two markers overlap. In B, we separate the markers by 26 days for legibility. Both bands were measured together. In C, a higher score requires both colours to brighten twice. In D, red marks extra light near the circle. The cross marks the neighbouring star. East is right.*

## What was already known

This star is **TYC 5360-1167-1**, also TIC 317603510, Gaia DR4 2995576720721521280, 2MASS J05543998−1447038 and Peyton-2. Several public analyses from December 2026 report this star. We independently selected it in the survey and then used those reports during follow-up. The ASAS-SN data below come from Kim’s deposit. **We claim no discovery priority.**

| Earlier record | Earlier measurement | Check here |
|---|---|---|
| [Olafson, bright sample](https://github.com/carson-olaf/gaia-dr4-deep-dimming/blob/230c4144d00df0ee52d2c981429637c91cdcf6ea/verify/arm2_bright_vetted.csv) and [Kochenin, all-sky sample](https://github.com/YourKey/gaia-dr4-anomalies/blob/d7acba0f4832604863311d03ddd11f58fc8761e1/data/allsky_meta.csv) | Included among 344 and 1,807 stars respectively | Fourth by the original W2 statistic, second of 951 under the retrospective rule |
| [Kochenin, infrared steps](https://github.com/YourKey/gaia-dr4-anomalies/blob/d7acba0f4832604863311d03ddd11f58fc8761e1/data/ir_steps_meta.csv) | 2019.15 step, +5.95% and +7.90% in the blended light | Separate fits to both stars, two seasons below |
| [Kim, JJS-DIP-DY-K, 25 December version](https://doi.org/10.5281/zenodo.25629309) | 12 faint Gaia transits, renewed fading in 2026 and an infrared rise | 12 transits in six groups, plus 24 ground-based daily bins in the shorter fixed window |
| [Peyton, version 3, 26 December 2026](https://www.alphaxiv.org/abs/2612.peyton-survey-unseen-lens-dusty-star-oddities) · [data at 91f9f90](https://github.com/ogienet/peyton-survey/tree/91f9f906c80a1294e5eaf218547c985372fc1523/data_release_1/lightcurves) | Planet Hunters TESS volunteers apalsikar and Enceladusmoon flagged December 2020 and January 2021 dips on 12 and 14 February 2021. Peyton retained December, questioned January and traced dips back to 2001. Deblended unTimely flux up about 11% in February 2019 in each band | From individual WISE frames, +10.5% and +9.6% relative to February 2018. Reference levels differ. Both methods share the WISE photons. |

## What decided the follow-up

### Visible light

We froze the interval at the centres of the first and last qualifying Gaia bins, 1 April to 11 August 2019. ASAS-SN measured a median **0.134 mag** fade in 24 integer BJD−2400000.5 bins, compared with 189 reference bins in the same cameras. These bins can split a local observing night. The empirical scatter was 0.018 mag. Including flagged detections gives 0.124 mag in 32 bins. An 82-day gap leaves the duration of any individual dip uncertain.

Gaia measured 12 faint transits between 1 April and 6 October. The median change in blue minus red was −0.001 mag in the 11 with both colours. The nearby star changed by just +0.001 mag in Gaia G. Separate Gaia measurements on 3 March were near normal after the February infrared visit. ASAS-SN also recorded earlier short lows. Picking the first Gaia dip as the onset would create a misleading sequence.

### Infrared light

A star 6.42 arcseconds northwest lies about one WISE resolution element away. The catalogue treated the pair as one source in 322 of 326 single-exposure rows. We fitted both positions in each half-year visit using ten local stars to measure the response to a point source. We then subtracted the previous year’s image, allowing the response to change. We let the extra light choose its own position.

| 2019 visit vs same season in 2018 | Target change | Neighbour change | Offset of extra light from target | Change / empirical scatter |
|---|---:|---:|---:|---:|
| 25 Feb · 3.4 µm | +10.5% | +1.4% | 0.41″ | 5.05 |
| 25 Feb · 4.6 µm | +9.6% | +0.03% | 0.40″ | 3.61 |
| 23 Sep · 3.4 µm | +6.3% | +1.7% | 0.40″ | **3.02** |
| 23 Sep · 4.6 µm | +10.1% | +2.0% | 0.30″ | 3.77 |

We required four changes above three times the empirical scatter, each within 2″ and with no comparable neighbour explanation. After freezing that rule we chose the larger of the field and off-event target scatters. With bilinear interpolation all four pass, one narrowly. Moving the signal to the neighbour leaves 2.6–6.4 times more squared residual. A second reduction requiring 16 valid pixels per interpolation still localizes every rise within 1″, but September falls to 2.15 and 2.98 times the scatter. Pixels and overlapping annual differences are correlated. These ratios are descriptive and cannot be multiplied into a detection probability.

### Physical interpretation

| Quantity | Evidence and limitation |
|---|---|
| Distance and brightness | DR4 parallax 1.509 ± 0.014 mas gives 663 ± 6 pc by direct inversion, about 2,160 light-years. G = 11.45, BP−RP = 0.39. |
| Star | DR4 gives 7,832 K and log g = 4.18. DR3 FLAME estimates 1.71 solar masses, 1.73 solar radii and 10.2 solar luminosities under a single-star model. Conflicting spectroscopic parameters make the age unreliable. |
| Obscuring area | A 0.134-mag loss blocks 11.6% of the light, equivalent to an opaque patch of radius 0.34 stellar radii for a uniformly bright star. A diffuse cloud could be larger. |
| Pre-existing dust | AllWISE W3 = 6.59, W4 = 3.86 mag. Relative to a 6,200–8,000 K blackbody normalized at 2MASS J, this is roughly 37–48 times the stellar flux at 12 µm and 390–510 times at 22 µm. Integrating the blended 3.4–22 µm excess gives roughly 4–6% of the stellar luminosity. This is a scale for the old dust, not a resolved bolometric disc measurement. |
| Extra emission | The February rise is about 2.5 and 2.0 mJy. A single added blackbody gives roughly 1,820 K then 900 K in September. The allowed colours overlap widely. There is no measured cooling trend. |
| Radial velocity | Of 38 Gaia velocities, five during the extended faint interval have median 36.5 km/s and 33 outside have median 35.5 km/s. The respective scatters are 2.6 and 3.1 km/s. Sparse sampling leaves companions and accretion open. |

**Could the patch blocking our view also produce all the extra infrared light?** At 1,820 K, a blackbody just big enough to block 11.6% of the star would supply about 0.14 and 0.11 mJy. The February increase would need about **18 times that projected area**. Even at 2,500 K both image reductions need about 8–12 such patches at the measured fluxes. A much larger cloud could graze the star, or an existing disc could brighten elsewhere. The observations were weeks apart, so this comparison cannot establish that the same dust caused both changes.

The strongest rival is a young Herbig Ae star with UX Ori–like dips. A warped dusty disc can block starlight and change its infrared output without an impact. The large apparent infrared fraction (L_IR/L_★) makes this plausible. Nearly grey dips are less typical of small grains but compatible with opaque clouds. Youth and accretion remain unverified.

## How the survey worked

The all-sky Gaia DR4 variability screen returned 124,775 dippers. A main-sequence colour and luminosity cut, G < 16, and precise parallaxes above 1 mas left 12,834. Further variability and colour cuts left 5,243 epoch curves. We required multiple faint bins spanning at least 30 days. Of **1,556 sustained-dip stars**, 960 had at least three baseline and two event-window NEOWISE visits. Of the other 596, 551 lacked the baseline, 42 had no usable visits and three lacked the remaining coverage. A catalogue magnitude cannot substitute for dated visits.

For each run we measured the second-brightest 4.6 µm visit from two years before the start to a year after the end against the median before that window. We kept the strongest run per star. HD 166191 led at +0.408 mag. Its own pre-existing dust shows why a completely dust-free selection misses plausible impacts. The known examples informed the cuts. Injections through the optical selection recovered 90% of 0.20-mag, 400-day fades, 52% at 150 days and 16% of 0.60-mag, 90-day dips. **Shallow fades were nearly invisible to the survey.** For 0.15 mag lasting 250 days the light-curve check alone found 839/900 trials, but only 39 passed both it and the catalogue selection proxy. The screen requires at least one observation 0.18 mag below the median. The known 2019 dips occasionally reached 0.20 mag in Gaia. These tests do not measure completeness for impacts.

| Benchmark | What the search recovered |
|---|---|
| HD 166191 | First of 960. A known dusty impact candidate, outside the clean tier. |
| [ASASSN-21qj](https://doi.org/10.1038/s41586-023-06573-9) | Infrared brightening, but the optical dip was after the Gaia observing interval. |
| [Gaia-GIC-1](https://arxiv.org/abs/2603.10952) | Passes the dip classifier but fails G < 16. |

Of 960 scored stars, **880** had W1−W2 between −0.20 and +0.18 mag, K−W2 < 0.4 and a baseline W2 range < 0.1 mag. The best of those 880 ranked fifth overall. None established a collision. This colour and stability screen does not guarantee a dust-free star. The [ledger](leads.csv) gives every disposition.

| W2 rank · Gaia DR4 source | Second gain (mag) | Reason for caution |
|---|---:|---|
| 2 · 5076722404106123264 | +0.343 | W2 = 5.24, saturation risk, RUWE 20.7 and a 0.364-mag baseline range. |
| 3 · 4068713817747203328 | +0.141 | Crowded field, contamination flags and W1 dimming at the W2 peak. |
| 4 · 2995576720721521280 | +0.117 | TYC 5360-1167-1, the recurrent dusty star tested above. |
| 5 · 6029709019267704320 | +0.101 | Clean-tier leader. W1 faded 0.033 mag at the W2 peak. |
| 6–7 · 467113569310860672 and 4892933709766599808 | +0.069, +0.067 | Respectively a flagged, unstable baseline and W1 fading at peak. |

The **retrospective** comparison paired two visits around the dip with the same seasons a year earlier. We ranked stars by their weakest brightening over both bands and visits. HD 166191 scored 0.286 mag, this star 0.069 and the next 0.028. This star ranks third of 1,352 if we relax the historical baseline requirement. The extra higher score comes from a very bright, saturation-prone source. The rank is a prioritization tool chosen after seeing the data. It supplies no false-alarm probability or collision rate.

See the [decision ledger](leads.csv), [test freeze and full checks](JOURNAL.md) and [offline replay](REPRODUCE.md).

## External Handoff

A suitable group is the University of Arizona debris-disc team that studied HD 166191.<br>
Identify TYC 5360-1167-1 at 05h54m39.98s, −14°47′03.9″ and resolve its northwest neighbour.<br>
Obtain high-resolution Hα, lithium and metal-line spectra in and out of a dip to test youth, accretion and binarity.<br>
Pair optical monitoring with resolved infrared spectra to distinguish a new dust pulse from repeated obscuration.<br>
Credit the earlier reports above. No external contact or submission has been made.
