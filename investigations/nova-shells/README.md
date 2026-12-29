# Two nova shells · Probable growth of the optical pattern

A nova blows gas off a white dwarf. How can we tell whether the bright shell is getting bigger when the star at its center is also changing brightness?

In Sagittarius, Gaia saw the explosion site look **more like a single star** as the debris spread out. Along almost the same direction on four dates, the apparent radius rose from 190 to 330 milliarcseconds while the discrepancy from a single star fell by nearly two thirds. The fading shell was harder to see, even as its two sides moved farther apart.

We tried a simple prediction on two known novae. Take one Hubble picture of each. If the gas coasts, at twice the age the picture should be twice as large. Project that picture onto each of Gaia's narrow scans and let the central star brighten or fade freely. **The growing pictures beat the best single fixed size for both novae**, including the second nova tested after we set the rules on the first.

Could the shells just look wider from a different angle? In Delphinus, Gaia returned to almost the same viewing direction at least a year later in six separate pairs of observations. **The shell looked larger in all six.** Its fitted radius increased by a median factor of 1.85, close to the 1.91 expected from its age. This check uses no Hubble image.

**Established** · Gaia resolves extended light at both sites. **Probable** · The optical pattern grew roughly in proportion to the time since eruption. **Inconclusive** · Whether individual gas knots coasted. Two layers lighting up in turn fit part of the record just as well. A later Hubble spectrum resolves the gas but misses the predicted 13% growth. These were known shells. Priority for the scan-by-scan measurements remains unresolved.

![Hubble images of both nova shells, Gaia sizes tracking the rising prediction rather than a horizontal line, the shrinking point-source discrepancy in Sagittarius and the failed oxygen-line forecast in Delphinus.](shells.png)

**How to read the figure.** A and D show the actual oxygen images at the same sky scale. In B and E, 1 on each axis means the Hubble date and size. Each blue point fits one Gaia scan freely. Bars span both line images and narrower and broader stellar responses, a sensitivity range, not a confidence interval. Open circles extend beyond the main time range. C uses a circular ring instead of the Hubble images. The four highlighted scans illustrate the effect and were picked after inspection. F uses the spatial profile in 12 spectra. The solid blue minimum is near unchanged size. The dotted curve allows an extra unresolved line component. [All 183 crossings](sizes.csv) include the rejected scans.

## What the archives add

The [Hubble program](https://www.stsci.edu/hst-program-info/download/hst/pdf/14787/) selected two nearby, bright, gamma-ray novae. We examined both. The useful addition is a history of the optical size between and beyond occasional high-resolution images. It lets observers check which bright structures can serve as expansion tracers when estimating distances. A speed measured at the outer edge and a size measured at the brightest ridge can give the wrong distance even if both are measured well.

| System | Earlier evidence | Here |
|---|---|---|
| V5668 Sgr · March 2015, reported by J. Seach | [Takeda et al.](https://arxiv.org/abs/2201.04179) measured opposite peaks 250 × 320 mas apart in oxygen and 280 × 340 mas in Hα+[N II] on day 844. Keck infrared **diameter** grew 200 ± 40 mas/year. | Gaia ring-equivalent diameter 330 mas on day 844, growing about 140 mas/year. A separate fit to the ALMA map gives a radius of 175–180 mas on day 928 against a 181 mas prediction. |
| V339 Del · August 2013, discovered by K. Itagaki | [Schaefer et al.](https://doi.org/10.1038/nature13834) measured infrared core **diameter** growth of 0.156 ± 0.003 mas/day, with an outer ring 1.73 ± 0.02 times as wide. [Linford's team](https://www.stsci.edu/hst-program-info/download/hst/pdf/14787/) already described an asymmetric ~200 mas ring inside a ~300 mas width in October 2016. | Gaia ring-equivalent diameter 220 mas on day 1,161, growing about 69 mas/year, between the early core and outer rates of 57 and 99 mas/year. The oxygen spectrum favors a smaller March 2017 size than predicted. |

**A later image already exists.** [Rodríguez-González et al. (2026), Tables 1–2 and Fig. B.9](https://arxiv.org/pdf/2610.19989) resolved V5668 Sgr in July 2024 with VLT/MUSE narrow-field spectroscopy, mapping oxygen and Hα plus nitrogen in sky position and velocity. At age 9.3 yr they report a **1.1″ outer radius** above three times the background noise. The Gaia trend would place the characteristic bright ring at about **0.66″** then. A fainter outer edge can lie farther out. The two radii neither confirm nor contradict coasting until measured with the same definition. [Taft et al. (2026)](https://doi.org/10.3847/1538-3881/aec12b) also model distinct components with infrared spectra.

### Physical scales

A milliarcsecond (mas) is a thousandth of an arcsecond. The circular ring measures a characteristic brightness radius, neither a sharp edge nor a tracked clump. Each Gaia fit below used no Hubble size or image as input. We report angular **radius** rates here.

| Quantity | V5668 Sgr | V339 Del |
|---|---:|---:|
| Adopted literature distance | 1.2 ± 0.4 kpc (~3,900 ly) | [4.54 ± 0.59 kpc](https://doi.org/10.1038/nature13834) (~14,800 ly, Schaefer et al. expansion parallax) |
| Radius at Hubble date | 165 mas (~198 au) | 110 mas (~499 au) |
| Angular rate | 71 mas/year | 35 mas/year |
| Range dropping a year or varying Gaia response width | 67–74 mas/year | 33–35 mas/year |
| Illustrative projected speed at adopted distance | ~410 km/s | ~745 km/s |
| Grid of clumpy injections, 5th–95th percentile of recovered / input radius for growth | 0.82–1.06 | 0.88–1.03 |

The last row pools nearly circular and clumpy trials. The range from varying width alone understates the physical uncertainty. The published distances also depend on expansion models. Converting angular rate to speed with 4.7405 × mas/year × kpc is illustrative. In particular the Sagittarius value and Takeda's 590 ± 18 km/s sample different definitions of size and velocity. Neither comparison establishes deceleration.

## Methods and deciding tests

We used [Gaia DR4 epoch images](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_image.html). The primary comparisons combine 4–8 CCD profiles per Sagittarius crossing and 6–8 per Delphinus crossing. We sum across scan for two-dimensional windows. We retain five spatial harmonics, drop the constant sky level and normalize away total brightness. We set aside 16 stars per field for the point response. Only 4–10 contribute to a given field-of-view and window-type combination. Another 16 per field test it. For each trial picture we divide out Hubble's blurring using eight stars, project at Gaia's scan angle and apply Gaia's blurring. Each crossing has a free position and nonnegative central and extended contributions. Crucially, the **size** in the prediction comes only from the elapsed time and the Hubble image. The fitted points in the figure are a separate diagnostic.

| Denominator | Sagittarius · benchmark | Delphinus · reserved target |
|---|---:|---:|
| Returned / usable Gaia crossings | 72 / 52 | 111 / 105 |
| Usable after eruption / inconsistent with a single star by >0.10 | 50 / 50 | 105 / 99 |
| Usable long windows after eruption / primary crossings | 50 / 40 | 102 / 60 |
| Actual age range relative to Hubble | 0.91–1.50 | 0.41–1.50 |
| Primary crossings before Hubble | 2 | 23 |
| Window class | 11 summed 2D, then 29 1D (switch at age ratio 1.26) | All 60 1D |
| Primary groups separated by gaps >5 days | 10 | 27 |
| Held-out field crossings above 0.10 | 1 / 1,005 | 2 / 1,604 |

Both usable pre-eruption scans of V5668 Sgr look stellar. The primary interval is 0.4–1.5 times the age at the Hubble observation, in complete 18-sample windows. Later material can extend beyond the window. One Sagittarius group contains 23 scans. We weight groups equally for the Hubble comparison. Giving each group equal weight in the separate Gaia ring fit, originally one vote per scan, leaves both growing radii unchanged. For a fractional profile mismatch *r*, the loss is √(*r*² + 0.05²) − 0.05. Smaller is better. This is a robust measure of shape error, not χ².

| Primary comparison | Hubble size unchanged | Best single static size | Age prediction | Two fixed layers, variable light |
|---|---:|---:|---:|---:|
| Sagittarius · oxygen | 0.08220 | 0.05498 | **0.00630** | 0.01460 |
| Sagittarius · Hα+[N II] | 0.07880 | 0.05877 | **0.00842** | 0.00811 |
| Delphinus · oxygen | 0.02331 | 0.01861 | **0.00513** | 0.00494 |
| Delphinus · Hα+[N II] | 0.02089 | 0.01848 | **0.00465** | 0.00459 |

Bold marks the preset prediction. The two bands model the same Gaia photons. The last column is a more flexible, retrospective rival. The advantage over **one** fixed shell survives deleting any observing year. At the actual angles and dates, we injected the other filter's picture through field-star profiles with changing central brightness. In each of four comparisons, 0/32 static and 32/32 growing trials favored growth. They reuse stars and test these alternatives only. No population rate or discovery significance follows.

**Do detector changes explain it?** The Sagittarius window changed near age ratio 1.26. The age model wins within both classes. It also wins in all four comparisons when we match detector row and choose nearby colors and fluxes, including eight extra blue stars per field, and trim the model outside ±450 mas. Stellar colors cannot fully reproduce a bright emission line. Only two Sagittarius scans precede Hubble, so the longer baseline carries most of the evidence.

**Repeat directions.** For the retrospective check we matched the same Gaia field of view and window class within 3° of the same axis. We took the closest angle matches first without reusing any observing group. In all six primary Delphinus pairs the growing ring fit better than a constant radius, allowing the star and shell to change brightness in either model. Each increase stayed at least 20 mas even with opposing changes to Gaia’s blur. Sagittarius had no year-long match in the primary interval. Including the later scans gives one pair there, 205 → 270 mas, and nine in Delphinus. These are alternative cuts of the same data. Changing illumination remains a serious rival.

## What could overturn this?

1. **Different parts of the shell might light up.** Two stationary layers plus a star, all varying separately, can match three of four primary losses. Carry those same radii into the later 10 and 40 long-window scans and the model does worse. In oxygen the errors are 0.0628 versus 0.0078 for growth in Sagittarius, 0.0349 versus 0.0192 in Delphinus. These dates were already visible. Refitting both radii across all dates narrows the Delphinus gap to 0.0096 versus 0.0085. Imaging the same knots in the same ion would decide whether matter moves with the pattern.
2. **One tracer already disagrees.** On 16 March 2017 Gaia and Hubble's STIS spectrograph viewed V339 Del within hours and along directions ~12° apart. The oxygen image enlarged by 1.128 should fit. Gaia's three best oxygen scales were 1.12, 1.16 and 1.20. STIS favors **1.006** (0.950–1.026 across four stellar calibrations). Allowing 17% extra unresolved oxygen light nearly removes the discrepancy. This is a possible explanation, not an independent detection of a compact source.
3. **Instrumental blur matters.** One of eight individual Hubble reference stars reverses the Delphinus red-filter comparison. Ignoring Hubble's blur entirely reverses both in that field. The normal eight-star correction, changing Gaia's response by more than its field scatter and dropping any one year all favor apparent growth. In Sagittarius, ALMA independently supports the size scale, but its growth test fails the year check.

[Research sequence, alternatives and priority audit](JOURNAL.md) · [Offline replay, archive queries and credits](REPRODUCE.md)

## External Handoff

1. Justin Linford and the ENova collaboration could compare the Gaia sequence with their GO 14787 and VLA maps.
2. Larissa Takeda and the IAG/USP nova group could check the Sagittarius ridge against individual Keck velocity channels.
3. The STIS team at STScI could test the March 2017 oxygen width with a matched slit and detector response.
4. Peter Craig’s [JWST GO 11318](https://www.stsci.edu/jwst-program-info/download/jwst/pdf/11318/) team could distinguish dust and gas with MIRI medium-resolution spectroscopy.
5. Janis Rodríguez-González and the MUSE team could fit the same oxygen ridge in Hubble and the 2024 cube. Outward shifts of individual knots would favor expansion over changing illumination.
