# HH 211 · One shock in a newborn star’s jet is probably gaining on the next

**Probable.** In Webb images taken 2.41 years apart, the gap between two glowing bows shrank by about the distance from the Sun to Neptune. The gas lights up where the jet hits its surroundings. A glowing edge can move even as different gas passes through it.

Earlier measurements suggested this should happen. The surprise worth testing was whether a speed difference averaged over **two decades** would still describe the same two fronts over just **29 months**. In our recorded commit sequence the prediction from one hydrogen band precedes the result in the other. Both show a narrowing gap. A third observing date also shows a smaller gap than in 2022. The same narrowing shows up in two neighboring filters and even when every detector pixel carrying a quality warning is discarded. This gives jet models a short-interval check on how long neighboring shocks maintain different speeds.

**The main uncertainty is what moves.** Changing illumination could shift both bright patterns. Even their individual speeds against the sky disagree between the two bands. With the broadest set of reference sources, the first measurement is only 1.5 times the scatter. A physical collision, a slowing parcel of gas and the identity of the flow feeding each bow remain **inconclusive**. Priority is unresolved.

![Webb image of HH 211 and the two bows. With BS3 held still, the 2025 BS4 profile shifts right in both bands. Individual shifts against the field disagree.](shocks.png)

*In A the jet runs to the right. BS4 is the inner bow, BS3 the outer one. B and C show the brightness across BS4 after holding BS3 still. The dashed profile is where the older pattern would lie if both moved together. These are spatial traces averaged over ±0.7″ across the jet, each scaled to its own peak. The fits use the two-dimensional images. D compares the fitted change with zero and the older forecast. E shows the alignment problem. In D, brackets show the wider morphology test. Error bars are working scales. Detector pairs share exposures.*

## What was known and what changed

| Evidence | Earlier measurement | This check |
|---|---|---|
| [McCaughrean, Rayner & Zinnecker 1994](https://ui.adsabs.harvard.edu/abs/1994ApJ...436L.189M/abstract) and [Jhan & Lee 2016](https://arxiv.org/abs/1511.07973) | Molecular jet near IC 348. Inner silicon monoxide knots move about 0.07–0.10″ per year. | We use the jet direction, 116.1° east of north. The outer bows are different structures. |
| [Ray et al. 2023](https://doi.org/10.1038/s41586-023-06551-1), 2002 VLT to 2022 Webb, values in [Caratti o Garatti et al. 2024](https://arxiv.org/abs/2409.16061), Table 1 and the [published velocity table](https://www.aanda.org/articles/aa/pdf/2024/11/aa51350-24.pdf#page=28) (C.7) | BS4 at 115 ± 9 km/s and BS3 at 34 ± 13 km/s in the sky plane. If parallel, the difference predicts **128 ± 25 milliarcseconds** along the jet in 2.41 years. | Webb 2022–25 gives **103 ± 20** at 2.12 µm and **113 ± 31** at 4.70 µm. The earlier comparison shares the 2022 image. The forecast treats the published errors as independent for scale. |
| Caratti o Garatti et al., Table 1 and §3, atomic gas | Approximate electron densities of 100 and 800 cm⁻³ and temperatures of 1,400 and 3,800 K at BS4 and BS3. The BS3 iron fit is poor (χ² 169 for 3 dof). | The emission structures differ. Both hydrogen bands favor the inner pattern gaining on the brighter outer region. |
| [Webb programs 1257](https://www.stsci.edu/jwst-program-info/program/?program=1257) and [4531](https://www.stsci.edu/jwst-program-info/program/?program=4531), PI Thomas Ray | The second visit explicitly targeted HH 211 kinematics. | The contribution here is a reproducible comparison of the two fronts over this interval, with a held-out wavelength and a direct detector check. No first-measurement claim. |

## Physical scale

| Quantity | 2.12 µm · primary | 4.70 µm · held out |
|---|---:|---:|
| Working distance and interval | 321 ± 10 pc (1,047 ± 33 light-years), 879.50 days | Same distance, 879.51 days |
| Closing rate along jet | 42.7 ± 8.3 mas/year | 46.8 ± 12.9 mas/year |
| Relative pattern speed along jet | 65 ± 13 km/s | 71 ± 20 km/s |
| Change across jet, BS4 minus BS3 | −25 mas | −8 mas |
| Shrinkage of the straight-line gap | 97 ± 20 mas, or 31 ± 6 au | 110 ± 31 mas, or 35 ± 10 au |

The ± values use our original compact-source and profile checks. They are **not a complete uncertainty on a moving shock**. A wider range of aperture and smoothing choices gives 70–120 and 98–121 mas, or **45–76 and 62–76 km/s** at 321 pc. The two figures refer to the relative speeds of brightness patterns. Speeds of roughly 40–45 km/s inferred for shocks into local gas answer a different question. The gas itself can be moving.

A milliarcsecond (mas) is 0.001″. At this distance 1″ spans 321 Earth–Sun distances (au). The distance and approximate central mass of 0.08 solar masses come from the studies above. The two published extraction centers start 9.771″ apart in our tangent plane, about 3,137 au. Their offset **across** the nominal jet is already 1.57″, about 500 au. This is why a shrinking projected gap does not predict an impact. Speeds use 4.74047 times distance in parsecs times angular rate in arcseconds per year. Physical errors include distance uncertainty, which is common to both measurements.

## How the test works

We fixed all 11 locations in Table 1, one pair of interest and the sign of the expected difference [before measuring](JOURNAL.md). We used both public NIRCam visits in F212N and F470N, dominated by molecular hydrogen 1–0 S(1) and 0–0 S(9). The second band changes photons, detector, line excitation and resolution. It shares the dates, telescope and much of the source physics. We do not combine the two into a single significance.

We removed a common translation using the median displacement of 13 and 43 field matches, respectively. We searched ±0.35″ independently east and north for the best match to each 2022 patch in 2025. We subtracted a broad Gaussian smoothing from a narrow one (0.26″ and 0.038″ standard deviations), tapered the edges and maximized normalized correlation with a free brightness scale. We used a 1.3″ radius for bows and 0.75″ for knots. No peak was moved by hand.

For each band we subtracted the fitted BS3 displacement from BS4’s and projected onto the jet. A common image offset cancels. For the straight-line gap we instead translated each published center by its fitted vector and recomputed the separation. These are pattern displacements anchored on fixed apertures. [All measurements and flags](motions.csv) include the failed ones.

- **Benchmarks.** The solver had no speed or direction target. We knew the identities and historical speeds. Knots 2, 3 and 4 passed in both bands. Knot 5 fell short in both. Knots 2R, 1R and 1 were weak or ambiguous at 2.12 µm, as was 1R at 4.70 µm. No other pair replaced the original test.
- **Error budget.** We took the largest of a 20 mas minimum, compact field-pair scatter, injection error, analysis variation and half-aperture sensitivity. In band order, the compact-pair RMS was 11 and 31 mas, the injection RMS at most 5 and 7 mas, the aperture/filter variation 5 and 3 mas, and the half-aperture term 6 and 9 mas. Our wider morphology test can move the 2.12 µm estimate by 32 mas, exceeding the original 20 mas floor. The signed contrasts pass the planned thresholds of three and two working errors. These are screening thresholds without a Gaussian probability interpretation.
- **What the controls miss.** Only five and eight close pairs survive the compact-source cuts, with shared sources and poor spatial coverage. Allowing broad and variable objects increases the RMS to **68 and 38 mas**. Absolute differences at least as large as the bows occur in 2/12 and 0/84 such pairs. The first band alone is fragile under this choice. These controls cannot test shock evolution.

## What could overturn it?

1. **A changing shape can look like motion.** We gave each bow its own smooth brightness gradient and sloping background. Forcing equal axial motion leaves 6.6% and 3.5% of the spatial variance unexplained, versus 2.9% and 1.2% with separate motions. The inferred closing distances remain 96 and 103 mas. This retrospective check permits a smooth redistribution of light. An asymmetric flare or a disappearing filament could still fool it. Caratti o Garatti et al. found redshifted iron about 1″ north of BS3 and discussed a possible crossing flow.
2. **An alignment error can move both bows together.** In F212N the individual field-referenced shifts are +30 and −72 mas. In F470N they are +158 and +45 mas. Two other bows nearby show nearly the same shift between filters. Their average discrepancy predicts the offsets of BS4 and BS3 to within 5 and 15 mas. Across the jet the F212N difference also moves from −24.7 mas in the mosaic to −1.5 and −1.3 mas in the two detector pairs. The reproducible quantity is the difference **along** the jet. The velocity field does not change smoothly with distance. Knot 5 lies between BS4 and BS3 in projection but misses the benchmark in both bands (−22 and +39 mas). BS2 farther out gains 97 and 104 mas relative to BS3. A possible north–south outflow crossing the jet and redshifted [Fe II] near BS3 complicate any identification of a continuous stream.
3. **Bad pixels or a line blend?** Direct fits on individual detectors give **100–112 mas**, or **104–118 mas** after discarding every flagged pixel and changing the interpolation. Two additional filters with different mixtures of lines and continuum give **113 mas (F210M)** and **107 mas (F466N)**. These are retrospective checks sharing the same two visits. They argue against a peculiarity of one filter or of the mosaic assembly. None excludes a real change in the shape of both emitting regions.
4. **A different end date supports the narrowing.** At 1.62 µm, matching August 2022 to Luhman’s August 2024 image gives **97 mas** over about 733 days, versus 86–94 mas scaled from the two hydrogen bands. The wider morphology test spans 83–116 mas. This retrospective comparison changes the date and emission mix. It still shares the earlier visit and has no separate field calibration. The 1.64 µm iron line can enter this filter.
5. **The last few months alone are inconclusive.** We predicted 15–19 mas over the short interval between [Luhman’s 2024 IC 348 program](https://www.stsci.edu/jwst-program-info/program/?program=4866) and January 2025. The F444W broad-band result, **15 ± 31 mas**, fits both that prediction and zero. Another multi-year, same-line image could show whether the gap keeps closing or individual filaments rearrange.

[Decision record and priority checks](JOURNAL.md) · [Reproduce the measurements and figure](REPRODUCE.md)

## External Handoff

1. Thomas Ray’s Dublin Institute for Advanced Studies team could compare the relative shifts with the full program 4531 astrometry.
2. The JOYS team including Alessio Caratti o Garatti could separate the molecular front from the redshifted iron near BS3.
3. Share the [signed displacement table](motions.csv), including the failed knot checks and both absolute reference frames.
4. A new matched F212N and F470N visit should put both fronts and nearby stationary references on the same detectors again.
5. Persistent translation of several sharp edges would support a speed difference. Stationary edges with changing brightness would weaken it.
