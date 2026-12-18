# Can Roman see a second tiny companion brighten as it circles a pulsar?

**Selection record · 18 December 2026 · Deferred before target imaging**

We want to know whether two tiny stars in the same cluster light up in the same way when they face their rapidly spinning neighbours.

A second secure light curve would add a comparison at nearly the same orbital period and distance but about twice the companion mass. People fitting heating models could compare infrared amplitudes without first correcting for different parent clusters. A useful limit would need to exclude an M13G-sized signal on the same photometric scale. The deciding picture would show the two light curves against orbital phase and maps separating each variable source from the brightest nearby star.

## Sample and prior work

The [globular-cluster pulsar catalogue](https://www3.mpifr-bonn.mpg.de/staff/pfreire/GCpsr.html) lists M13A–I. A and C are isolated. H has no phase-connected solution in [Yin et al.](https://arxiv.org/abs/2508.05998). For the remaining six, take the two F146 spans represented by the public E/G inventory, 17.74 and 17.00 hours. Require room for two full orbital cycles in each, a screening choice for within-run repetition. The spans provide a common benchmark. They do not establish actual detector coverage for B, D, F or I.

| Pulsar | Published orbital days | Cycles in October / November spans | New light curve |
|---|---:|---:|---|
| B | 1.259112631 | 0.59 / 0.56 | Outside selection |
| D | 0.5914408990 | 1.25 / 1.20 | Outside selection |
| E | 0.11261745834 | 6.56 / 6.29 | Deferred |
| F | 1.378005120 | 0.54 / 0.51 | Outside selection |
| G | 0.1205237188 | 6.13 / 5.88 | [Existing worked example](https://github.com/EricHe98/roman-m13g/pull/1) |
| I | 18.233778 | 0.041 / 0.039 | Outside selection |

Sources are [Wang et al., Table 2](https://arxiv.org/pdf/2002.05938#page=8), [Yin et al., Table 1](https://arxiv.org/pdf/2508.05998#page=13) and [Li et al., Table 3](https://arxiv.org/pdf/2505.05021#page=7). A single-cycle rule would also admit D for a footprint check. A 20-object survey of these very short-period systems cannot be built from M13 alone.

Searches on 18 December used M13E, NGC 6205, PSR J1641+3627E, the radio position 16:41:42.0221 +36:27:34.9676, Roman, Hubble, infrared and black widow. [Earlier optical work](https://doi.org/10.3847/1538-4357/abc345) flags nearby bright stars at E. [Zhao et al.](https://arxiv.org/abs/2101.07986) discuss the cluster's X-ray and optical counterparts. [Stinga's unreviewed report](https://www.wis-tns.org/astronotes/astronote/2026-373) identified the infrared signal at G. We did not locate an equivalent light curve for E in this search. The comparison draws on [Draghis et al.](https://arxiv.org/abs/1908.00992) for direct heating and [Alard & Lupton](https://arxiv.org/abs/astro-ph/9712287) for the effect of imperfect subtraction.

## Feasibility before measuring E

- **Coverage.** E has 728 and 740 F146 footprint entries, before quality cuts. Both runs populate all ten phase bins. The largest phase gaps are 0.0040 and 0.0062 cycles. The reserve changes photons, date and detector from WFI02 to WFI14. Both runs share the crowded sky, band, calibration family, old radio clock and likely modelling assumptions.
- **Signal benchmark.** Use a 0.060 µJy semi-amplitude as a test case from G. A similar orbital period does not predict equal heating. The real amplitude of E could be much smaller.
- **Dominant risk.** In the [HUGS catalogue](https://arxiv.org/abs/1809.04300), the nearest entry to E is R0008934 at about 0.134″ with F814W 17.37 Vega mag. For G the closest is R0171246 at about 0.297″ with 20.46 mag. That is a factor of 17 in F814W light. E has 22 catalogue entries within 1″ versus 10 at G. Both nearest entries have only one good F814W measurement. These counts describe crowding, not a secure identification of any star.
- **Contrast calculation.** For illustration use the [ACS F814W zero-point difference](https://www.stsci.edu/files/live/sites/www/files/home/hst/instrumentation/acs/documentation/instrument-science-reports-isrs/_documents/isr0702.pdf#page=17) of 0.423 mag. The approximate F814W flux is 3,631 × 10⁶ × 10^(−0.4 × 17.796) ≈ 277 µJy. If the neighbour has similar F146 flux, a phase-correlated leak of just 0.02% would contribute about 0.055 µJy, comparable to the entire test signal. A constant blend alone cannot do this. The fraction is a stress scenario, not a measured Roman error. The adjacent star's colour and residual modulation are unknown.

**Science 2/5, story 4/5.** The comparison is useful but the possible error is as large as the benchmark, and only one new system survives. A repeating heated face and a neighbouring source make visually distinguishable alternatives. Defer E. No E images, fluxes or sensitivity limits were extracted. The published G measurement was known before this selection.

Reopen after matched bright-neighbour controls bound the false amplitude at the radio frequency well below 0.060 µJy, or after higher-resolution imaging constrains the blend. Controls must reproduce the separation, contrast, saturation and detector sampling. Require whole-visit resampling and independent light centroids in the two months. Commit a complete validation design before any target extraction.

## Reproduction

Run from the repository root with the pinned environment. The first command downloads only the checksum-verified 63 MB catalogue to ignored storage. The second needs no network.

```sh
python investigations/m13-binaries/screen.py --fetch --check
python investigations/m13-binaries/screen.py --check
```

[Code](screen.py) · [Counts and neighbour lists](screen.json) · [Archive inventory](../../evidence/m13_inventory.csv) · [Barycentric times](../../evidence/m13_headers.csv). Propagate each radio position to the catalogue epoch 2015.0 using the cluster motion adopted in [the original reduction](../../scripts/m13_stamps.py). The nearest-entry distances are approximate. They omit individual proper motions, a fresh local frame tie and radio timing noise. The catalogue is held fixed by the [recorded digest](../../evidence/m13_hugs.json).

**Next priority.** Audit the 27 OGLE systems selected by eclipse coverage for a sample-level dilution and localization study. Defer the CID-42 comparison until a signal estimate can be separated from the error in subtracting the two overlapping nuclei.
