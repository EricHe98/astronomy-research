# WR 104 · Probable weakening of a wind feature when the Pinwheel fades

Two massive stars make a spiral of dust. When the pair dims, which light disappears? If only the hot companion faded, the carbon glow from the other star’s wind should stand out **more** against the dimmer background. Gaia saw the opposite during a deep fade in 2016–17. The red feature stood about **11% above its local background in the bright groups and 5% in the faintest four**. These are relative strengths. We cannot tell how much dust covered each star.

**The important limit is repeatability.** Using the early Gaia trend reduced the squared prediction error in later orbits by only 11%. Older Keck spectra paired with ground photometry did **not** establish a reliable brightness rule. They did show how much the spectrum can change. In August 2003, another carbon line changed roughly **13-fold in relative strength in 23 days**. A nearby star contributed some light, but its measured position makes it a poor explanation for that entire swing.

[Hill](https://doi.org/10.1093/mnras/stae2183) already reported striking line variability, including the weak August 1 spectrum. This study adds a same-transit Gaia test, a quantitative historical comparison and a spatial check on contamination in the earlier data. **Priority unresolved.**

![Gaia red contrast against fading, two scan-matched comparisons with a steady line and smooth extinction, Keck carbon profiles in August 2003, and all matched Keck and ASAS nights](pinwheel.png)

*The early Gaia fit is shown over its observed range. The four faintest groups all came before the split. The two directions in B sample the same faint interval. C measures a different transition from A and B. A day or two between photometry and spectroscopy matters for D. [All 28 Keck nights](ledger.csv) include the ten without a close photometric match.*

## What the evidence supports

- **Established** — The spectrum changes strongly. In the five 1 August and seven 24 August 2003 Keck exposures, the 5696 Å emission areas were 9.1–10.9 and 132.7–133.9 Å. The ratio of nightly medians spans 12.0–13.0 across extraction choices. This is the integrated strength relative to nearby light, not a factor of 13 in emitted power.
- **Probable** — The 971 nm blend weakened relative to its surroundings as WR 104 faded in the Gaia years. The later observations repeat the direction at smaller amplitudes. They do not repeat the deep event. The strongest concern is a second star sliding through Gaia’s dispersed image as the telescope turns.
- **Suggestive** — At least some fades suppress wind emission disproportionately. Dust in front of part of the wind, variable emission where the winds collide and a changing contribution from hot dust can all change contrast.
- **Inconclusive** — A repeatable relation across decades, separate component fluxes and the orbit’s tilt. Using a brightness trough to estimate inclination requires assumptions about which emitting regions remain visible.

## Earlier work and physical scales

| Question | Published measurement or interpretation | Here |
|---|---|---|
| What varies? | [Crowther 1997](https://academic.oup.com/mnras/article/290/3/L59/996242) reported selective line changes in 1996. [Kato et al. 2002](https://arxiv.org/abs/astro-ph/0205525) saw >2.7 mag excursions and considered obscuration of the wind. | Gaia G group medians 11.43–13.52, a factor of 6.8 in detected light. The local red continuum changed less. |
| Is there an orbital eclipse? | [Williams 2014](https://arxiv.org/abs/1408.6759) found frequent irregular eclipses. [Hill 2024](https://doi.org/10.1093/mnras/stae2183) obtained 241.54 ± 0.14 d. [Richardson et al. 2026](https://arxiv.org/abs/2602.23606) found an ASAS-SN g trough near phase zero, unlike V. | Within 0.15 cycle of the two conjunctions, median G was 12.52 vs 11.84. Median red contrasts were almost identical at 10.1% and 10.3%. No independent inclination fit. |
| How tilted is the spiral? | Imaging suggested ~16°. The illustrative scattering fit gives about 42° with roughly 14° uncertainty. | Different parts of the source may fade differently. A fixed exposed wind plus a dimming companion predicts the wrong sign here. |
| Could the outer star be responsible? | [Soulain et al. 2018](https://arxiv.org/abs/1806.08525) resolved a probable hot star about 0.98″ away at position angle ~75°. At their 2.58 kpc (~8,400 light-years) that projects to ~2,500 AU. | Gaia resolves this star in 21 usable G transits, median 14.35. The inner pair remains unresolved. The position along Keck’s slit provides a separate constraint. |
| Do line changes track brightness? | Hill’s Fig. 8 gives 5696 and 9711 Å variability, weak lines around two historical fades and a 2005 exception. | Gaia provides 30 simultaneous groups. Keck and ASAS provide 9 optical and 8 near-infrared matched time groups, both statistically inconclusive. |

## Methods and error budget

**Gaia.** The [design and control record](JOURNAL.md) preceded opening the target spectra. Use simultaneous G and low-resolution red-prism (RP) measurements from Gaia DR4. Divide each local spectrum by the median response of eight field stars. Fit a log-linear background to both shoulders of the carbon-rich blend. Average the fractional excess in the central seven interpolated samples. This index includes neighbouring lines, instrumental broadening and continuum curvature. A negative value can arise without absorption. Blue-prism contrast failed the minimum-strength test.

The 58 crossings yielded 53 usable RP spectra in 30 groups separated by gaps over a day. At G < 12 the median contrast was 10.6% (15 groups), compared with 4.9% at G ≥ 13 (four groups). These descriptive bins were chosen afterwards. The frozen continuous fit gives **−0.44 per magnitude** in units of median contrast, with an orbit jackknife error of 0.04. Removing one cycle at a time gives −0.47 to −0.42. Separating scans by projected neighbour position (below −7 or above 0 samples) gives −0.62 to −0.39. This larger spread is more relevant to interpretation. Figure bars use the larger of within-group scatter where available and the 3.7 percentage point robust residual scale for contrast.

Four of 19,999 brightness shuffles matched the absolute slope (plus-one p = 0.00025). Allowing correlated residuals within the eight orbital cycles gives 8/256 equally extreme cycle sign patterns under symmetric independent contributions. The 16 early groups predict a decline in the later 14. Normalized mean squared error falls from 0.152 to 0.135. The improvement reverses among crossings without the exclusion or rejection flags for Gaia’s mean RP spectrum. **The forecast is modest and sensitive to the quality cut.**

**Overlap and reddening.** In two retrospective direction matches within 5°, the outer spectrum mostly misses the red blend. Faint contrasts were 4.1% and 7.3%. The measured local continuum ratios of 0.53 and 0.58 imply 18% and 22% if the line stayed fixed. Smooth extinction applied to bright spectra gives 10–12% and 13–15%. Subtracting shifted field spectra at the neighbour’s G brightness leaves a decrease of at least five percentage points in both. These models use counts in a narrow band. They do not provide absolute spectrophotometry. [Adverse controls](JOURNAL.md) show that overlap plus noisy weak features can sometimes imitate the slope.

**Keck and ASAS.** We extracted 70 LRIS red and 102 NIRSPEC exposures from the [Keck Observatory Archive](https://koa.ipac.caltech.edu/). We summed around each stellar trace after local sky subtraction and integrated the continuum-normalized carbon excess, positive for emission. We used a 5577 Å sky anchor for LRIS and the separation from He I 10830 for NIRSPEC. Absolute equivalent widths are approximate. Within-night ranges measure repeatability. Alternative apertures and sidebands probe extraction errors.

Match nightly medians to grade-A ASAS-3 V photometry within three days. Combine nights within a week separately for each instrument. Exact two-sided rank tests give ρ = −0.13 (p = 0.74) at 5696 Å and −0.52 (p = 0.20) at 9711 Å. On the two August dates the nearest good V measurements were 14.15 and 14.12, **2.67 and 1.87 days later**. These do not establish equal brightness at the time of spectroscopy. Faint epochs can disappear from the ground survey altogether.

**Slit test, retrospective.** If all of the August change came from extra light diluting a fixed line-to-continuum ratio, the outer star would have to supply at least 92% of the August 1 continuum. Telescope offsets between exposures put the projected separation at 3.10 detector pixels. Adding that much shifted light with the measured spatial profile gives a 2.77-pixel displacement between the continuum and the continuum-subtracted line. We measure 0.31 pixel, with 0.26–0.62 across exposures. The discrepancy survives the extraction-width checks. This rules against simple dilution by that one star. It cannot distinguish obscuration from a change inside the unresolved pair.

## What could overturn this

The most useful next measurement is spatially resolved spectrophotometry of the inner pair and the outer star through one deep fade. Measure absolute 5696 and 9711 Å line fluxes with nearby continuum and simultaneous imaging. A steady wind line after deblending would overturn the interpretation of Gaia’s fading contrast. If both lines follow the same extinction curve as the continuum, a common dust screen would suffice. If one changes alone, wind excitation becomes a stronger rival.

[Replay and data dictionary](REPRODUCE.md) · [Design, control failures and prior work](JOURNAL.md)

## External Handoff

1. Grant Hill’s Keck spectroscopy team could check the 2003 slit traces and the missing July 2004 run.
2. Noel Richardson’s Wolf–Rayet group at Embry-Riddle could test selective attenuation in its light-curve models.
3. Peter Tuthill’s University of Sydney group could compare fade times with resolved dust geometry.
4. Gaia’s DPAC BP/RP calibration team could test the overlapping spectra with the full instrument response.
5. The deciding observation would pair resolved imaging with both carbon lines on the same nights.
