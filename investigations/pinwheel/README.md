# WR 104 · The Pinwheel’s 971 nm carbon feature loses contrast during deep fades

Two massive stars make a spiral of dust. Gaia saw the carbon feature stand **11% above the nearby continuum in bright groups and 5% in the four faintest**. That change is **Probable**. The light faded much more at 820 nm than around the line. Hot dust that stays visible while the stars dim could account for this difference without any change in the wind. The dust has to be hot enough to do so without radiating more energy than it receives.

**The important limit is repeatability.** Using the early Gaia trend reduced the squared prediction error in later orbits by only 11%. Older Keck spectra paired with ground photometry did **not** establish a reliable brightness rule. They did show how much the spectrum can change. In August 2003, another carbon line changed roughly **13-fold in relative strength in 23 days**. A nearby star contributed some light, but its measured position makes it a poor explanation for that entire swing.

[Hill](https://doi.org/10.1093/mnras/stae2183) already reported striking line variability, including the weak August 1 spectrum. This study adds a same-transit Gaia test, a quantitative historical comparison and a spatial check on contamination in the earlier data. **Priority unresolved.**

![Gaia red contrast against fading, two scan-matched comparisons with a steady line and smooth extinction, Keck carbon profiles in August 2003, and all matched Keck and ASAS nights](pinwheel.png)

*The early Gaia fit is shown over its observed range. The four faintest groups all came before the split. The two directions in B sample the same faint interval. C measures a different transition from A and B. A day or two between photometry and spectroscopy matters for D. [All 28 Keck nights](ledger.csv) include the ten without a close photometric match.*

## What the evidence supports

- **Established** — The spectrum changes strongly. In the five 1 August and seven 24 August 2003 Keck exposures, the 5696 Å emission areas were 9.1–10.9 and 132.7–133.9 Å. The ratio of nightly medians spans 12.0–13.0 across extraction choices. This is the integrated strength relative to nearby light, not a factor of 13 in emitted power.
- **Probable** — The 971 nm blend weakened relative to its surroundings as WR 104 faded in the Gaia years. The later observations repeat the direction at smaller amplitudes. They do not repeat the deep event. The strongest concern is a second star sliding through Gaia’s dispersed image as the telescope turns.
- **Suggestive** — dilution by exposed dust or unequal obscuration of the stars can explain the red measurements. The wind’s intrinsic strength is unresolved.
- **Inconclusive** — A repeatable relation across decades, separate component fluxes and the orbit’s tilt. Using a brightness trough to estimate inclination requires assumptions about which emitting regions remain visible.

## Earlier work and physical scales

| Question | Published measurement or interpretation | Here |
|---|---|---|
| What varies? | [Crowther 1997](https://academic.oup.com/mnras/article/290/3/L59/996242) reported selective line disappearance with a simultaneous ~1.1 mag fade. Williams & van der Hucht (2000) considered a selective WC9 eclipse. [Kato et al. 2002](https://arxiv.org/abs/astro-ph/0205525) saw >2.7 mag excursions and considered obscuration of the wind. | Gaia G group medians 11.43–13.52, a factor of 6.8 in detected light. The local red continuum changed less. |
| Is there an orbital eclipse? | [Williams 2014](https://arxiv.org/abs/1408.6759) found frequent irregular eclipses. [Hill 2024](https://doi.org/10.1093/mnras/stae2183) obtained 241.54 ± 0.14 d. [Richardson et al. 2026](https://arxiv.org/abs/2602.23606) found an ASAS-SN g trough near phase zero, unlike V. | Within 0.15 cycle of the two conjunctions, median G was 12.52 vs 11.84. Median red contrasts were almost identical at 10.1% and 10.3%. No independent inclination fit. |
| How tilted is the spiral? | Tuthill et al. (2008) found 12° (0–16°). Compare Soulain et al. (2023) and Hill’s 44°/47° estimates. | A fixed exposed line and a fading companion predict the wrong sign. Differential obscuration still works, so these data do not disprove Richardson et al.’s orbital picture. |
| Could the outer star be responsible? | [Soulain et al. 2018](https://arxiv.org/abs/1806.08525) resolved a probable hot star about 0.98″ away at position angle ~75°. At their 2.58 kpc (~8,400 light-years) that projects to ~2,500 AU. | Gaia resolves this star in 21 usable G transits, median 14.35 (the overlap stress test uses the catalogue 14.34). The inner pair remains unresolved. The position along Keck’s slit provides a separate constraint. |
| Do line changes track brightness? | Hill’s Fig. 8 gives 5696 and 9711 Å variability, weak lines around two historical fades and a 2005 exception. | Gaia provides 30 simultaneous groups. Keck and ASAS provide 9 optical and 8 near-infrared matched time groups, both statistically inconclusive. |

## Methods and error budget

**Gaia.** The [design and control record](JOURNAL.md) preceded opening the target spectra. Use simultaneous G and low-resolution red-prism (RP) measurements from Gaia DR4. Divide each local spectrum by the median response of eight field stars. Fit a log-linear background to both shoulders of the carbon-rich blend. Average the fractional excess in the central seven interpolated samples. This index includes neighbouring lines, instrumental broadening and continuum curvature. A negative value can arise without absorption. Blue-prism contrast failed the minimum-strength test.

The 58 crossings yielded 53 usable RP spectra in 30 groups separated by gaps over a day. At G < 12 the median contrast was 10.6% (15 groups), compared with 4.9% at G ≥ 13 (four groups). These descriptive bins were chosen afterwards. The frozen continuous fit gives **−0.44 per magnitude** in units of median contrast, with an orbit jackknife error of 0.04. Removing one cycle at a time gives −0.47 to −0.42. Below −7 and above 0 samples the slopes are −4.459 and −4.453 percentage points per magnitude (−0.439 and −0.438 on one scale). The levels at G = 12 differ markedly, 11.68% and 6.86%. Among 29 groups with angles, adding offset gives slope −4.14, R² = 0.74 and reduces later prediction MSE from 13.5 to 4.7 squared percentage points. This correction is retrospective. Figure bars use the larger of within-group scatter where available and the 3.7 percentage point robust residual scale for contrast.

Under symmetric independent orbital-cycle contributions, **8/256** sign patterns are as extreme (p = 0.031). Shuffling individual groups gives 4/19,999 (plus-one p = 0.00025) but misses within-cycle coherence. The 16 early groups cut normalized squared error on the later 14 from 0.152 to 0.135. Only two of four later cycles improve. Excluding cycle 37 gives a 0.6% loss and using only flag 15360 also reverses the gain.

**Overlap and reddening.** Gaia’s [epoch crowding records](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_xp_epoch_crowding.html) flag the outer star on all 58 crossings. Dropping four with additional neighbours leaves slope −0.478. At scan offsets below −7 the line-count proxy (contrast × continuum) tracks G with magnitude slope 0.984. This is detector photometry. We lack a calibrated absolute line flux. Continuum tilt correlates with contrast at r = −0.87.

Two faint groups 184 days apart match bright scans within 5°. At continuum ratios 0.525 and 0.576, a constant observed line predicts 18% and 22% contrast. A common smooth screen gives 9.64–12.40% and 12.71–15.13%. Field-spectrum subtraction leaves a decline of at least five percentage points in both [stress tests](JOURNAL.md).

**Two alternatives without a wind change.** Let the line track G, while about 40% of bright 971 nm continuum stays visible, possibly extended 1,100–1,200 K dust. Predicted contrasts are **3.97% and 6.40%**, observed **4.08% and 7.34%**. Alternatively assign a third of the bright continuum to the carbon star and the rest to its hot companion. Fitting transmissions 0.22/0.33 for the WC9 star and 0.68/0.70 for the OB star reproduces both pairs by construction. Both explanations use the observed 971 nm continuum.

**A check at a different colour.** In those same scans only **29% and 33%** of the bright light remains at 802–836 nm, against 53% and 58% around 971 nm. With a constant 1,200 K blackbody contribution the prediction at shorter wavelengths is 27% and 34%. Two stars of identical colour fading by different but wavelength-independent amounts would instead retain 53% and 58%. Wavelength-dependent obscuration can still work. These are retrospective comparisons in the same crowded spectra.

**Can the dust supply that much light?** [Lau et al. (2020), Tables 3–4](https://arxiv.org/abs/2006.08695) put about 41% of the stellar luminosity in the warmer dust component. At their nominal 970 K a simple blackbody providing 40% of the bright continuum at 971 nm would need **more than twice the entire stellar luminosity**. At 1,200 K it needs 27–28%. Real grains can emit more efficiently at short wavelengths. This [energy check](JOURNAL.md#dust-power-and-colour) limits one simple explanation, without identifying the grains or measuring their temperature.

**Keck and ASAS.** We extracted 70 LRIS red and 102 NIRSPEC exposures from the [Keck Observatory Archive](https://koa.ipac.caltech.edu/). We summed around each stellar trace after local sky subtraction and integrated the continuum-normalized carbon excess, positive for emission. We used a 5577 Å sky anchor for LRIS and the separation from He I 10830 for NIRSPEC. Absolute equivalent widths are approximate. Within-night ranges measure repeatability. Alternative apertures and sidebands probe extraction errors.

Match nightly medians to grade-A ASAS-3 V photometry within three days. Combine nights within a week separately for each instrument. Exact two-sided rank tests give ρ = −0.13 (p = 0.74) at 5696 Å and −0.52 (p = 0.20) at 9711 Å. On the two August dates the nearest good V measurements were 14.15 and 14.12, **2.67 and 1.87 days later**. These do not establish equal brightness at the time of spectroscopy. Faint epochs can disappear from the ground survey altogether.

**Slit test, retrospective.** If all of the August change came from extra light diluting a fixed line-to-continuum ratio, the outer star would have to supply at least 92% of the August 1 continuum. Telescope offsets between exposures put the projected separation at 3.10 detector pixels. Adding that much shifted light with the measured spatial profile gives a 2.77-pixel displacement between the continuum and the continuum-subtracted line. We measure 0.31 pixel, with 0.26–0.62 across exposures. The discrepancy survives the extraction-width checks. This rules against simple dilution by that one star. It cannot distinguish obscuration from a change inside the unresolved pair.

## What could overturn this

Resolved spectrophotometry through a deep fade could separate the outer star, the inner pair and extended dust. Measure absolute 5696 and 9711 Å line fluxes together with the 820 nm continuum and the 1–3 µm dust spectrum. A constant red component should independently supply roughly 40% of the bright continuum near 971 nm. Only a change left over after independently constraining the extinction to each star and the extended emission would support changing wind excitation.

[Replay and data dictionary](REPRODUCE.md) · [Design, control failures and prior work](JOURNAL.md)

## External Handoff

1. Grant Hill’s Keck spectroscopy team could check the 2003 slit traces and the missing July 2004 run.
2. Noel Richardson’s Wolf–Rayet group at Embry-Riddle could test selective attenuation in its light-curve models.
3. Peter Tuthill’s University of Sydney group could compare fade times with resolved dust geometry.
4. Gaia’s DPAC BP/RP calibration team could test the overlapping spectra with the full instrument response.
5. The deciding observation would pair resolved imaging with both carbon lines on the same nights.
