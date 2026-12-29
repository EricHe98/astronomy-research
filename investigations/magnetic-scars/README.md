# WD 0816−310 · Gaia’s 8.90-day light cycle is probably the star’s spin

**Every 8.90 days, this dead star turns a little darker.** Gaia saw it from space. We used Gaia’s measurements to predict when it should dim from the ground, then tested that prediction on 3,690 ASAS-SN exposures. Even the 2,926 taken after Gaia’s last visit show the same rhythm. It also fits 16 years of measurements of the star’s magnetic field and the iron in its atmosphere.

**Established** brightness cycle, **probable** spin, **suggestive** connection to the darkening. Gaia DR4 published the frequency under a misleading solar-like classification. [Bagnulo et al.](https://doi.org/10.3847/2041-8213/ad2619) found evidence of a metal scar and illustrated one of several possible periods at 10.89426 days. We check the shape and stability of Gaia’s wave and compare its phase with their spectra. A 17.81-day rotation with two similar faces remains possible. **Priority unresolved.**

![Brightness, field and iron measurements folded on the competing clocks](scars.png)

The same observations appear in both columns. Gaia measured the brightness in 2014–20 and ASAS-SN in 2018–26. The green light-curve points average exposures in 16 phase bins, with errors grouped by month. The bottom two rows use the same seven published observing sequences from 2007–23. Shading marks the gap around the predicted iron maximum in that table. We fit each row separately. The preferred G fit spends one degree of freedom on the period. The rows do not represent three independent experiments. In particular, we did not observe iron and brightness simultaneously.

## What changes

| Prior work | Prior measurement | Present comparison |
|---|---|---|
| [Gaia DR4](https://gea.esac.esa.int/archive/), source 5548080118369905408 | `vari_classifier_feature` gives LS 0.11234065 d⁻¹ (8.9015 d, log₁₀ FAP −31.9) and hybrid 0.11233065 d⁻¹ (8.9023 d) | `vari_classifier_result` assigns SOLARLIKE (0.921), inappropriate for a white dwarf. No `vari_rotation_modulation` row. These frequencies share our photons |
| [Kawka et al. 2021](https://doi.org/10.1093/mnras/staa3421) | Model spectra predict 1.4% peak-to-peak in TESS | Bagnulo et al. found no convincing signal above 0.58% in five sectors. Only 10–15% of aperture light was the star’s. Dilution can hide such a wave |
| [Bagnulo et al. 2024, Table 1](https://arxiv.org/abs/2402.16526) | Magnetic field −27 to +48 kG and iron equivalent width 3.17–5.60 Å. Illustrative period 10.89426 d | At the Gaia period, single waves give χ² 3.65 for the field and 1.02 for iron, each with four degrees of freedom |
| [Farihi et al. 2024](https://arxiv.org/abs/2312.03845) | 6.2-hour spin in another polluted white dwarf, WD 2138−332 | Our blind search returns 0.258180 d for that control |
| [ASAS-SN Sky Patrol V3](https://asassn-v3.ifa.hawaii.edu/docs/citation.html), star 112636885 | Independent ground-based g exposures | Local two-harmonic fit gives 8.90256 ± 0.00088 days. The fitted minimum falls at phase 0.923 vs Gaia’s 0.919 |
| This archival measurement | 140 Gaia visits across 1,899 days | Two-harmonic G fit gives χ² 185.4 vs 1,735.5 at 10.89426 d. The fitted period costs one additional parameter |

| Physical quantity | Value |
|---|---|
| Distance, temperature, mass | 19.4 pc (63 light-years), 6,250 K, 0.72 solar masses in Kawka et al. |
| Brightness period | 8.9026 d, allow about 0.001 d for season and waveform sensitivity |
| G brightness change | 2.86% peak to peak in the fitted wave. Fundamental semi-amplitude 1.31 ± 0.10% with one harmonic, 1.28% with two |
| Blue and red semi-amplitudes | 1.52 ± 0.20% versus 0.67 ± 0.16% at the same cycle. Poor color fits limit interpretation |
| Phase convention | Barycentric MJD 60000 TDB is phase zero. G minimum near 0.919, iron maximum near 0.844 and positive field maximum near 0.96. Use broad phase coverage |

## Method and strongest objections

We compared sine waves with free phase from 0.04 to 20 days. For WD 0816 we included the second harmonic to represent the asymmetric dip. We added a 0.2% noise floor and grouped nearby visits. Dropping 180-day blocks gives a 0.00045-day jackknife error. Changing to one harmonic shifts the period by 0.00087 day. A third harmonic lowers χ² by 25.6 after refitting the period, so two harmonics are an approximation. The separately searched early and late fits give 8.9030 and 8.9020 days. A wave fitted to the first 64 visits recovers at 0.90 times its amplitude on the final 76. All 9,999 group sign flips scored below it. That is a conditional check after seeing the star, with a resolution of one in 10,000. It is not a survey false-alarm probability.

**Did the ground observations pass?** Yes. We fixed the Gaia period, phase and wave shape before retrieving ASAS-SN. Only its amplitude and camera-season baselines could change. The fitted fundamental is 41.2 ± 3.5 µJy overall and 41.0 ± 4.1 µJy after Gaia’s last visit. Fitting the ground wave freely at either period costs 136 more χ² at 10.89426 days. Doubling 8.90 days and allowing alternating minima buys only 1.54 for four extra coefficients.

**Light leaks between apertures.** A neighbor initially 16″ away shows about half the ground signal. Gaia resolves it and finds a semi-amplitude of only 0.037 ± 0.035% at this period. Subtracting the neighbor on the same ASAS-SN images still leaves 20.7 ± 5.0 µJy at the white dwarf. This supports the timing. Crowding prevents a precise measurement of the star’s intrinsic g amplitude.

**How unusual is the iron match?** A single sinusoid gives χ² 1.02 at 8.9026 d versus 87.2 at 10.89426 d (four degrees of freedom). Only 0.12–0.18% of random 2–20 d clocks fit this well under uniform frequency or log period, rising to 0.21% under uniform period. That measures alignment for seven fixed spectra. It does not include survey selection or alternative waveform searches.

**Two more spectra check the ordering.** [Kawka et al.](https://arxiv.org/abs/2010.15319) describe weak lines in 2008 and stronger ones in 2017. Neither observation entered the seven-point fit. Its Gaia-period model predicts iron widths near 3.0 and 5.7 Å respectively. The 10.89426-day sinusoid predicts 5.3 Å both times. These are qualitative comparisons across instruments. Two iron-rich regions on a 17.81-day rotator could also fit that order.

**Does iron cause the dimming?** Unclear. The fitted iron maximum precedes light minimum by 0.075 cycle (16 h). Forcing peak iron at light minimum raises χ² to 40.3. The seven measured iron widths leave phases 0.45–0.91 unsampled. Removing the 2007 point cuts the rival’s χ² to 6.36. Removing 26 March 2023 reverses the iron preference (0.59 vs 0.16). A ±0.001 d period change shifts the relative phase by ±0.071 cycle across the spectroscopy and about ±0.044 cycle (±9.4 h) from the Gaia mean epoch to early 2027. These are timing sensitivities, before any change in surface structure.

**Could two similar spots fool us?** Yes. At twice the period, adding odd harmonics improves χ² by only 6.35 for four extra coefficients. At 17.81 d a single field wave still gives χ² 6.74/4. Iron gives 82.91/4 with one wave but 0.006/2 with two. The extra flexibility can fit seven points without establishing alternating cycles. The magnetic curve alone actually fits 10.89426 days better (χ² 0.29). A flexible iron curve also fits it. The decisive information is the repeatable brightness variation. Sparse spectra, field-dependent line formation and changing surface contrast prevent a unique spot map. New polarimetry showing alternating field reversals would favor the longer rotation.

**Could this be instrumental?** Both time halves recover the signal in unrestricted searches. Seven nearby Gaia stars have fitted semi-amplitudes below 0.06% at this period. Blue and red measurements share Gaia visits. Requesting VALID_DATA=false admitted nine RP outliers removed by the robust cut. Even then the red fit gives χ² 426/120, so the color contrast is tentative. The spectroscopic agreement uses separate observations. The TESS result is too dependent on background removal to serve as a secure confirmation. A repeat light curve with resolved neighbors and simultaneous field and iron measurements would settle the phase connection.

[Survey and failed checks](JOURNAL.md) · [Replay](REPRODUCE.md) · [All searched clocks](screen.csv)

## External Handoff

Stefano Bagnulo and the Armagh Observatory team could compare their FORS2 data with this clock.<br>
Jay Farihi at UCL could test the photometric phase with multiband monitoring.<br>
Use WD 0816−310, also known as SCR J0818−3110, and propagate its large proper motion.<br>
Try polarimetry near 05:00 UTC on 28 January and 6 February 2027, weather and scheduling permitting.<br>
The fitted 8.90-day field wave predicts two positive signs. The 17.81-day wave predicts negative then positive. Repeat across more cycles to test stability.
