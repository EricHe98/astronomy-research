# WD 0816−310 · Established 8.90-day brightness cycle, probable rotation

A nearby dead star gets dimmer every **8.90 days**. The dark part of this cycle falls near the strongest iron absorption measured by other telescopes. This gives observers a way to predict when to see the metal-rich side of the star.

[Bagnulo and colleagues](https://doi.org/10.3847/2041-8213/ad2619) discovered the evidence for a metal scar. Their seven magnetic measurements fitted several periods from two to sixteen days. They illustrated one at 10.89426 days. Gaia's 140 brightness measurements distinguish these clocks. The 8.90-day signal stands up in each half of the data. **Probable** rotation still allows a 17.81-day turn if two regions look alike. The geometry and the origin of the darkening are **suggestive**. We have no direct image of the surface and make no first-discovery claim.

![Brightness, field and iron measurements folded on the competing clocks](scars.png)

The same observations appear in both columns. Gaia measured the brightness in 2014–20. Field and iron are the same seven published observing sequences, spanning 2007–23. The curves are fitted separately. The rows do not represent three independent experiments. In particular, we did not observe iron and brightness simultaneously.

## What changes

| Prior work | Prior measurement | Present comparison |
|---|---|---|
| [Kawka et al. 2021](https://doi.org/10.1093/mnras/staa3421) | TESS sector 7 semi-amplitude limits 1.8% and 1.2% at 2 and 10 min | Gaia red semi-amplitude 0.67 ± 0.16%. Crowded TESS extraction is sensitive to detrending |
| [Bagnulo et al. 2024, Table 1](https://arxiv.org/abs/2402.16526) | Magnetic field −27 to +48 kG and iron equivalent width 3.17–5.60 Å. Illustrative period 10.89426 d | At the Gaia period, single waves give χ² 3.65 for the field and 1.02 for iron, each with four degrees of freedom |
| This archival measurement | Gaia DR4 5548080118369905408, 1,899 days between first and last accepted visits | Two-harmonic G fit gives χ² 185.4 vs 1,735.5 at 10.89426 d. The fitted period costs one additional parameter |

| Physical quantity | Value |
|---|---|
| Distance, temperature, mass | 19.4 pc (63 light-years), 6,250 K, 0.72 solar masses in Kawka et al. |
| Brightness period | 8.9026 d, allow about 0.001 d for season and waveform sensitivity |
| G brightness change | 2.86% peak to peak in the fitted wave. Fundamental semi-amplitude 1.31 ± 0.10% |
| Blue and red semi-amplitudes | 1.52 ± 0.20% versus 0.67 ± 0.16% at the same cycle, consistent with stronger blue absorption |
| Phase convention | Barycentric MJD 60000 TDB is phase zero. G minimum near 0.92, iron maximum near 0.84 and positive field maximum near 0.96. Use broad phase coverage |

## Method and strongest objections

We compared sine waves with free phase from 0.04 to 20 days. For WD 0816 we included the second harmonic to represent the asymmetric dip. We added a 0.2% noise floor and grouped nearby visits. Dropping 180-day blocks gives a 0.00045-day jackknife error. Changing to one harmonic shifts the period by 0.00087 day. The early and late fits give 8.9030 and 8.9020 days. A wave fitted to the first 64 visits recovers at 0.90 times its amplitude on the final 76. All 9,999 group sign flips scored below it. That is a conditional check after seeing the star, with a resolution of one in 10,000. It is not a survey false-alarm probability.

**Could two similar spots fool us?** Yes. At twice the period, adding odd harmonics improves χ² by only 6.35 for four extra coefficients. That does not establish alternating cycles. The magnetic curve alone actually fits 10.89426 days better (χ² 0.29). A flexible iron curve also fits it. The decisive information is the repeatable brightness variation. Sparse spectra, field-dependent line formation and changing surface contrast prevent a unique spot map. New polarimetry showing alternating field reversals would favor the longer rotation.

**Could this be instrumental?** Both time halves recover the signal in unrestricted searches. Blue and red measurements support it but share Gaia visits. The spectroscopic agreement uses separate observations. The TESS result is too dependent on background removal to serve as a secure confirmation. A repeat light curve with resolved neighbors and simultaneous field and iron measurements would settle the phase connection.

[Survey and failed checks](JOURNAL.md) · [Replay](REPRODUCE.md) · [All searched clocks](screen.csv)

## External Handoff

Stefano Bagnulo and the Armagh Observatory team could compare their FORS2 data with this clock.<br>
Jay Farihi at UCL could test the photometric phase with multiband monitoring.<br>
Use WD 0816−310, also known as SCR J0818−3110, and propagate its large proper motion.<br>
Sample at least two consecutive 8.90-day cycles with repeated polarimetry near light minimum and maximum.<br>
Measure the same iron window and compare signed magnetic field on alternate minima.
