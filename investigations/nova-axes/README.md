# RS Ophiuchi · The 5183.6 Å trough biases some measurements of the red giant’s motion

RS Ophiuchi erupts when a white dwarf collects gas from a red giant. The giant’s speed helps us weigh the white dwarf. DK94, Brandi and Somero already found slow blue absorption or stationary iron emission in these spectra. Here we isolate the trough near Mg I b 5183.6 Å, test how it affects two historical wavelength settings and replicate the velocity contrast with independent telescopes.

**Established** — On 35 nights the Very Large Telescope saw red absorption lines swing back and forth while a deep trough near magnesium stayed close to the system's average speed. The difference in orbital motion was **18.9 ± 1.3 km/s**. Before opening a second set of spectra, we [predicted the sign and approximate size](https://github.com/EricHe98/astronomy-research/commit/1bdad0eb6fffc1291220cb2cfd611d8000f7054c) of that difference. A later series of 42 spectra contributed by four ARAS observers gave **15.1 ± 3.0 km/s**. These are amplitudes, half the peak-to-peak swing.

**Probable** — including the slow feature pulls some estimates of the giant’s speed down. **Suggestive** — gas around the binary may produce part of the trough. Blended stellar absorption and emission can do this too. **Inconclusive** — the exact white-dwarf mass. The red lines could overstate the motion of the giant’s center. Priority remains unresolved.

![Opposite sides of the orbit show different motions near magnesium and calcium. The independent ARAS difference follows the predicted phase.](nova.png)

*A–B use opposite parts of the orbit, |sin phase| > 0.65. Bands show the spread among nights. The spectrum near 5184 Å changes shape even as its deepest point stays nearly still. C uses all paired nights. D uses all 42 spectra, including the outliers. The band covers amplitude uncertainty at fixed phase. E remeasures the same modern spectra through two historical window settings and excludes the Mg b region in the masked rows. F shows Mg I b and Fe II rest wavelengths and both DK94 settings. The 5200 Å window extends to 5222.5 Å.*

## What this changes

A small error in speed matters because the binary mass function scales with **speed cubed**. A December Gaia analysis used the widely cited 17.5 km/s orbit and obtained a surprisingly light white dwarf. Several other observers had already measured a faster giant. Our contribution is the **same-exposure test** of how different speeds can arise, followed by a check with independent spectra. For a new mass fit, keep the spectral regions separate and model the slow absorption before combining velocities.

| Earlier work | Reported result | Comparison here |
|---|---|---|
| [Dobrzycka & Kenyon 1994](https://articles.adsabs.harvard.edu/pdf/1994AJ....108.2259D), DK94, Tables 1, 3 | 460 ± 5 d, giant K = 12.8 ± 2.0 km/s. The A1 V template gave K = 4.6 km/s. A 45 Å window near 5190 or 5200 Å. | Their published series as tabulated by Brandi gives 14.3 ± 2.2 at 453.6 d. Modern spectra in similar windows give 13.4–13.5 or 17.4–17.7 depending on setting and template. |
| [Fekel et al. 2000](https://ui.adsabs.harvard.edu/abs/2000AJ....119.1375F/abstract) and [Brandi et al. 2009](https://arxiv.org/abs/0902.2177), Tables 1–2 | Fekel’s infrared CO at 1.623 µm already gave 20 ± 1 km/s. Brandi's own K = 19.5 ± 0.7, combined circular giant orbit 17.5 ± 0.6, joint fit with hydrogen wings 17.1 ± 0.6. | Refit of their tabulation at one period with equal date weights gives 19.9 ± 1.5 for Fekel, 19.7 ± 1.4 for Brandi, 17.1 when the three giant series share a zero point. |
| [Brandi et al. 2009](https://arxiv.org/abs/0902.2177), blue cF absorption, 4000–5800 Å | Circular K = 8.0 ± 1.2 alone or 3.2 ± 0.9 km/s with DK94. | Our free-phase refit of their 20 night medians gives 7.56 km/s. This composite tracer differs from the single Mg trough. |
| [Somero, Hakala & Wynn 2017](https://arxiv.org/abs/1610.00914), Table 2 | K = 20.03 ± 1.04 near lithium over 2008–09. They identified stationary Fe II near 5169 and 5197 Å and questioned the hydrogen-wing method. | Independent red VLT spectra in 2012–15 give 20.2 ± 1.1. Hydrogen wings are unstable by season. |
| [Waikar 2026](https://doi.org/10.5281/zenodo.24986250), §4 and archived `pn8_rsoph_rv.json` | 24 Gaia spectra, −4 ± 5 d phase correction, K = 22.97 in the data release. Approaching pole 273° ± 9° if the giant sets the sign. | Same Gaia observations, grouped differently, give 22.2 ± 2.0, −6.2 ± 5.7 d. Using the VLT phase gives a projected pole at 274° with substantial model dependence. Replication. |
| [Bhattacharya & Bhattacharyya 2026](https://arxiv.org/abs/2612.35582), §4.16 and Table 12 | 75° (+7/−8), 1.96 ± 0.09 kpc, white dwarf 0.97 (+0.16/−0.13) solar masses. They explicitly test alternative speeds. | Our velocity-phased fit gives 69° at the center. Using the VLT speed changes the mass scale substantially at fixed geometry. |

### Physical scale and the strongest objection

| Quantity | Value or conditional calculation |
|---|---|
| Period, phase zero | 453.6 ± 0.4 d, giant in front at JD 2445043.54 ± 5. Adopted from Brandi. |
| Distance, light-center motion | About 6,400 light-years adopting the December distance. Our raw parallax is 0.482 ± 0.019 mas, light orbit 0.196 ± 0.021 mas, 0.38 AU at 1.96 kpc or 0.41 AU using the raw parallax. |
| Gaia DR4 reference | The published `nss_two_body_orbit` already gives 447.1 ± 6.6 d, 68.3 ± 9.1° and 0.188 ± 0.018 mas. See [Merc et al.](https://arxiv.org/abs/2612.03528) and the mass discussion by Mikołajewska & Shara (2017). |
| Inclination | **54–82°** across phase and brightness checks. The reference fit gives 68.8° with ≈8° local error. Bright and faint halves give 58° and 82°. Sparse late scans alone cannot constrain it. |
| If K = 17.5 km/s | Mass function 0.252 solar masses. White dwarf 1.00 solar masses at 68.8°, giant mass 0.8 solar masses. |
| If K = 20.16 km/s | 0.385 and 1.27 solar masses respectively, with the same assumptions. **The mass remains conditional on these inputs.** |

For a circular orbit, f = P K³/(2πG) = Mwd³ sin³(i)/(Mwd + Mgiant)². Varying K from 19.0 to 21.3, inclination from 60° to 80° and giant mass from 0.6 to 1.0 spans 0.92–1.74 solar masses. The upper end exceeds what an ordinary white dwarf can support. Those assumptions cannot all hold there. In particular, irradiation can weaken lines on one face of the rotating giant, shifting its apparent velocity. The measured [projected rotation of 11.7 ± 1.5 km/s](https://arxiv.org/abs/astro-ph/0603415) gives ample room for a bias of a few km/s. This is why the strongest claim concerns **the lines**.

## Methods and checks

**Discovery measurements.** We used 73 ESO UVES red-arm products on 36 nights. All 39 spectra in the shorter red setting covered both the magnesium and red windows on 35 nights. We cross-correlated seven segments across 6000–6250, 6330–6500 and 6600–6800 Å after correcting for Earth’s motion and removing the local continuum. A moving median stellar template gives differential velocities. Take the median by night, fit a constant plus sine and cosine at the published period, and call the resulting semi-amplitude K. The 36-night error combines the larger night or season jackknife (0.92 km/s) with a 0.57 km/s shift for the shorter-wavelength check.

**Which lines matter?** In the paired spectra we tracked the deepest smoothed point within −85 to +5 km/s of each laboratory wavelength, without fitting the orbit to find the minimum. At the published phase the signed sine amplitudes are +1.2 ± 1.1 km/s near Mg I 5183.604 and +20.9 ± 1.1 near Ca I 6439.075. A constant velocity fits the former with 4.3 km/s RMS. A line fixed to Earth’s atmosphere gives 21.7 and a line fully following the giant gives 13.6, each with its own offset. The 6493.8 Å comparison fails on nine boundary measurements. The 5184 region was selected after examining UVES. The independent test below is the protection against that choice.

**Does the result depend on picking the deepest point?** We also used the shape of each absorption feature. From each VLT profile we predicted what the later ARAS observers would see if the feature stayed still or moved with the giant. We averaged the errors over all 42 spectra. All three magnesium regions favor standing still. All four red regions favor moving, including the difficult 6494 Å blend. The 5184 and 6439 results survive dropping any one year or observer. This [retrospective comparison](JOURNAL.md#testing-the-whole-profile) uses the same spectra. It checks the measuring method and cannot identify the absorbing gas.

**The historical window.** We broadened the spectra to 12 km/s resolution, correlated against Aldebaran and Arcturus separately and excluded the Fe II 5198 region. Removing ±2.5 Å around each Mg b line raises the 5190-window K from 13.4–13.5 to 17.9–18.1 and the 5200-window K from 17.4–17.7 to about 18.9. The three red intervals give 20.2–20.5 with these same templates. Artificial 17.5 km/s orbits using the other giant recover 17.48–17.53. The 5187.5–5207.5 Å intervals also show depressed amplitudes away from Mg, and the hydrogen wings move in antiphase. Neither isolates the giant’s center of mass. DK94 used EG And and the old spectra have not been reprocessed. Our experiment demonstrates a mechanism, without assigning a correction to those data.

**Independent test.** The ARAS inventory contained 508 spectra. Of 148 with resolving power ≥8,000 and the required coverage, 42 lay outside the 2021 eruption and recovery window. We used all 42 on 39 dates. For each spectrum subtract the 5184 trough velocity from the median of six red estimates (three intervals × two templates), then fit one constant per observer and **only** the predicted sine. This cancels a common wavelength error. The independent contrast passes all [frozen criteria](JOURNAL.md).

- 27/42 spectra come from 2020. The red coefficient alone falls short at 11.7 km/s with terrestrial calibration or 16.8 with header corrections. CEL includes outliers and gives only 6.6 km/s in the difference.
- Omitting one observer gives 13.5–16.2 km/s. The two main observers separately give 16.3 and 15.9. A single spectrum from FTE contributes no slope after fitting its offset.
- None of 8,192 shuffled night phases matched the positive signal. That is a finite control count. Only six observing seasons contribute, including 27 spectra in 2020. All six season score contributions have the predicted sign, giving one equally extreme configuration in 64 sign flips under independent symmetric season errors.
- The jackknife error rises from 2.2 by night to 2.9 by season. We add 0.84 from moving ordinary-star controls and 0.06 from switching wavelength corrections in quadrature. The 3.0 km/s total is an empirical uncertainty, with limited calibration of long-term effects. Direct calcium minus magnesium gives 16.5 ± 4.5 km/s by season. A nearby blue-line comparison is less precise.
- The decisive next test is simultaneous optical and infrared spectroscopy at both velocity extremes. If isolated photospheric lines share the slow trough’s motion, or resolving the blend erases the contrast, the case for gas outside the photosphere weakens. If red and infrared speeds diverge, do not use the red K alone for a mass.

[Velocity table](velocities.csv) · [Decisions, failures and priority](JOURNAL.md) · [Offline replay, archive credits and column definitions](REPRODUCE.md)

### Acknowledgements

We thank T. Lester, J. Guarro Flo, C. Eldridge and F. Teyssier for the spectra contributed to the ARAS Eruptive Stars Programme and [ARAS Database](https://aras-database.github.io/database/rsoph.html) ([Teyssier 2019](https://ui.adsabs.harvard.edu/abs/2019CoSka..49..217T/abstract)). This work also uses observations from ESO’s La Silla Paranal Observatory, ESA Gaia and DPAC.

## External Handoff

1. The Nordic Optical Telescope FIES team and A. Somero’s collaborators could test the contrast on the 2008–09 spectra.
2. The CfA Digital Speedometer archive team could check the actual DK94 central wavelengths and template.
3. The ARAS Symbiotics Programme could obtain simultaneous spectra around orbital phases 0.25 and 0.75.
4. The Gaia compact-binary teams could fit separate velocity tracers and allow light-center dilution.
5. Simultaneous red, Mg I b and 1.623 µm CO spectra at both quadratures would test which lines follow the irradiated giant.
