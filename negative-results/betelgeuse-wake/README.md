> **Why this stopped** — The old spectra failed the test for a repeating wake. The predicted magnesium and carbon patterns failed too. A probable change in ultraviolet line shape across Betelgeuse survives.<br>
> Repeating the same sky positions in reversed scan order, across several orbital phases and stellar pulsation cycles, could separate a recurring wake from changing surface activity.

# Betelgeuse · No clear recurring wake, but a probable change across the star

Hubble looked across Betelgeuse just before its Great Dimming in 2019 and again six years later. The **southeast was brighter both times**. But the balance of blue and red light within specific iron and magnesium lines told a different story. In September 2019 the northwest had the larger blue-to-red ratio. In September 2025 the southeast did. **Magnesium gives the clearest evidence.** Its peaks exchange sides even after we shift the assumed centre. A separate integral across the wings agrees. For iron those errors together can erase the reversal.

**Why it matters.** A companion moving through Betelgeuse’s atmosphere might leave a wake. [Dupree et al. (2026)](https://doi.org/10.3847/1538-4357/ae2ed5) found that the central iron signatures looked similar at roughly this point in the proposed orbit, with or without a Great Dimming. A model can match the centre and still get the two sides wrong. The scans put the slit at nearly the same sky angle. The companion’s projected position could still differ substantially.

**The limit is geometry.** Hubble caught a surface mass ejection in 2019 before the Great Dimming and a much quieter star in 2025. The visits were 87 days beyond one nominal orbit apart. Hubble sampled narrow strips on a changing star. The data cannot tell us that gas reversed direction or that a companion caused the change. The proposed wake remains **inconclusive** here. Our original historical test failed, as did predictions about which side would have the larger magnesium and carbon ratios. The spatial finding is a retrospective measurement.

![Nearly coincident strips across Betelgeuse, magnesium profiles, opposite iron and magnesium gradients, all clean visits and the failed historical test](wake.png)

*A–B* show the slit footprint and the two outer spectra, each scaled to its own red peak. In *C–D* compare the two dotted lines at −50 and +50 milliarcseconds (mas). Bars propagate flux noise only. *E* shows the difference of log ratios between opposite pointings, subtracting −50 mas from +50 mas in instrument coordinates. The sky direction changes with telescope rotation. The diagonal shows equal contrasts. *F* compares phase windows in much older, unresolved observations. Each orbit label denotes a proposed cycle. The original sample was too thin for a seasonal error bar.

## What changed

The strongest comparison uses four 606-second exposures. For each side we divide the light in the blue part of a line by the light in the red part. A **side ratio** above one means the northwest has the larger blue share. The southeast can still emit more light overall.

| Hubble measurement | 18 Sep 2019 | 22 Sep 2025 |
|---|---:|---:|
| Phase on the published 2,109-day clock | 0.410 | 0.452 |
| Slit long axis, degrees east of north | −136.56° | −135.24° |
| Iron blue/red, centre | 0.927 | 0.868 |
| Iron blue/red, southeast / northwest pointings | 0.930 / 1.133 | 0.960 / 0.835 |
| **Iron side ratio**, integrated wings, four lines | **1.22** | **0.87** |
| Magnesium k blue/red, southeast / northwest pointings | 0.667 / 0.804 | 0.778 / 0.583 |
| **Magnesium k side ratio**, peak heights | **1.21** | **0.75** |
| Total iron wing light, northwest divided by southeast | 0.414 | 0.405 |
| Near-UV light, northwest divided by southeast | 0.338 | 0.330 |

**Probable** change in spatial line shape. All four iron lines agreed on the direction on each date. A second pair, October 2019 and August 2025, also changed sides in both ions. Both years used the same spectrograph and the same direction of scan. The two ions contribute separate photons and share pointing errors. A single extra visit would be weak evidence for an orbital effect. Even in December 2025 both gradients were positive again at a different angle.

## Earlier measurements and physical scale

| Prior observation | What this comparison adds |
|---|---|
| [Lobel & Dupree (2001)](https://doi.org/10.1086/322284) already saw opposing line asymmetries in 1998. Their radiative-transfer model gave motions of order 2 km/s. | The 1998 September iron side ratio is 1.88. Large spatial differences predate the Great Dimming. No velocity is inferred from a ratio here. |
| [Dupree et al. (2020)](https://doi.org/10.3847/1538-4357/aba516) found a bright, dense southeast region in 2019. Their Fig. 7 shows the southeast Mg k peak ratio rising to about 0.69 in September at 25 mas. | We get 0.68 there and 0.79 to the northwest. A rise at one location need not make that side the maximum. The sides change order in 2025. |
| [Dupree et al. (2026), §4.1 and Table 2](https://arxiv.org/abs/2601.00470) report central Fe II 2693 peak ratios of 0.48 in September 2019 and a similar pattern the following cycle. | The independently extracted central ratios track all seven published series. The extension here compares the off-centre profiles. Priority for that comparison remains unresolved. |

| Parameter | Scale and implication |
|---|---|
| Distance | [MacLeod et al.](https://arxiv.org/abs/2409.11332) give 172 (+13/−11) pc in a companion fit, about 560 light-years. [Radio work](https://arxiv.org/abs/2608.02847) adopts 222 pc. |
| Projected sampling | With an optical radius near 21 mas, the ±50 mas pointings are centred about 2.4 stellar radii out. Each offset is 8.6 AU at 172 pc or 11.1 AU at 222 pc. The effective 100 × 25 mas aperture mixes adjacent regions. The dashed circle in A shows the ~125 mas diameter UV continuum. Mg II extends at least 135 mas to either side (Dupree et al. 2020, Fig. 1). |
| Timescales | 2,196.4 days between September pairs versus 2,109 days nominal. A [2,169-day alternative](https://doi.org/10.3847/1538-4357/ad87f4) leaves only 27 days. The 87-day difference on the adopted clock is about one fifth of a 420-day pulsation or nearly half a ~200-day overtone. |

**Where was the companion candidate?** [Montargès et al. (2026)](https://doi.org/10.1051/0004-6361/202661023) report a 6.1σ source 52.32 ± 0.18 mas away at position angle 117.12° in December 2024. If that separation approximates maximum elongation on a circular edge-on orbit, multiplying by sin(2π × phase) puts Siwarha about 28 mas southeast in September 2019 and 16 mas southeast in September 2025. Both are on the same side, well inside the outer pointing centres. These are illustrations, not measured positions. The ±124 days on the adopted transit epoch exceed 87 days and shift both absolute phases together. That shared error cancels in their difference. The period has its own ±9-day uncertainty.

## Methods and uncertainty

For Hubble STIS E230M we used the four excited Fe II lines near 2693, 2725, 2728 and 2731 Å. We integrated fixed windows about the stellar velocity and averaged the natural log of blue/red across lines. For Mg II k we used peaks 45–155 km/s from line centre. The contrast is northwest minus southeast in log units. Positive commanded offsets point northwest on these visits, verified from aperture coordinates. See the [visit table](visits.csv) for every scan in **instrument** order, including failures.

| Source of uncertainty | September 2019 | September 2025 |
|---|---:|---:|
| Iron log contrast ± flux noise | +0.197 ± 0.019 | −0.140 ± 0.019 |
| Mg k log contrast ± flux noise | +0.187 ± 0.029 | −0.289 ± 0.027 |
| Iron, moving the centre up to 25 mas along the scan | +0.056 to +0.204 | −0.303 to −0.021 |
| Mg k, same shift | +0.090 to +0.187 | −0.307 to −0.197 |
| Iron, independent wavelength shifts up to ±5 km/s | +0.072 to +0.330 | −0.243 to −0.014 |
| Iron, both shifts together | −0.095 to +0.480 | −0.445 to +0.247 |
| Mg k, both shifts together | +0.090 to +0.187 | −0.307 to −0.197 |

These ranges test sensitivity. They are not confidence intervals. Shifting a wavelength window while keeping its maximum inside leaves a peak height unchanged by construction. That is why the Mg k rows match. With a smaller combined displacement (10 mas and 2 km/s) the iron ranges are +0.121 to +0.276 and −0.217 to −0.024. Even on the wider grid the decrease in iron contrast survives **if the errors repeat** on both dates. Changing illumination across the slit or real changes during the 85 and 94 minutes separating the two sides could still imitate a spatial pattern. Using iron **peak heights** weakens the 2025 contrast to −0.032. Magnesium still reverses when integrated away from strong narrow blends (+0.265 to −0.246). A shared profile with shifts, instrumental broadening and noise gave changes below 0.18 in 2,048 trials, versus 0.476 observed in k. This challenge only tests the specified instrumental model.

**Adversarial check.** We chose the September pair after examining iron. Among 53 overlapping pairs from different seasons within 5° of the same slit angle, 21 show an iron change at least this large and five do in Mg k. Counting opposite telescope rolls along the same axis too, after swapping the sides, gives **36 of 94** in iron and **13 of 94** in magnesium. Even September 2024 to September 2025 changes iron more (0.395 versus 0.337). These counts describe a variable atmosphere. They do not give a discovery probability. On 31 clean paired scans, adding the iron contrast to a model of orientation, brightness imbalance and wavelength shift cut the magnesium prediction error from 0.273 to 0.186 log units when leaving out whole seasons. This association is **suggestive**. The [journal](JOURNAL.md) includes the unsuccessful density test, all other epochs and the effect of excluding both years.

**Historical test · inconclusive.** We asked first whether the 2,109-day pattern persisted in 1978–96. Only 15 of 311 International Ultraviolet Explorer spectra passed the primary cuts. The two cycles gave opposite signs. Combining faint exposures later gave +0.096 ± 0.090 log units versus +0.427 in a modern five-position Hubble strip. The apertures see different mixtures of gas. The old data neither establish nor exclude recurrence.

[Replay and data dictionary](REPRODUCE.md) · [Decision record and prior work](JOURNAL.md) · [Exposure ledger](spectra.csv)

## External Handoff

1. Andrea Dupree’s group at the Center for Astrophysics could check the pointing and compare the full 2019 and 2025 scans.
2. The STScI STIS team could test slit illumination and wavelength offsets with the acquisition and wavecal files.
3. Morgan MacLeod’s group at the Center for Astrophysics could predict both wing ratios along the actual slit tracks.
4. A future Hubble visit should repeat the same orientation and reverse the scan order within a visit.
5. A gradient fixed on the sky would support spatial structure. One following scan order would implicate time or instrument effects.
