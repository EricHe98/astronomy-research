# J0852+5142 · Three telescopes favor a probable 46.52-hour orbit

**Does this star take just under two days to circle its unseen companion, or just over?** Viewed at the same time each night, both orbits look almost the same. An observation from China caught the star when the two fits put it on opposite sides of its motion. The light indicates it was moving away, as the shorter orbit predicts. This comparison depends on how accurately we can align the telescopes’ velocity scales.

Two nights from December 2014 caught a faint star swinging from moving away from us to moving toward us. Its measured velocity fell by **176 ± 28 km/s** in a day. A fit to Sloan observations taken six to ten years later predicted a fall of 142 km/s. The best competing 49-hour solution predicted a rise, although its timing uncertainty leaves room for a fall.

[Adamane Pallathadka et al.](https://doi.org/10.3847/1538-4357/ae593f) already proposed 46.52 hours. **Established** here is the old velocity reversal. **Probable** is the identification of their period among competing cycle counts. We add a test on different photons, including two DESI spectra, and a much longer timing baseline. A compact companion is **probable** if the primary mass estimate holds. Priority for this extension remains unresolved.

![Velocity curve, forecasts for BOSS and DESI, a separate LAMOST visit and opposite predictions for two future nights](motion.png)

**A** shows the 60 measurements from 2014 onward folded on the joint fit. Each instrument has its own fitted offset. Bars combine the formal errors and the adopted floors. **B** shows predictions from the 52 modern Sloan spectra alone. Squares show the median and middle 68% within each fitted period family, circles the independent measurements. The BOSS plate's catalogue redshift was known before extraction. DESI was in the original survey screen. These are retrospective checks. The Sloan-only 49.29 h rival shifts to 49.30 h in the joint fit. **C** compares the two joint fits to LAMOST, which neither fit used. Bars are one standard error. **D** shows an observing test that removes constant offsets.

## Which readings matter?

| Data or comparison | Earlier work | This test |
|---|---|---|
| Identity | [Pelisoli et al. (2018), Table 2](https://doi.org/10.1093/mnras/sty011) sdA, 7,869 ± 31 K, [log g 5.447 ± 0.107](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/MNRAS/475/2480). Possible pre-ELM per the [published DR19 table](https://doi.org/10.3847/1538-4357/ae593f) | Gaia DR3 1017136594580182400, SDSS J085252.86+514246.6 |
| DR19 | 46.52 h, −33/+7 h (2nd–97th percentiles) | Refit the 35 published velocities alone. Best 46.52 h, χ² 21.98 vs 26.90 at 15.80 h |
| Extra Sloan epochs | Outside those 35 | Fixed DR19 prediction on 17 exposures from five more nights gives χ² 18.32 vs 29.57 for the 49.30 h family and 38.32 at 15.80 h. No refit or forecast variance in this diagnostic |
| DESI velocity change | [Swan et al. spectra and velocities](https://zenodo.org/records/23453342) | −90 ± 28 km/s. Modern Sloan predicts −91 vs −93 km/s. Checks the motion, barely separates the two long periods |
| BOSS plate 7303 | SDSS pipeline combined redshift −0.00030 | Two nights hidden in one file. Velocity difference −176 ± 28 km/s. Central forecasts −142 vs +69 km/s |
| SDSS-I, 29 November 2000 | Plate 447, fiber 63 | Three 900 s exposures average −17 ± 17 km/s before offset uncertainty. The joint orbit predicts −4 km/s. A separate fit admits another cycle count near 2,791.43 min |
| LAMOST DR11 | [867705159](https://www.lamost.org/dr11/v2.0/spectrum/fits/867705159), MJD 59198, DA, g S/N 7.05 | Original +49 ± 33 km/s. A separate fit gives +51 ± 31 km/s (formal). The joint solutions predict +60 ± 8 or −99 ± 7 km/s. Excluded from orbit fits |
| 2014–24 joint fit | No unique alias assumed | χ² 38.83 vs 56.00 at 46.52 vs 49.30 h (54 degrees of freedom) |

The 52 modern Sloan observations alone predict a BOSS drop at least this large in **16.9%** of draws for 46.52 h versus **0.45%** for 49.29 h, including measurement error. The predictive density at the measured swing is 26 times higher in the first family. This tests the old spectra out of sample, conditional on each local fit. The coadd redshift was already known and the plan recorded no numerical prediction. Adding BOSS to Sloan and DESI raises the refitted χ² gap from 11.87 to 17.17.

**Could a calibration error switch the answer?** In the 2014 BOSS spectra all four hydrogen lines shift toward us by 154–205 km/s. We let each line have its own irregular shape and obtained a common change of −173 km/s. Two night-sky features shift by less than 2 km/s. This checks the measurement on the same light.

The 2020 LAMOST spectrum gives +50 ± 49 km/s in red light and +52 ± 40 in blue. On the same plate, 22 comparison stars differ from Gaia by a median −6 km/s with 12 km/s scatter. **None passed on the target’s own spectrograph**, and those comparison stars have different line shapes. The longer orbit misses by 3.7 or 2.5 combined standard errors allowing 25 or 50 km/s of additional uncertainty in the velocity scale. An unrestricted offset erases this test entirely. The coadd result was already known when we designed the controls. The [journal](JOURNAL.md) explains why we keep the orbit **probable**.

## Physical scale

| Quantity | Value and assumption |
|---|---|
| Distance and atmosphere | About 544 light-years from the [EDR3 WD catalogue](https://doi.org/10.1093/mnras/stab2672) crossmatch, G 18.21, hydrogen model 8,122 K, log g 7.46, mass 0.362 ± 0.041 solar |
| Period and semi-amplitude | 2,791.12 ± 0.13 min and 85 ± 6 km/s within the preferred circular solution. These errors exclude switching aliases |
| Spectroscopic mass function | 0.125 solar masses from PK³/(2πG), with roughly 21% velocity-driven uncertainty |
| Companion | Edge-on minimum 0.427 solar masses, or 0.404–0.450 as the primary runs from 0.321 to 0.403 at fixed mass function. A tilt raises the mass |
| Unresolved light | [Gaia DR3](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=I/355/gaiadr3) parallax 6.006 ± 0.137 mas gives M_G 12.10, BP−RP 0.35. [Pan-STARRS1](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=II/349/ps1) grizy 18.33, 18.25, 18.28, 18.35, 18.37 AB. [CatWISE2020](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=II/365/catwise) W1 17.68 ± 0.08 Vega gives M_W1 11.57 |

Even a 0.40-solar-mass [M2.5 dwarf](https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt) would outshine the whole system by about 2.4 mag in G and 5.5 mag in W1 at this distance. That rules out an ordinary main-sequence companion in the quoted mass range. A second white dwarf is plausible. The large discrepancy between the spectroscopic and catalogue surface gravities means the model mass range may understate the uncertainty.

## Methods and strongest objection

The [95-star survey](sample.csv) joins two published searches by Gaia identity. We measured four hydrogen lines in Sloan subexposures and combined DESI red and blue velocities. [Every accepted velocity](velocities.csv.gz) enters once. The screen compared constant motion to exposure-averaged circular orbits from 18 minutes to 48 hours. Its rank is a way of finding follow-up targets. It missed the exact periods of three of four known systems. See the [calibration and selection record](JOURNAL.md).

**A daily alias beyond the original search could fit.** We extended the fit to 33 days, allowed a shift for each of modern Sloan, older BOSS and DESI, and added 10 km/s of independent noise and 12 km/s shared per observing night. We propagated local parameter covariance separately for each forecast. The 49-hour rival can shift its period enough to match both old nights after refitting. It still costs 17.2 more χ² overall. Raising the shared floor to 25 km/s cuts that margin to 5.0. With only formal errors the best fit gives χ² 50.0/54 and a gap of 53.1. Allowing eccentricity gives e = 0.022 and improves χ² by only 0.07 for two parameters. In a slower-frequency search the preferred family survives dropping any one night. No claim of formal odds, a circularity measurement or a uniquely determined cycle count follows.

**Why two days is difficult.** The two fitted frequencies add to 1.002761 cycles per day, almost exactly one rotation of Earth relative to the stars. Our short nightly sequences alone cannot distinguish the directions. After subtracting each night’s mean from both data and models, χ² is 36.54 at 46.52 h and 33.88 at 49.30 h, versus 34.41 for no change. Most information comes from calibrated differences *between* nights.

**A test without that assumption.** Take two 20-minute spectra seven hours apart with the same instrument. At Apache Point the target is over 40° high at the proposed midpoints. A falling velocity on the first night and a rising one on the second favor the shorter orbit. The reverse would favor the longer one.

| UTC midpoints, velocity at 10:30 minus 03:30 | 46.52 h model | 49.30 h model |
|---|---:|---:|
| 27 January 2027 | −70 [−88, −46] km/s | +67 [+48, +83] km/s |
| 28 January 2027 | +69 [+41, +87] km/s | −67 [−82, −48] km/s |

These are medians and central 95% ranges within each circular solution under the 25 km/s nightly floor. They exclude future measurement errors and other cycle counts. A stable zero point cancels within each night. Monitor drift and aim for ≤20 km/s precision per spectrum. Spectra resolving both stars, a joint atmosphere and parallax fit or eclipses would be needed to classify the companion.

[Reproduce the analysis](REPRODUCE.md) · [RVs and published comparison](epochs.csv) · [Fits and deletions](checks.json)

## External Handoff

The SDSS-V white dwarf binary group could compare its DR19 period samples with these predictions.<br>
The ELM Survey team could test the primary mass with a new atmosphere fit.<br>
Use Gaia DR3 1017136594580182400 to acquire the target.<br>
Take velocity standards and bracket the predicted zero crossings on 27–28 January 2027 UTC.<br>
Compare the 46.52 and 49.30 h solutions before attributing the motion to a second white dwarf.
