# J0852+5142 · A probable 46.52-hour orbit survives a ten-year test

Two nights from December 2014 caught a faint star swinging from moving away from us to moving toward us. Its measured velocity fell by **176 ± 28 km/s** in a day. A fit to Sloan observations taken six to ten years later predicted a fall of 142 km/s. The best competing 49-hour solution predicted a rise, although its timing uncertainty leaves room for a fall.

[Adamane Pallathadka et al.](https://doi.org/10.3847/1538-4357/ae593f) already proposed 46.52 hours. **Established** here is the old velocity reversal. **Probable** is the identification of their period among competing cycle counts. We add a test on different photons, including two DESI spectra, and a much longer timing baseline. The companion's nature is **inconclusive**. Priority for this extension remains unresolved.

![Sloan velocity curve and independent velocity differences](motion.png)

Left, all 60 measurements folded on the joint fit. Each instrument has its own fitted offset. Bars combine the formal errors and the adopted floors. Right, predictions from the 52 modern Sloan spectra alone. Squares show the median and middle 68% within each fitted period family, circles the independent measurements. The BOSS plate's catalogue redshift was known before extraction. DESI was in the original survey screen. These are retrospective checks.

## Which readings matter?

| Data or comparison | Earlier work | This test |
|---|---|---|
| Identity | Pelisoli et al. (2018) subdwarf / pre-ELM candidate per the [published DR19 table](https://doi.org/10.3847/1538-4357/ae593f) | Gaia DR3 1017136594580182400, SDSS J085252.86+514246.6 |
| DR19 | 46.52 h, broad interval extending roughly 33 h below and 7 h above | Refit the 35 published velocities alone. Best 46.52 h, χ² 21.98 vs 26.90 at 15.80 h |
| Extra Sloan epochs | Outside those 35 | Fixed DR19 prediction on 17 exposures from five more nights gives χ² 18.32 vs 38.32 at 15.80 h. No refit or forecast variance in this diagnostic |
| DESI velocity change | [Swan et al. spectra and velocities](https://zenodo.org/records/23453342) | −90 ± 28 km/s. Modern Sloan predicts −91 vs −93 km/s. Checks the motion, barely separates the two long periods |
| BOSS plate 7303 | SDSS pipeline combined redshift −0.00030 | Two nights hidden in one file. Velocity difference −176 ± 28 km/s. Central forecasts −142 vs +69 km/s |
| All data | No unique alias assumed | χ² 38.83 vs 56.00 at 46.52 vs 49.30 h (54 degrees of freedom) |

## Physical scale

| Quantity | Value and assumption |
|---|---|
| Distance and atmosphere | About 544 light-years from the [EDR3 WD catalogue](https://doi.org/10.1093/mnras/stab2672) crossmatch, G 18.21, hydrogen model 8,122 K, log g 7.46, mass 0.362 ± 0.041 solar |
| Period and semi-amplitude | 2,791.12 ± 0.13 min and 85 ± 6 km/s within the preferred circular solution. These errors exclude switching aliases |
| Spectroscopic mass function | 0.125 solar masses from PK³/(2πG), with roughly 21% velocity-driven uncertainty |
| Companion | Minimum about 0.43 solar masses for the quoted primary mass and an edge-on orbit. A tilt raises the mass. A composite spectrum or biased primary mass would change this inference |

## Methods and strongest objection

The [95-star survey](sample.csv) joins two published searches by Gaia identity. We measured four hydrogen lines in Sloan subexposures and combined DESI red and blue velocities. [Every accepted velocity](velocities.csv.gz) enters once. The screen compared constant motion to exposure-averaged circular orbits from 18 minutes to 48 hours. Its rank is a way of finding follow-up targets. It missed the exact periods of three of four known systems. See the [calibration and selection record](JOURNAL.md).

**A daily alias beyond the original search could fit.** We extended the fit to 33 days, allowed a shift for each of modern Sloan, older BOSS and DESI, and added 10 km/s of independent noise and 12 km/s shared per observing night. We propagated local parameter covariance separately for each forecast. The 49-hour rival can shift its period enough to match both old nights after refitting. It still costs 17.2 more χ² overall. Raising the shared floor to 25 km/s cuts that margin to 5.1. In a slower-frequency search the preferred family survives dropping any one night. No claim of formal odds, a circularity measurement or a uniquely determined cycle count follows.

A new velocity sequence near phases where the rivals predict opposite directions could reverse this assessment. Broad hydrogen lines and uneven observing times limit the test. Spectra resolving both stars, infrared constraints or eclipses would be needed to classify the companion.

[Reproduce the analysis](REPRODUCE.md) · [RVs and published comparison](epochs.csv) · [Fits and deletions](checks.json)

## External Handoff

The SDSS-V white dwarf binary group could compare its DR19 period samples with these predictions.<br>
The ELM Survey team could test the primary mass with a new atmosphere fit.<br>
Use Gaia DR3 1017136594580182400 to acquire the target.<br>
Take velocity standards and spectra on both sides of the predicted velocity extrema over several nights.<br>
Compare the 46.52 and 49.30 h solutions before attributing the motion to a second white dwarf.
