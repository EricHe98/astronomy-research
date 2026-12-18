# Kepler-451 · Probable infrared signal from a heated star

## Maintainer’s brief

**What changed.** A red dwarf circles a much hotter star once every three hours. The hot star lights up one side of its companion. Earlier astronomers saw the effect in visible light. We measured how much the system brightens in two infrared bands as the illuminated side turns into view. The swing from faint to bright is **about one fifth of the average light**. The likely source is the heated face of the red dwarf. Independent confirmation with Roman is **inconclusive**.

**Why believe it?** The time of the eclipses was already known. We could predict which part of every orbit should be brightest before looking at the infrared brightnesses. The signal has the predicted sign in all 20 usable NEOWISE seasons, in both bands. It survives reversing the telescope’s scan direction. Nearby stars measured against the same clock show much smaller changes. Data taken in 2010 also brighten on cue, although they come from the same telescope.

**Why care?** Two calculations fitted the visible-light observations while treating the incoming heat very differently. Anyone modelling this pair can now try a test the visible-light fit alone cannot provide. Can the model reproduce the extra infrared light when the heated face comes into view? The measured amounts are in the [specialist report](REPORT.md). Even a simple check turned up a problem. A model that treats the hotter star as a perfect thermal emitter predicts more infrared light from that star alone than we see from the whole system.

![The system brightens around the middle of its orbit in two infrared bands. Both plots compare the measured rise with a constant and two example heating strengths.](light.png)

Read either panel from left to right as one trip around the orbit. The coolest view is near the ends. We see the most of the heated face halfway across. The grey strips are where one star can hide part of the other. The fitted rise between those strips is the evidence. The two panels share visits and a camera.

**What could be wrong, in order of importance?**

1. **Which star changed?** WISE blends light from a small patch of sky. The [aperture test](location.png) favours a central source, but a fainter peak lies only about 4.4 arcseconds away. Even the smaller circle includes it. The clock makes a coincidental interloper less likely. Only spatially resolved changes would settle this.
2. **Did a second telescope confirm it?** Roman separates the stars, but flagged pixels left four useful visits where the test required seven. We copied the pattern onto comparison stars before trying another filter. Their scatter quadrupled. We stopped there.
3. **How much heat is returned?** The best-fitting time of maximum shifts between the early and late data, especially in the longer-wavelength band. A specialist would ask for resolved infrared light curves and a realistic stellar spectrum before drawing conclusions about energy transport.

![Roman shows the field and the detector pixels excluded from the measurement. The copied mask makes the comparison stars look variable.](masks.png)

**What would settle it?** Observe this field through several complete orbits at 3–5 micrometres with enough resolution to separate peaks 4.4 arcseconds apart. Measure the light of each source separately. Compare the bright and faint parts of the orbit on different nights and detector positions. The binary should provide the extra light and the other sources should stay steady.

[Specialist report](REPORT.md) · [Reproduction and evidence](REPRODUCE.md) · [First decision](SELECTION.md) · [Research journal](JOURNAL.md)
