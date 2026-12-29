# ASASSN-22gm · An outburst and deep 41-minute eclipses in a probable helium-accreting binary

In May 2022 this faint blue star flared into view. Every 41½ minutes about **93% of its visible light disappears**. Two spectra from Chile show the same four bright helium lines. Together with the dwarf-nova outburst, the evidence points to a white dwarf feeding on helium-rich gas from a close companion.

**Established.** ASAS-SN recorded the outburst. Gaia predicted eclipses in four TESS observing runs. The helium pattern also repeated in a second Sloan Digital Sky Survey exposure using a test fixed on the first one we examined. The exposures were a day apart but covered almost the same part of the orbit. Neither caught an eclipse.

**Probable.** The gas being transferred is helium-rich, and the object passing in front casts a wider shadow than the bright region it hides. The sharp fall and the time spent near darkness favour unequal sizes. If the light comes from a hot patch in a disc, the eclipse measures that patch. Inferring the size of a whole star from it would be risky.

**Inconclusive.** A rotating disc can explain the spectrum, but one broad emission line with stronger absorption in the middle can mimic two peaks. We find no convincing hydrogen signature. These spectra could miss weak hydrogen, so a strictly hydrogen-free AM CVn classification remains open. One blue Gaia measurement also contradicts both simple eclipse shapes.

ASAS-SN and the [AAVSO Variable Star Index (VSX)](https://www.aavso.org/vsx/index.php?view=detail.top&oid=2227214) have priority for the known variable and its eclipsing identification. We measured the eclipse shape and recurrence time, tested them with other detectors and found independent evidence of helium emission. **Priority is unresolved for both the ephemeris and spectroscopy.** We could not inspect the full comparison table in Kojiguchi et al. (2025). The old period misses by half a cycle in about four days. With the new one, an observer can plan to catch the roughly 100-second event.

**Why it matters.** A cool star stripped down by a dense companion can still cast a large shadow. A deep eclipse lets observers isolate the light of the individual components and, if they also see where the gas stream hits a disc, measure how much mass the stripped star has left. That is a way to test how these exceptionally tight pairs form. A [recent spectroscopic search](https://arxiv.org/abs/2610.40346) counted just 17 deeply eclipsing helium-accreting systems under its definition. We cannot add this one to that count yet.

![Gaia eclipse edges favour a larger silhouette. One reserved blue reading conflicts with both fits. TESS repeats the dip at the predicted times. The same four helium lines show two bright wings on both nights.](eclipse.png)

*In A, each point is one detector crossing on one of five visits. The green band spans example radius ratios 2–18, with 6 drawn in full. It is a model range. In C the same curves predict measurements on other detectors, assuming the eclipse looks alike in each colour. Negative fluxes are possible after sky subtraction. In D, folding the best fit at the VSX period on the new clock smears its dip nearly flat. The TESS integrations blur the edges. E and F compare four helium lines on the same speed scale. The curves fitted to E were applied to F unchanged in relative units. The two rival curves are hard to tell apart.*

### What could change the interpretation?

1. **We measured the size of the light source.** A hot patch on a star or in a disc can be smaller than the star itself. The measured contrast could then occur even with two similarly sized stars. Eclipse geometry alone cannot identify the donor or establish that both stars are white dwarfs. The outburst and repeated spectra supply the evidence for accretion.
2. **Only one Gaia visit catches the return of the light.** An earlier detector on that pass found 37 ± 6% of normal light where the equal-radius fit predicts 69%. On another pass a blue detector found 92 ± 12% where the larger shadow predicts 17%. Both proposed shapes struggle with that point. Rapid observations in several colours through several complete eclipses would decide whether the shape repeats.
3. **A nearby red star contaminates the TESS images.** Gaia resolves the pair and saw the red star stay bright through all five events. A blend closer than Gaia can resolve remains possible, although any steady light inside the Gaia measurement has very little room to hide.

**The blue exception matters.** The blue detector saw 92 ± 12% of normal light 20.8 s after the predicted centre, about **6.3σ** above the six-to-one shadow model and 3.0σ above the equal-radius fit. In a helium-accreting binary a hot spot where the stream hits the disc could reappear before the white dwarf. A brief disc flare or a detector error could instead affect just one reading. The exposures were sequential. Simultaneous colours would test whether excess blue light returns at the same phase or appears sporadically.

**Can the blue light simply return earlier?** We gave the blue light its own eclipse time and depth. It fits best about 20 seconds early. But even then the six-to-one model misses badly (χ² 14.3 for four readings and two fitted quantities). Removing the single most discrepant point cuts the gain from shifting the clock from 34.0 to 1.9. The other detectors tell a different story. Sky Mapper and the red detector together give χ² 6.3 for the larger shadow versus 51.2 for equal radii. The blue readings alone favor equal radii, 23.4 versus 52.9. **Neither shape predicts all three detectors well.** These [retrospective comparisons](JOURNAL.md#does-the-blue-source-have-a-different-clock) share visits with the original measurement.

## Prior work and measurements

The target is WDJ195655.26−482040.29, Gaia DR4 **6670750931346599936** at 299.230125°, −48.344549°. [Search record and limitations](JOURNAL.md) · [Reproduce the analysis](REPRODUCE.md)

| Source | Earlier value or interpretation | This analysis |
|---|---|---|
| [ASAS-SN discovery record](https://www.astronomy.ohio-state.edu/asassn/transients.html) | 2022 Apr 29.37, g > 18.2. May 1.43, 15.1. May 3.31, 14.8. | The discovery notes show a rise exceeding 3.4 mag in the reported difference light. The 4.1 mag VSX range is a separate catalog comparison. These data give no recurrence interval. |
| [VSX 2227214 via VizieR](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=B%2Fvsx%2Fvsx&-c=299.230125+-48.344549&-c.rs=20&-out.all=1) | UG/IBWD+E, 14.8–18.9 in g, 0.028900 d (41.616 min), epoch 2459705.53602 | 0.02880167367 d (41.47441 min) between deep eclipses. The 8.495 s difference per cycle does not measure orbital decay. |
| [Gentile Fusillo et al.](https://arxiv.org/abs/2106.07669), [EDR3 table](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J%2FMNRAS%2F508%2F3877%2Fmaincat&-c=299.230125+-48.344549&-c.rs=10) | Parallax 3.123 ± 0.264 mas. Single-star fits give 17,988 ± 4,772 K and 0.73 ± 0.25 solar masses for hydrogen, 18,731 ± 7,314 K and 0.80 ± 0.37 for helium. | DR4 parallax 3.142 ± 0.162 mas. Those masses are plausible inputs to eclipse models. The data do not choose between the atmospheres. |
| [Kojiguchi et al. 2025](https://doi.org/10.1093/pasj/psaf092), [SIMBAD object list](https://simbad.idia.ac.za/simbad/sim-ref?bibcode=2025PASJ...77.1126K&simbo=on) | ASASSN-22gm is associated with this study of GP Com. Its full tabulation was unavailable for comparison. | Priority unresolved for eclipse timing and spectroscopy. The GP Com outburst in that paper is a separate event. |
| [Green et al. on Gaia14aae](https://arxiv.org/abs/1802.00499), a different binary | 49.7 min, fully eclipsed white dwarf, masses 0.87 ± 0.02 and 0.0250 ± 0.0013 Suns | A comparable geometry is possible here. The separate contacts needed for that kind of mass measurement are missing. |
| [SDSS DR20](https://www.sdss.org/dr20/bhm/data/spectra/), field 106042 | Two public spectra, 4 and 5 September 2024. The 5 September pipeline galaxy fit has redshift 0.938 and a warning flag. | Four neutral helium lines repeat close to their laboratory positions. [Line measurements](#what-the-two-spectra-tell-us) |
| [Green et al. on Gaia14aae](https://arxiv.org/abs/1902.01213) | Double-peaked Hα limit of 1.14 Å, with no hydrogen detection | Our comparable sensitivity is only about 7–10 Å. We cannot exclude weak hydrogen. |

### Physical scale

| Quantity | Evidence or assumption |
|---|---|
| Brightness and distance | Gaia G 18.896, BP−RP −0.160. About 1,020 light-years (960–1,094), absolute G 11.41 (11.27–11.55) before extinction. Invert parallax with a +0.046 mas adjustment and span one formal error plus [0 to +0.092 mas](https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu3ast/sec_cu3ast_results/sec_cu3ast_syst.html) as a sensitivity check. |
| Mid-eclipse, constant period | BJD TDB 2456946.077443 ± 0.000026 plus **2,488.464605 ± 0.000049 seconds** per cycle. The errors assume the selected cycle count and a stable shape. Recheck the epoch before precision timing. |
| Light lost and duration | Roughly 91–95% in G. About 37–45 s to fade, roughly 100–110 s from first to last contact in representative fits. Allowing missing visits broadens the latter to about 129 s. No direct measurement of the full duration of totality. |
| Helium emission | The bright peaks sit roughly 700–750 km/s to either side of the centre. A model with gas orbiting in a ring gives a different speed, about 880–950 km/s projected along the line of sight. The inferred ring would fit inside the region bound to a 0.80 solar-mass accretor. [Physical assumptions](JOURNAL.md#the-strongest-alternatives) |
| Example A | Assume a 0.70 solar-mass helium-atmosphere white dwarf emitting 93% of G. At zero extinction the implied temperature is 15,300 K and radius 7,900 km. A lobe-filling companion could have a radius of 30,500 km and mass of 0.013 Suns, with 246,000 km between centres and a tilt of 85° to the line of sight for the orbital axis. |
| Example B | Assume 0.85 Suns instead. The same calculation gives 18,000 K, 6,660 km, a companion of 40,500 km and 0.032 Suns, separation 264,000 km and tilt 83°. Both separations fit inside the Earth–Moon distance. |

These are **conditional examples**. We interpolate [Montréal white dwarf models](https://www.astro.umontreal.ca/~bergeron/CoolingModels/), match the absolute G flux, and combine Kepler's law with [Eggleton's equivalent Roche radius](https://doi.org/10.1086/160960), the size of a star just filling its gravitational boundary. The assumed 0.55–1.00 solar masses, hydrogen or helium and 0–0.14 mag of extinction allow temperatures of about 12,300–28,000 K. Some choices fit the colours poorly. The companion density near 220 g/cm³ largely follows from the 41-minute period **if** it fills that boundary. Neither a merger time nor a gravitational-wave amplitude is reliably constrained.

## Methods and error budget

**Finding the signal.** A detector looking for abrupt changes during Gaia visits recovered all five hidden benchmark binaries. It also flagged 1/45 comparison stars, rising to 3/45 when we restored readings excluded only from the source mean. This star needed that change to pass the repeat screen. It ranked first among 50 deep candidates for prior-work checks in a 2,407-star search. These are selection counts. The blind test of this particular prediction used new TESS photons.

**Clock.** We used 587 accepted measurements over 70 visits, normalizing each astrometric detector (AF) by its median. We converted Gaia times from TCB to barycentric TDB. A uniform circle crossing a straight edge, averaged over 4.4 s, with a robust loss and 2.7% extra flux error gave four fading edges and one recovery. We tested every integer cycle count between the outer fades for 5 min to 1 day. Only one count survived the timing, width and missing-eclipse tests in the [journal](JOURNAL.md). The four fades scatter by less than a second over 51,533 cycles. We added 2 s per edge and propagated the covariance including the single recovery. The predicted uncertainty grows to 4–6 s during the short TESS sectors.

**Independent test.** From 15 × 15 pixel [MAST TESS cutouts](https://mast.stsci.edu/tesscut/) we retained finite, quality-zero frames in adequately sampled daily blocks. We removed a sky plane, daily quadratic and four components from the outer pixels. A flight pixel-response model measured light lost at the Gaia position. We replaced the detector-wide light-time correction with one for the target, allowing up to 2 s for the omitted spacecraft orbit. We integrated the prediction over each exposure and applied the same linear filters. Only the amplitude was fitted in the primary test.

| TESS sector | Exposure | Used frames | Eclipse template scale, electrons/s |
|---|---:|---:|---:|
| 67 | 200 s | 8,498 | 4.29 ± 0.54 |
| 94 | 200 s | 9,403 | 4.41 ± 0.51 |
| 104 | 200 s | 9,725 | 4.61 ± 0.56 |
| 105 | 200 s | 9,030 | 3.89 ± 0.49 |
| 13, supplementary | 1,800 s | 1,108 | 5.67 ± 2.93 |
| 27, supplementary | 600 s | 2,782 | 4.67 ± 1.31 |

The scale multiplies the fractional eclipse template. The actual peak loss in a 200 s exposure is only about 1.3 electrons/s. For the four short sectors the scale is 4.28, with formal, delete-day and delete-sector errors of 0.26, 0.22 and 0.16. We use **±0.35** after inflating by the off-phase scatter of 1.32. Even doubling the formal errors clears the predeclared threshold. Smooth variations are visible. Adding three orbital harmonics after inspection reduces the scale to **3.35 ± 0.39**. This model spread matters more than the formal precision. Letting the phase move shifts the eclipse by +10 s (about 5 s statistical error, plus forecast and spacecraft terms).

**Location and aliases.** The TESS difference image is 0.7 ± 4.5″ east and 0.5 ± 4.1″ north of the target including reference-star scatter. The G 17.30 neighbour 4.94″ away retained 93–104% of normal flux on Gaia samples within 0.073 s of the target's series. A repeat twice as fast scores well because it shares every real dip, but no additional halfway dip appears (−0.28 electrons/s, −1.09 formal errors). Even and odd events have similar scales, 4.24 ± 0.36 and 4.32 ± 0.36. Two ordinary luminous stars cannot each remove 93% of the light on alternate conjunctions. The VSX period reached only 1.35 formal errors at its best of 120 phases.

**How strongly does the shape decide?** On the 41 AF points in the five visits, we integrated the overlap of two circular discs on a circular orbit with linear limb darkening, a free uneclipsed fraction and a four-degree-of-freedom Student likelihood. Equal radii cost 50.6 more in negative log likelihood than the best sampled fit. The penalty stays at least 14.4 when refitting the clock, raising the noise floor to 6%, using strong limb darkening and removing any one visit. But a radius ratio of 1.5 costs as little as 1.3 and ratios from 3 to 18 fit the full data similarly. The shadow is probably larger. Its size and the orbital inclination trade off too strongly to quote a ratio.

**Gaia uncertainty correction.** After freezing the forecast we repeated the comparison with [ESA’s DR4 additional flux errors](https://www.cosmos.esa.int/web/gaia/dr4-coefficients-for-photometric-error-renormalization). Run `python errors.py` after the [replay](REPRODUCE.md). Adding the G CCD terms in quadrature changes the fitted period by less than 0.00001 s. On a smaller grid of radius ratios 1, 1.5, 3, 6 and 18 the equal-radius penalty becomes 49.5, at least 14.3 under the skeptical visit omissions. The discrepant blue measurement still misses the six-to-one prediction by 6.28 error units after the BP correction. For negative fluxes we use the faintest tabulated error term. No separate Sky Mapper correction is supplied. The [sensitivity calculation](errors.py) retains the original sealed predictions. Correction tables by Saad Ahmed and Dafydd Wyn Evans for ESA/Gaia/DPAC/CU5, described in Evans et al., *Gaia Data Release 4, Photometric calibrations and catalogue*.

**Compare the clocks.** Fitting one positive eclipse scale to the four 200 s TESS sectors improves nominal χ² over a flat signal by **268.13** at the fixed Gaia prediction. The old VSX period gains only **1.82** at its best of 120 phases. Predicting twice as many eclipses gains 129.91 and predicting only alternate eclipses gains 130.86. The χ² values use pixel-extraction errors. Correlated noise, shared dips and the phase search preclude interpreting them as classification probabilities. The block errors above measure repeatability. An exactly coincident source with the same waveform would remain indistinguishable.

### What the two spectra tell us

[SDSS-V DR20](https://www.sdss.org/dr20/bhm/data/spectra/) contains two 900 s exposures from Las Campanas. The higher-quality one from 5 September 2024 suggested a pair of peaks near ±700 km/s. Before retrieving the 4 September spectrum, we fixed the line positions, width, separation and repeat criterion. All four measured lines cleared it. The score was 14.94 on the first spectrum examined and **9.38 on the held-out night**, against a threshold of 5. The score ranks patterns. It is not a detection significance in standard deviations.

| Transition | 5 September, fitted flux | 4 September, fitted flux |
|---|---:|---:|
| Helium 5876 | 98.6 ± 10.7 | 76.4 ± 16.3 |
| Helium 6678 | 64.0 ± 8.3 | 55.0 ± 11.8 |
| Helium 7065 | 49.1 ± 7.1 | 58.6 ± 11.2 |
| Helium 5016 | 65.1 ± 10.7 | 66.7 ± 16.0 |
| Helium 4471 | 13.3 ± 14.5 | −39.3 ± 18.3 |
| Helium 4922 | −0.9 ± 10.1 | −6.2 ± 15.1 |
| Hydrogen Hα | 4.8 ± 8.0 | 19.3 ± 12.5 |
| Hydrogen Hβ | 10.1 ± 10.6 | −17.5 ± 17.0 |

Fluxes are coefficients of the fixed two-peak profile in 10⁻¹⁷ erg s⁻¹ cm⁻². Errors here are statistical with a local noise floor. They include the fit of a sloping continuum. Absorption can lower these numbers. For a check that includes the dark centre, the net 5876 line has equivalent width 10.6 ± 1.8 and 7.4 ± 2.8 Å on the two nights, positive for emission. Varying the continuum gives **6.6–10.6 Å** across the nights. The 4471 and 4922 regions show absorption, especially on 4 September.

Requiring every contributing camera to be unflagged leaves insufficient coverage. Checking the original camera spectra separately with flagged pixels removed recovers all four lines, with scores 14.17 and 9.67. No other usable spectrum in those fields passed the same four-line test, **0/464 and 0/468**. The fields overlap. The [research record](JOURNAL.md#two-spectra-of-the-eclipsing-source) gives the sensitivity, false alarms, alternative shapes and the weak hydrogen constraint.

On the reserved night the two peaks plus central absorption improve χ² by 110.92 over zero line signal. A rotating ring with absorption gains 107.93 and a single broad peak with absorption gains 104.58. These are predictions transferred from the other night. The common helium signal is far more secure than the detailed geometry.

**What would settle it?** Take short spectra through a complete eclipse. If the approaching and receding gas disappear in sequence, that would tie the broad lines to a rotating disc in this binary. If the lines come from another source or track only a narrow atmospheric feature, the accretion interpretation weakens. Repeat eclipses in several colours to locate the source of the anomalous blue light.

## External Handoff

- The maintainer could share the timing and figure with the [AAVSO VSX](https://www.aavso.org/vsx/) editors for entry 2227214.
- For classification, the [mass-transferring ultracompact binary catalogue](https://zenodo.org/records/18842123) team could assess the evidence.
- A southern high-speed camera could resolve several complete eclipses at 2–5 s cadence in multiple colours.
- Short spectra through eclipse should track both helium wings and look for weak hydrogen.
- A possible venue after those tests is *MNRAS*. No submission or outreach has been made.
