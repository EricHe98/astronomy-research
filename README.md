# astronomy-research

## Research records

[Investigations](investigations/) document independently tested findings. [Leads](leads/) need a telescope to settle the main question. [Negative results](negative-results/) explain which tests failed or why a study stopped. The [sweep log](LOG.md) records what we searched and how many objects were tested.

As a historical exception, the pre-charter M13G report remains at the repository root in [FINDINGS.md](FINDINGS.md) to preserve its release links.

### Investigations

#### Featured discovery candidate · [J0952−3827](investigations/gaia-j0952/README.md)

Every **381.86 seconds**, a faint southern star loses about **40% of its light** for roughly 17 seconds. Gaia caught the dips one detector reading at a time. Gaia’s timing predicted dips in ten of 80 photographs taken years earlier at La Silla. All eight of the faintest photographs fell in those ten windows.

**Established.** The dips repeat, and their spacing shortened across 2010–2019. **Leading hypothesis.** Two white dwarfs may circle each other every 12.73 minutes, each passing in front once per orbit. If so, their shrinking orbit could tell us how gravitational waves and tides affect stars near merger. A 6.36-minute orbit with a more distant companion can still fit the timing.

[Read the evidence](investigations/gaia-j0952/README.md) · [Observing guide](investigations/gaia-j0952/README.md#appendix-e-observing-windows-and-competing-timing-predictions) · [Reproduce the analysis](investigations/gaia-j0952/REPRODUCE.md) · [Zenodo software release · DOI 10.5281/zenodo.25560838](https://doi.org/10.5281/zenodo.25560838)

**Southern observing windows · Cerro Tololo, UTC.** Each time is one predicted dip center from the 2010 + Gaia fit. The interval covers timing uncertainty under that model. The last column compares the specific 22-year triple model with these updated centers.

| Date | Predicted center | 95% interval | Triple vs joint fit |
|---|---:|---:|---:|
| 15 Jan 2027 | 05:01:58.9 | ±25 s | +125 s |
| 15 Feb 2027 | 04:01:50.6 | ±26 s | +60 s |
| 15 Mar 2027 | 01:58:09.6 | ±26 s | ≈0 s |

January offers the clearest timing test. At least an hour of exposures lasting 1–3 seconds each would cover neighboring dips and both predictions. Spectra taken across the cycle could distinguish one eclipse per orbit from two.

#### Archival measurement & confirmation notes

| Object | Earlier finding | What the archives add | Remaining uncertainty |
|---|---|---|---|
| [ASASSN-22gm](investigations/asassn-22gm/README.md) | ASAS-SN recorded an outburst. VSX lists eclipses. | TESS recovers the 41.47441-minute Gaia clock. Four helium lines recur in Sloan spectra. | The helium-rich accretion interpretation is probable. The blue eclipse anomaly and priority remain unresolved. |
| [J0831+0013](investigations/wd-velocity/README.md) | Jiang et al. proposed a 62.6-minute orbit from seven velocities. | **Probable** 85.68-minute orbit. A fit to DESI data predicts the motion in six Sloan spectra. | Nearby periods remain possible. The companion has yet to be identified. |
| [J0852+5142](investigations/binary-periods/README.md) | Adamane Pallathadka et al. proposed 46.52 hours. | Two 2014 nights show a 176 ± 28 km/s velocity fall consistent with the later Sloan orbit. | **Probable** period. A 49-hour rival remains sensitive to night errors. |
| [J2307−0002](investigations/j2307-calcium/README.md) | Swan et al. reported possible calcium emission in DESI. | Three spectra show recurring broad emission from 2010 to 2022. | A rotating gas ring and a split-line model fit almost equally well. |
| [WD 0816−310](investigations/magnetic-scars/README.md) | Gaia DR4 extracted the 8.90-day frequency. Bagnulo et al. found a metal scar. | The **established** light cycle repeats in both halves and fits the published iron and magnetic measurements. | **Probable** spin. Two similar regions could hide a longer turn. Priority unresolved. |
| [Southern fading white dwarfs](investigations/southern-debris/README.md) | Devine (2026) reported J2352−5459 as a southern episodic dipper. | SkyMapper, DECam, eROSITA, SPHEREx, and Gaia detectors characterize J2352−5459 as **Probable** debris, with J0954−4540 and J0646−7107 as provisionally novel southern leads. | No spectrum exists during a fade, and low-luminosity binaries or crowding could still explain the weaker two. |
| [KOI-54](investigations/koi54-tides/README.md) | Welsh et al. found two strong oscillations. Mutuo Research reported their changing phase. | **Established in the light curves.** When the waves oppose each other, 12–13% of peak amplitude remains in Kepler and 37–38% in later TESS fits. | Color response and an unresolved third wave complicate any claim of fading. Priority unresolved. |
| [SN 1987A](investigations/sn1987a-ring/README.md) | Larsson mapped fast debris. Kavanagh and colleagues measured early changes and predicted further brightening. | **Established** brightening through 2025 in fast gas projected against the southwest ring. A second iron line reproduces the extra light’s velocity profile. | Aperture placement affects the factors. Heating versus newly emitting material is unresolved. |
| [TW Hydrae’s planet-forming disk](investigations/twhya-shadows/README.md) | Lin et al. saw a bright southwest with Webb where a moving shadow was expected. | **Established** bright southwest in Hubble visible light 27 days later. Another mask also shows a stronger southwest relative to north in 2024 than in 2023. | **Probable** shared pattern. The bright side also matched 2016. Shadow speed and number are **inconclusive**. |
| [HH 211](investigations/hh211-shocks/README.md) | Ray et al. measured very different speeds for two bow shocks over 20 years. | **Probable** narrowing over 2.41 years. Two hydrogen bands show a change near the Sun–Neptune distance. An earlier 2024 endpoint gives the same sign. | Individual speeds disagree between bands. The glowing edges can change shape. Priority unresolved. |
| [HD 37776](investigations/stellar-spin/README.md) | The star had sped up after decades of slowing. | **Established** 2018–26 mean repeat period of 1.5387584 d. The 2026 dips were 0.2 min early against a steady clock with 1.3 min timing sensitivity. A departure from continued spin-up is **suggestive**. | The three visits cannot date a reversal or separate rotation from a shift of the entire pattern. |
| [SN 2014J in M82](investigations/sn2014j-echo/README.md) | Crotts detected the light echo. Yang et al. placed the dust 228 ± 7 pc in front of the star. | **Probable** continuation in March 2025, 127 light-years to the side of the explosion. The bright arc beats all 360 field comparisons. | The original October and two color tests failed. Restoring calibrated pixels recovers a weaker October arc. Motion within 2025 is **inconclusive**. |
| [51 Eridani](investigations/51-eri/README.md) | Could another planet explain the imaged giant's stretched orbit? | **Inconclusive** for a second planet. At 219 days the circular limit rises from 13 Jupiter masses in the known planet’s plane to 21 at arbitrary tilt. | **Established** 1.85-day rhythm in Gaia velocities and TESS light. Stellar oscillations could mimic a much closer companion. |
| [Two pulsating stars per binary](investigations/two-pulsators/README.md) | Murphy et al. measured two pulse delays in each pair. Gaia DR4 published their sky orbits. | **Probable** masses near 1.7 and 1.5 Suns for KIC 9598448. TESS recovered the predicted opposing pulse shifts years later. | KIC 4471379 failed that timing check. Neither pair has two resolved spectral line systems here. |
| [HAT-P-2](investigations/hat-p-2-tides/README.md) | Spitzer and Hubble teams reported two waves in step with a giant planet. | **Established** optical constraint. Six TESS sectors give 0.04 ± 0.08 times the predicted Hubble pattern. | Colors and observing dates differ. The cause of the infrared signal remains inconclusive. |
| [TOI-1338 b](investigations/toi-1338/README.md) | Wang & Liu forecast the crossings. Stockdale and Schwarz reported late ground contacts. | Four TESS centers in 2025 came 34–58 minutes late. Two independent ground sites favor the December timing. | **Probable** forecast offset. The competing planet masses remain unresolved. |
| [AU Mic](investigations/au-mic-arches/README.md) | Boccaletti et al. discovered moving arches in the dust disk. | **Probable** outward shift of the inner arch by about 5 au in 2017–22 (4.75–5.41 au across detector masks). Two VLT nights support the early track. | The 2023–24 infrared forecasts failed even with all 704 integrations from those two nights. Pattern motion alone cannot show that dust escaped. |
| [KELT-9 b](investigations/kelt9-chord/README.md) | Stellar spectra traced an outward path in 2014–19. | TESS crossings shortened by about three minutes. Both reserved July 2026 infrared transits favor the planet blocking faster-moving gas. | **Probable** outward shift. Four carbon lines carry much of the new evidence. The exact orbital tilt remains uncertain. |
| [WR 140](investigations/wr140-dust/README.md) | Webb showed clumps in expanding dust shells formed every 7.93 years. | Fine structure identified six of seven shells a year later. Different shells matched much less closely. | **Probable** differences on one flank of the arcs. The images cannot separate changes at birth from later evolution. |
| [M87’s jet](investigations/m87-jet/README.md) | Hubble found that D West had nearly stopped moving outward by 2008. | **Established** shift of the light. Hubble puts the peak 0.15–0.17″ farther out than in 2008. Webb resolves two peaks that blend at Hubble’s resolution. | A new stationary patch lighting up farther out fits Webb as well as one moving pattern. |
| [WR 21a](investigations/wr21a-tides/README.md) | Barbá et al. reported eclipses and eleven oscillation peaks. | A 28-hour wave predicted all four later TESS signs and has support from Gaia and ASAS-SN. The strongest published wave failed the test. | **Probable** 27 waves per orbit. A tidal origin is **suggestive**. |
| [WD 1054−226](investigations/wd1054/README.md) | Dust repeatedly dims a white dwarf roughly every 23 minutes. | **Established** timing mismatch. The 2026 minimum came 7.8 ± 0.9 minutes early. A revised clock that predicted it missed two ground campaigns by 9–10 minutes. | The shadow pattern probably changes. The motion of the underlying material remains uncertain. |
| [E0102](investigations/e0102/README.md) | Banovetz et al. used the fastest knots to estimate an upper age of 1,738 years. | **Probable** expansion of 124 automatically selected bright patches by about 3.3% per century. The search did not recover the published fast knots. | No clear lag on the previously slower side. Braking and changing illumination prevent dating the explosion. |
| [V5668 Sgr and V339 Del](investigations/nova-shells/README.md) | Hubble resolved two known nova shells. | **Probable** growth of the optical pattern. The age-scaled images beat a single fixed shell in both Gaia histories. | Changing illumination can mimic part of the growth. The Delphinus oxygen spectrum misses the predicted enlargement. |
| [Beta Pictoris](investigations/betapic-iron/README.md) | Neutral iron absorption fell after 2011. A rise in 2017 hinted at recovery. | **Established** weaker absorption on all seven HARPS nights in 2024–25. Even the strongest fell short of halfway back. | A recent upturn is suggestive. The spectra cannot distinguish less gas from more ionization. |
| [R Aquarii](investigations/raqr-carbon/README.md) | IUE documented variable ultraviolet emission around this giant and white dwarf. | **Established in Hubble’s aperture** — the UV continuum roughly doubled. The 1909 Å carbon feature nearly tripled and both near-UV features sharpened. | The original far-UV prediction failed. Changing illumination, obscuration and aperture losses remain possible. |
| [Crab Nebula dust](investigations/crab-globules/README.md) | Grenman et al. catalogued 92 dark knots moving outward. | Hubble tracks 87 shadows moving outward at a median 480 km/s on the sky. A shared flow predicts 34 earlier displacements about as well as individual velocities. | **Established** outward pattern. Coasting gives 49, or 43 with a common drift. Extra speed is **suggestive**. |
| [Gaia16aye](investigations/gaia16aye/README.md) | Gaia showed the signal in 2021. Could blended light alone mimic the apparent motion? | **Established** bending after fitting the changing blend in 112 Gaia visits, angular scale 3.16 ± 0.37 mas versus 3.04 ± 0.24 predicted. | Mass depends on the photometric orbit. Expect about 53 mas separation southwest in August 2027 after accounting for Earth's motion. |
| [GX 301−2](investigations/fast-orbit/README.md) | Does a neutron star speed up just before an X-ray flare? That pattern helped motivate a backwards-spin model. | **Probable** orbital contribution. A clock built from earlier Swift flares and INTEGRAL timing predicts the later Fermi pattern. Removing that motion largely erases the apparent spin-up. | **Inconclusive** spin direction and exact orbital decay. A changing stream of gas could affect both measurements. |

### Leads awaiting telescope follow-up

| Object | What we can see | What would settle it |
|---|---|---|
| [J0657−0504 · MGAB-V1222](leads/j0657-reflection/README.md) | Hydrogen emission moves from red to blue near maximum light. Both clear nights sampled the same half of a possible 6.24-hour orbit. | Spectra on both flanks of two consecutive brightness maxima, 187 minutes apart, could show whether the velocity repeats or reverses. At the peaks the velocity approaches zero relative to the system. |
| [J0413+0721](leads/j0413-debris/README.md) | The infrared excess is established. The proposed gas ring rests on calcium emission from one night. | Repeat the red calcium triplet and blue Ca K absorption together. Sharper infrared images could separate a neighbour. |
| [Asteroid 331P/Gibbs](leads/gibbs-fragments/README.md) | Two **probable** knots about 1,570 km apart trail the asteroid in May 2024. Neither passes the full identification test for B and C. | The asteroid’s own gravity improves the position match but leaves the split date open. The histories differ by 0.54″ in January 2027. A second return would test small forces or misidentification. |

### Negative results and retired studies

A failed test can leave a narrower finding intact. Each archived report explains what stopped the study and what evidence could reopen it.

| Timing result | What survived | Why it stopped |
|---|---|---|
| [ZTF J2228+4949](negative-results/ztf-j2228/README.md) | Gaia favors a changing 28.56-minute light cycle. | Pan-STARRS missed the threshold for smooth change. A moving pattern in the gas can imitate a changing orbit. |

| Survey | What was tested | Why it stopped |
|---|---|---|
| [Dust around fading stars](negative-results/planetary-collision/README.md) | 5,243 Gaia light curves and 960 sustained-dip stars with infrared comparisons | TYC 5360-1167-1 repeatedly faded. Its infrared rise lies near the star, but the weakest measurement depends on image processing. An older disc could explain it. No new collision established. |
| [Dust around 52 white dwarfs](negative-results/spherex-wd-disks/README.md) | Do the five disks that reddened as they brightened show more cool dust? | **Inconclusive.** A single temperature can mimic a mixture over 2–5 µm. The DR1 + QR3 exposure atlas survives for all 52 disks. |
| [White dwarfs as gravitational lenses](negative-results/self-lensing-sb1/README.md) | 12,486 Gaia binaries with at least two TESS opportunities | All 200 repeats failed physical checks. Most plausible white dwarf pulses are too faint for this search. |
| [DESI tidal disruptions](negative-results/desi-tde/README.md) | 49,794 screened DESI DR1 spectra, with ZTF imaging for 1,049 leads | Nine manually examined leads and 21 automated no-strong-flare checks established no defensible new TDE, leaving only the known 2022emf, whose rank is retrospective. Ninety-four leads remain untested, so this isn't a null for DR1. |
| [Companions of dying stars with dusty discs](negative-results/post-agb-dr4/README.md) | 69 Galactic post-AGB candidates, Gaia DR4 motion and SPHEREx imaging | Inconclusive after matching. All six disc stars with Gaia main-table orbits had published periods. The conservative infrared veto excluded all 18 disc stars. |
| [Fomalhaut cs2](negative-results/fomalhaut-cloud/README.md) | Did the second dust cloud move north? | **Inconclusive.** Both fixed tests failed. Hubble missed most artificial clouds. The Webb spot weakened with separate glare references, and two other datasets did not confirm it. |

#### Earlier archival studies (pre-charter)

| Object | What the evidence supports | What remains open |
| --- | --- | --- |
| [M13G](FINDINGS.md) | **Probable** repeat of the infrared brightening from a pulsar companion | The time of peak brightness depends on how we model the cycle. |
| [OGLE-LMC-ECL-31706](negative-results/lmc/README.md) | **Probable** origin of both eclipses at the northeastern source | Nearby stars make the eclipse depths uncertain. |
| [The same binary’s orbit](negative-results/lmc/spacing/README.md) | **Suggestive** change in the interval between eclipses | Patterns on the stars’ surfaces can also shift the apparent eclipse times. |
| [Kepler-132](negative-results/kepler/README.md) | **Suggestive** evidence that planets b and d orbit the western star and c orbits the eastern star | The host of planet e remains unknown. |
| [Fourteen eclipsing binaries](negative-results/kepler-eclipses/REPORT.md) | **Probable** tendency for the two eclipses to look more alike in infrared light | The [simultaneous colour test](negative-results/kepler-eclipses/GAIA.md) was inconclusive. [Study summary](negative-results/kepler-eclipses/README.md) |

<details>
<summary>M13G release record, measurements and offline checks</summary>

### M13G release record · Probable recurrence of the companion’s infrared signal

**Probable recurrence.** In the star cluster M13, a small companion circles a pulsar every 2 hours and 54 minutes. A patch of infrared light near the predicted position brightens once during each trip around. Roman saw the same rhythm again 33 days later on a different detector.

[Maintainer’s brief and specialist report](FINDINGS.md) · [Reproduction guide](REPRODUCE.md) · [Code](scripts/) · [Data credits](CREDITS.md)

![Roman light curves and maps on common scales, comparing one peak with two equal peaks and a flexible waveform](evidence/m13_full_comparison.png)

#### Prior work and new measurements

| Question | Earlier result | Current result |
|---|---|---|
| How bright is the October variation? | [Stefano Ivan Stinga](https://doi.org/10.5281/zenodo.25110624) found 0.059 ± 0.005 µJy in an aperture, 0.08–0.09 µJy estimated total | Roughly 0.062 µJy with a ±0.017 sensitivity allowance on our stellar-profile scale |
| Does it repeat in November? | Eight long stacks were inconclusive | About 0.059 µJy with a ±0.018 allowance in 721 short exposures |
| Does the October sample matter? | Pilot used 90 of 722 WFI02 exposures | 719 pass quality checks. The 629 outside the pilot give essentially the same rhythm |

#### Physical parameters

| Quantity | Value |
|---|---|
| [Radio orbital period](https://arxiv.org/abs/2508.05998) | 2.89257 hours |
| Minimum companion mass | About 9 Jupiter masses for a 1.35-solar-mass pulsar |
| Approximate orbital separation | 790,000 km under those assumptions |

#### Methods

We registered stars in individual 66-second exposures and fitted the changing light at the radio position. We compared one and two brightness peaks per orbit, removed whole observing blocks in turn and included systematic sensitivity in the [error budget](FINDINGS.md#error-budget-and-strongest-objection).

The full October fit replaces the pilot as the best-sampled estimate. The original pilot remains available to reproduce the November prediction. Crowding is the main threat to identification. The waveform is the main threat to timing precision. Adding a second wave changes the inferred shift from about three minutes earlier to seven minutes later. **A physical timing shift remains unresolved.**

#### Check the numbers offline

With the [pinned packages](requirements.lock) installed, run

```sh
python scripts/reproduce_m13g.py
python scripts/m13_october.py
python scripts/m13_error_budget.py
```

The first command needs only standard Python and verifies the original pilot and independent November test. The others recheck the full October fit and regenerate the comparison figure. The [archive instructions](REPRODUCE.md) cover a fresh pixel-level run.

**Research record · 18 December 2026.** [Original 90-exposure pilot](https://github.com/EricHe98/astronomy-research/tree/4be4aeb161f66f5d2780a06f6008a0c12d808938) · [Full October reanalysis](https://github.com/EricHe98/astronomy-research/pull/1). OpenAI Codex performed this reanalysis under human direction. Stinga first reported the October signal. No independent group has validated this reanalysis.

</details>

## How we test a lead

We search public telescope archives for physical objects and events. The maintainer chooses the next question. We test the search on known objects, inject simulated signals and measure false alarms before scanning the sample. For strong leads we test a prediction with another telescope, another epoch or a different physical measurement. The maintainer decides whether to contact specialists.

[Research charter](AGENTS.md) · [White dwarf search plan](WHITE_DWARFS.md) · [Research log](LOG.md) · [Historical journal](RESEARCH_PLAN.md)
