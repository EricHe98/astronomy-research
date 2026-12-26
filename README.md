# astronomy-research

## Research records

### Featured discovery candidate · [J0952−3827](investigations/gaia-j0952/README.md)

Every **381.86 seconds**, a faint southern star loses about **40% of its light** for roughly 17 seconds. Gaia caught the dips one detector reading at a time. Gaia’s timing predicted dips in ten of 80 photographs taken years earlier at La Silla. All eight of the faintest photographs fell in those ten windows.

**Established.** The dips repeat, and their spacing shortened across 2010–2019. **Leading hypothesis.** Two white dwarfs may circle each other every 12.73 minutes, each passing in front once per orbit. If so, their shrinking orbit could tell us how gravitational waves and tides affect stars near merger. A 6.36-minute orbit with a more distant companion can still fit the timing.

[Read the evidence](investigations/gaia-j0952/README.md) · [Observing guide](investigations/gaia-j0952/README.md#a-test-with-a-fast-camera) · [Reproduce the analysis](investigations/gaia-j0952/REPRODUCE.md) · [Zenodo software release · DOI 10.5281/zenodo.25560838](https://doi.org/10.5281/zenodo.25560838)

**Southern observing windows · Cerro Tololo, UTC.** Each time is one predicted dip center from the 2010 + Gaia fit. The interval covers timing uncertainty under that model. The last column compares the specific 22-year triple model with these updated centers.

| Date | Predicted center | 95% interval | Triple vs joint fit |
|---|---:|---:|---:|
| 15 Jan 2027 | 05:01:58.9 | ±25 s | +125 s |
| 15 Feb 2027 | 04:01:50.6 | ±26 s | +60 s |
| 15 Mar 2027 | 01:58:09.6 | ±26 s | ≈0 s |

January offers the clearest timing test. At least an hour of exposures lasting 1–3 seconds each would cover neighboring dips and both predictions. Spectra taken across the cycle could distinguish one eclipse per orbit from two.

### Archival measurement & confirmation notes

These notes credit the original discovery and identify what a new measurement adds. Reports appear here once merged.

<!-- Add one row per merged note, with a relative link to its report.
| Object | Earlier finding | New measurement | Remaining uncertainty |
|---|---|---|---|
-->

## How we test a lead

We search public telescope archives for physical objects and events. The maintainer chooses the next question. We test the search on known objects, inject simulated signals and measure false alarms before scanning the sample. For strong leads we test a prediction with another telescope, another epoch or a different physical measurement. The maintainer decides whether to contact specialists.

[Research charter](AGENTS.md) · [White dwarf search plan](WHITE_DWARFS.md) · [Research log](LOG.md) · [Historical journal](RESEARCH_PLAN.md)

## Earlier archival studies (pre-charter)

| Object | What the evidence supports | What remains open |
| --- | --- | --- |
| [M13G](FINDINGS.md) | **Probable** repeat of the infrared brightening from a pulsar companion | The time of peak brightness depends on how we model the cycle. |
| [OGLE-LMC-ECL-31706](investigations/lmc/README.md) | **Probable** origin of both eclipses at the northeastern source | Nearby stars make the eclipse depths uncertain. |
| [The same binary’s orbit](investigations/lmc/spacing/README.md) | **Suggestive** change in the interval between eclipses | Patterns on the stars’ surfaces can also shift the apparent eclipse times. |
| [Kepler-132](investigations/kepler/README.md) | **Suggestive** evidence that planets b and d orbit the western star and c orbits the eastern star | The host of planet e remains unknown. |
| [Fourteen eclipsing binaries](investigations/kepler-eclipses/REPORT.md) | **Probable** tendency for the two eclipses to look more alike in infrared light | The [simultaneous colour test](investigations/kepler-eclipses/GAIA.md) was inconclusive. |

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
