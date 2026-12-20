# astronomy-research

We search public telescope archives for physical objects and events. Can a star’s wobble reveal an unseen companion? Can a faint moving dot be traced back through years of images? Each search starts with a question and a way to tell competing explanations apart.

**Research is paused.** The maintainer chooses one of three proposals before any science data are downloaded or images opened. The previous queue is retired.

[Research charter](AGENTS.md) · [White dwarf search plan](WHITE_DWARFS.md) · [Research log](LOG.md) · [Historical journal](RESEARCH_PLAN.md)

## How we test a lead

First we hide the identities of known objects and check whether the search can find them. We add simulated signals and measure how often the search raises false alarms. Only then do we scan the full sample. For the strongest leads, we test a prediction with another telescope, another epoch or a different physical measurement. The maintainer decides whether to contact specialists.

## Research records

| Object | What the evidence supports | What remains open |
| --- | --- | --- |
| [M13G](FINDINGS.md) | **Probable** repeat of the infrared brightening from a pulsar companion | The time of peak brightness depends on how we model the cycle. |
| [OGLE-LMC-ECL-31706](investigations/lmc/README.md) | **Probable** origin of both eclipses at the northeastern source | Nearby stars make the eclipse depths uncertain. |
| [The same binary’s orbit](investigations/lmc/spacing/README.md) | **Suggestive** change in the interval between eclipses | Patterns on the stars’ surfaces can also shift the apparent eclipse times. |
| [Kepler-132](investigations/kepler/README.md) | **Suggestive** evidence that planets b and d orbit the western star and c orbits the eastern star | The host of planet e remains unknown. |
| [Fourteen eclipsing binaries](investigations/kepler-eclipses/REPORT.md) | **Probable** tendency for the two eclipses to look more alike in infrared light | The [simultaneous colour test](investigations/kepler-eclipses/GAIA.md) was inconclusive. |

## M13G release record · Probable recurrence of the companion’s infrared signal

**Probable recurrence.** In the star cluster M13, a small companion circles a pulsar every 2 hours and 54 minutes. A patch of infrared light near the predicted position brightens once during each trip around. Roman saw the same rhythm again 33 days later on a different detector.

[Maintainer’s brief and specialist report](FINDINGS.md) · [Reproduction guide](REPRODUCE.md) · [Code](scripts/) · [Data credits](CREDITS.md)

![Roman light curves and maps on common scales, comparing one peak with two equal peaks and a flexible waveform](evidence/m13_full_comparison.png)

### Prior work and new measurements

| Question | Earlier result | Current result |
|---|---|---|
| How bright is the October variation? | [Stefano Ivan Stinga](https://doi.org/10.5281/zenodo.25110624) found 0.059 ± 0.005 µJy in an aperture, 0.08–0.09 µJy estimated total | Roughly 0.062 µJy with a ±0.017 sensitivity allowance on our stellar-profile scale |
| Does it repeat in November? | Eight long stacks were inconclusive | About 0.059 µJy with a ±0.018 allowance in 721 short exposures |
| Does the October sample matter? | Pilot used 90 of 722 WFI02 exposures | 719 pass quality checks. The 629 outside the pilot give essentially the same rhythm |

### Physical parameters

| Quantity | Value |
|---|---|
| [Radio orbital period](https://arxiv.org/abs/2508.05998) | 2.89257 hours |
| Minimum companion mass | About 9 Jupiter masses for a 1.35-solar-mass pulsar |
| Approximate orbital separation | 790,000 km under those assumptions |

### Methods

We registered stars in individual 66-second exposures and fitted the changing light at the radio position. We compared one and two brightness peaks per orbit, removed whole observing blocks in turn and included systematic sensitivity in the [error budget](FINDINGS.md#error-budget-and-strongest-objection).

The full October fit replaces the pilot as the best-sampled estimate. The original pilot remains available to reproduce the November prediction. Crowding is the main threat to identification. The waveform is the main threat to timing precision. Adding a second wave changes the inferred shift from about three minutes earlier to seven minutes later. **A physical timing shift remains unresolved.**

### Check the numbers offline

With the [pinned packages](requirements.lock) installed, run

```sh
python scripts/reproduce_m13g.py
python scripts/m13_october.py
python scripts/m13_error_budget.py
```

The first command needs only standard Python and verifies the original pilot and independent November test. The others recheck the full October fit and regenerate the comparison figure. The [archive instructions](REPRODUCE.md) cover a fresh pixel-level run.

**Research record · 18 December 2026.** [Original 90-exposure pilot](https://github.com/EricHe98/astronomy-research/tree/4be4aeb161f66f5d2780a06f6008a0c12d808938) · [Full October reanalysis](https://github.com/EricHe98/astronomy-research/pull/1). OpenAI Codex performed this reanalysis under human direction. Stinga first reported the October signal. No independent group has validated this reanalysis.
