# Probable warning for short eclipse predictions when Gaia changes the period

**The ranking experiment was inconclusive.** A simpler catalogue comparison gave observers a useful warning in a particular set of stars.

Imagine a pair of stars that dim as one passes in front of the other. You have one night at a telescope. An older catalogue says they go around each other every **14 hours**. The newer catalogue says **seven days**. Which one should you plan around?

For the pair below, **neither**. A telescope in Chile saw the two eclipses repeat every **5.45 days**. The first two panels show the same 463 measurements as the last. Only the last puts the faint points together in two clear dips.

![Counts of disputed predictions and three ways of arranging the same observations of OGLE-LMC-ECL-04155](warning.png)

## How often did this happen?

We started with known eclipsing stars in two patches of the southern sky. Gaia, a European space mission, had put their orbits under 17 hours. For **2,223** of them, ground observers at the Optical Gravitational Lensing Experiment (OGLE) reported consistent periods in two editions of their catalogue.

| What happened when we looked up the newer Gaia prediction? | Stars | Older prediction disputed by OGLE |
|---|---:|---:|
| The two predictions disagreed | 701 | **697** |
| The two predictions were compatible | 1,025 | **3** |
| No reliable comparison was possible | 497 | **345** |

Even when Gaia changed its answer, the replacement still disagreed with OGLE **168 times out of 701**. That includes 165 cases where both Gaia periods disagreed. An observer with an old list should check the period against other observations before committing a night. A missing update also deserves attention.

We gave each prediction some leeway. Timing two similar eclipses as though they were the same one can make an orbit look half as long. We allowed a 1% difference, including half or double the ground period. A compatible period alone cannot tell you what time the next eclipse will start.

![Illustration of the two eclipses that can occur during one complete orbit](orbit.png)

## Why believe it?

The strongest check uses light recorded **before Gaia flew**. In each observing year we hid the measurements and used the other years to predict when the star would be faint. We could do this with separate older and newer ground observations in 501 of the 701 cases. In the best-sampled colour, the ground period beat both the old Gaia period and a prediction of constant brightness for **495**. Gaia won once. Five were undecided. A more sparsely measured colour gave weaker support, with 351 wins in 484 tests.

The difference matters beyond scheduling. Among those 701 pairs the ground period was typically about eight times as long as the old prediction. At a fixed total mass, that changes the inferred size of an orbit by a factor of about **four**. The stars did not suddenly move apart. The inferred orbit changes when the period changes.

## What would an expert challenge?

1. **We picked stars that looked fast in the first place.** A slow pair whose period was measured correctly could never enter. This stacks the sample with slow pairs that fooled the old search. The result tells you how to check this kind of list. It says nothing about the error rate of Gaia as a whole.
2. **The ground catalogue can be wrong too.** Ground observers work mostly at night, which can disguise the true cycle. Even two OGLE editions share observations. The earlier data help, though a more precise ground period can also win when the two answers are very close.
3. **We also tried to build a better way to rank targets.** It caught many disputed periods, but three simulated observing histories left no stars to compare. That failed a rule written into our code. The ranking test stays **inconclusive**. Simply looking up the newer period worked about as well within the uncertainty.

The decisive follow-up would use an independently chosen sky region and observations at a different cadence. Measurements of the stars’ motion towards and away from us would help settle whether two similar dips belong to one orbit.

**Credit.** The OGLE teams led by Graczyk, Pawlak and Głowacki and the Gaia teams catalogued the systems and their periods. This project tested how to use those catalogues together. It grew out of a [Roman-field investigation](https://github.com/EricHe98/roman-m13g/pull/15) and uses different stars. This analysis has had no external review.

[Specialist report](REPORT.md) · [Look up a star or reproduce the analysis](REPRODUCE.md) · [Every outcome](verdicts.csv) · [Cases that went against the rule](exceptions.csv) · [Adversarial review](ADVERSARIAL.md) · [Dated decisions](JOURNAL.md)
