# Probable processing effect in Gaia’s predictions of rapid eclipses

**If a telescope saw a star dim, should the dip still be there when astronomers process the same observations again?** In one crowded patch of the Large Magellanic Cloud, the answer depended on which stars we checked.

For hundreds of stars with possible eclipses every few hours, the typical star kept **about two fifths to one half** of the predicted pattern. For known eclipsing binaries the typical star kept almost all of it. Anyone planning a night’s observing around one of these predictions should check the light measurements first.

[Specialist report](REPORT.md) · [How to reproduce it](REPRODUCE.md) · [Strongest objections](ADVERSARIAL.md) · [Research log](JOURNAL.md)

## How we know

The Gaia team published a curve for each candidate showing when it should be bright and faint. We found the *same passes of the spacecraft* in two releases. For each star we asked how strongly each set of measurements followed that curve. A star can change over the years, but it can't change between two reductions of the same visit.

![Gaia’s old and reprocessed measurements compared on the same visits, showing both samples and known eclipsing binaries](retention.png)

The line of equal strength is the prediction if nothing changes. In the first sample, **164 of 169** measurable candidates had a weaker pattern. We then wrote down how big a change would count as a repeat and checked a different set of stars outside both Roman visits. **203 of 208** did too. Even a tiny decrease counts in those totals. The size of the typical change, and the contrast with 67 and 77 known systems, make the result useful.

![Roman infrared pictures beside repeated Gaia measurements for a typical candidate, one that got stronger and a known binary](same_visits.png)

Follow the first row across. The dark curve stays fixed while the points move. The second row shows an exception. The third shows a known binary whose changes survive.

## What an expert would question

1. **Gaia picked the candidates using the original observations.** A lucky pattern in noisy measurements can win a place in a catalogue and then fade on a second pass. The new sample repeats this selection. We can show that the prediction is fragile. We cannot count false binaries or decide which release is closer to the sky.
2. **The comparison stars are easier.** They tend to be brighter and have longer orbits. [OGLE](https://arxiv.org/abs/2503.15596) also used Gaia’s list to decide which stars to inspect. Just 22 could be paired with similar candidates on four important properties. In 21 of those pairs the candidate weakened more.
3. **Even a real eclipse can hide.** [Cao and collaborators](https://skydex.org/roman-lmc-short-period-variable-candidates) had already noticed many apparently steady Roman sources. Our original test with fresh Gaia visits and Roman was **inconclusive**. Only 14 of 51 stars could be judged in both. Five of 21 known binaries also looked unusually quiet in the long infrared visit. [See the limiting case](widths.png). Roman images give **suggestive** evidence that light from neighbours matters for some stars.

A specialist could settle much more with sharp optical images over several orbits, taken without using the old predictions to choose the observation times. Include equally faint, crowded stars with independently known eclipses. Until then, use the [star-by-star checks](processing.csv) and [repeat sample](outer_result.csv) to plan observations. Keep the stars on the candidate list.
