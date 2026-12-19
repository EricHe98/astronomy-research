# Probable · A newer timetable makes a four-hour eclipse watch more productive

**Maintainer’s brief · 19 December 2026**

[Specialist report](REPORT.md) · [Reproduce the result](REPRODUCE.md) · [All paired systems](paired_watches.csv) · [What could be wrong?](ADVERSARIAL.md) · [Decision log](JOURNAL.md)

If you have four hours to watch two stars pass in front of each other, an error of a few seconds in the length of their orbit can cost you the eclipse. We found a **probable** advantage for an updated timetable in one crowded field of a neighbouring galaxy. Across the ways we measured the light on the longer night, the newer timetable caught a dip in **40–56%** of its primary watches. The older one caught **9–10%**. Those ranges describe analysis choices. They cannot predict the odds on a new night.

The stars are in the direction of the Large Magellanic Cloud, about 162,000 light-years away. A ground survey called OGLE published when these pairs eclipse and how often they repeat. We asked what observers using two editions of that list would have seen in the same images from NASA’s Nancy Grace Roman Space Telescope. The telescope had already taken the images. Nobody scheduled the observations for this test.

![A deep eclipse illustrates how one four-hour window catches the dip and a second window lands on the recovery. The updated schedule has more detections on both dates.](four_hours.png)

**Read the picture from left to right.** In the top panel, each point measures the light from a pair of stars that Roman sees as one source. The two published orbital periods differ by 3.2 seconds. After thousands of orbits and an updated reference date, the earlier catalogue places the middle of its watch 3 hours and 21 minutes later. By then the stars are moving apart on the sky. This striking example is the deepest optical eclipse in the sample. The lower panel includes all the misses.

## What changed

On 29–30 November, 478 pairs had both timetables and met the same selection rules. A watch counted whenever all four hours fit in the observations. We looked for a middle that was clearly fainter than **both** ends. We counted missing or unusable light measurements as unsuccessful watches.

| Four hours around the predicted main eclipse | Earlier OGLE list | Updated OGLE list |
|---|---:|---:|
| All watches that fit on 29–30 November | 7 of 79 | 37 of 80 |
| Only the 54 pairs both lists could schedule that night | 7 of 54 | 25 of 54 |
| The shorter observation on 17 November | 2 of 19 | 4 of 12 |

The middle row matters. It rules out the simplest explanation that the new list just picked easier stars. Even if we let either star pass in front, the longer night still gives 17 successes in 162 older watches and 50 in 144 updated ones. A watch is one star and one interval. Roman can watch many stars at once.

For an observer deciding which predictions to use, **refresh the timetable first**. A different idea, ranking pairs by the exact shape of past eclipses, gave only two more catches than choosing the deepest eclipses at the same budget of 53 stars. The apparent benefit could vanish in a repeat.

## Why we stopped at probable

1. **A convincing dip can be a measurement problem.** In one supposedly quiet watch the measured light jumped between two levels. The apparent drop shrank from 5.3% to 1.0% when we changed how the middle was calculated. We kept that failure in the comparison. Requiring agreement between both calculations and a margin over the star’s own scatter still gave 32 catches against seven on the longer night. [See that problem star](quarter.png).
2. **Two dates cover one field.** The shorter run used different photons and supports the same direction. It has so few watches that its main-eclipse result alone is compatible with no gain. Both dates share a camera, filter and processing.
3. **A missed dip has several meanings.** A broad eclipse can leave the star faint for all four hours. In crowded images the nearest spot can be the wrong star. Even perfect timing cannot fix either problem. A catch here means a specific change in brightness. It tells us little about the size of either sun.

A specialist would reasonably ask for an untouched second field, with both schedules fixed in advance and the light of close neighbours separated by a different measurement method. That is the next test that could settle how well the advantage travels.

The OGLE teams identified and timed the binaries. [Cao and collaborators](https://skydex.org/roman-lmc-short-period-variable-candidates) independently searched the Roman observations for dips. Their unreviewed list led to the first test here. The contribution of this analysis is the comparison of observing plans, including the many watches without a reported event. The [full report](REPORT.md) explains why a list built from a whole night gives different answers from four hours of light.
