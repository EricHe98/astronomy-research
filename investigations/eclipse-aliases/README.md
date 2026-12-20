# Probable nightly sampling error behind a 505-day eclipse timetable

**Maintainer’s brief · 19 December 2026**

[Specialist report](REPORT.md) · [All 13 conflicts](physical.csv) · [How to reproduce it](REPRODUCE.md) · [What could be wrong](ADVERSARIAL.md)

A star in the direction of the Small Magellanic Cloud appears to dim about once a day. One catalogue lists an orbit lasting **505 days**. The other lists **about two days**. The short timetable does a much better job of predicting when the star looks faint. Whether two stars actually orbit each other every two days remains **inconclusive**.

## How can two answers differ by so much?

Imagine watching a clock once a day. If its hand makes one complete turn plus a tiny extra step between visits, you see only the tiny step. You could mistake it for a very slow clock. A telescope on Earth has this problem when every visit comes at about the same time of night.

The likely gap between dips is about **23 hours 50 minutes**. A patch of sky returns to the same place in about **23 hours 56 minutes**. Those few minutes of drift each night can make the pattern seem to take about **252 days** to repeat. With two similar dips per orbit, the two proposed orbits become about two and 505 days. At the same total mass that is a **fortyfold difference in orbital size**.

![The orange Gaia points and blue OGLE squares dim together on the short cycle. On the long cycle Gaia’s faint points are scattered across the diagram.](two-clocks.png)

Read down for fainter light. Each panel puts years of measurements on one repeating clock face. At left, the orange points from space dip with the blue squares from Chile. At right, the Chilean data still show a dip, but the space measurements no longer line up with it. The grey circles are observations removed in a stricter quality check. The short cycle still wins without them.

## Why take it seriously?

We left out a year at a time and asked how closely the remaining years could predict its measurements. Comparing the published periods directly, the short one won **11 of 13** observing years in Chile and **five of six** in space. We also let each clock run at half or twice its stated rate to allow for similar-looking eclipses. Across all years the short family still won every time we removed a season and repeated the entire analysis.

This example came from a test on **22,232** star pairs set aside from the first search. Six period conflicts had the frequency spacing expected from the nightly gap. Two hundred nearby comparison windows averaged half a match and none had more than three. That makes the spacing a useful reason to check an entry. It does not tell us which catalogue is right in every case.

## What could change the answer?

1. **Crowding is the main risk.** A nearby star could be changing brightness. A single TESS pixel can contain several stars in these fields. Even the better resolved third camera flagged all 109 measurements of this target for neighbouring light and deblending. Its test was inconclusive.
2. **The two catalogues used these observations to pick their periods.** Predicting missing years helps test consistency. It cannot provide a fresh discovery sample. A smaller set of observations in another colour did not distinguish the clocks.
3. **A dip is easier to count than an orbit.** Two identical eclipses, pulsation, or two blended signals can fool a period search. OGLE already flagged this star's classification as uncertain.

![Maps of a field that passed the TESS feasibility check and two that failed, including the 505-day example.](fields.png)

Two brighter stars outside the reserved group were easier to separate. A telescope in Australia and a camera in space both favour the faster brightness cycles. [The daylight comparison](daylight.png) shows why. The original joint test of those two stars remains inconclusive because too few reference stars passed.

An expert could use the [comparison list](REPORT.md#the-thirteen-conflicts) to flag eclipse forecasts for reinspection before booking telescope time. The best next observation would resolve the stars and watch the predicted dips from a different longitude, including the hours when Chile is in daylight. Spectra tracking the stars’ motion could settle the orbit.

OGLE and Gaia found and catalogued these signals. Our contribution is the comparison, the prediction tests and their limits. This is a complementary archive study in the Roman research programme. None of the six reserved cases uses Roman photometry. OpenAI Codex carried out the work under human direction. It has had no external review.
