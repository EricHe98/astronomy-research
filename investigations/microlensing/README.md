# Which star brightened in MOA-2011-BLG-274?

**18 December 2026 · Inconclusive source identification**

Roman and Hubble both see three stars close to the reported position of this 2011 microlensing event. One of them, labeled A below, has roughly the expected brightness and color. We cannot securely identify it as the star that brightened. That uncertainty prevents a reliable search for a star bound to the object that caused the magnification.

![Four registered cutouts of the same field showing three persistent peaks. A bright April feature marked with an arrow does not repeat in May.](evidence/moa274_field.png)

North is up and east is left. The cross is the published event location. The circles mark peaks that recur in the Roman data and have counterparts in independent Hubble imaging. A bright star just north of the cross saturates part of the Roman detector. The gray region shows where the combined image has no usable data.

## Why the identity matters

A brief brightening in June 2011 may have been caused by an object with roughly the mass of a giant planet. [Choi et al.](https://arxiv.org/abs/1111.4032) measured an unusually small angular scale for the event. [Freeman et al.](https://arxiv.org/abs/1412.1546) proposed a nearby planetary-mass lens based on a tentative parallax measurement. They considered whether the planet might orbit a star far enough away that the star left little trace on the light curve.

Fifteen years later, the reported relative motion corresponds to about 0.17 arcsecond as a rough scale. To look for a possible host, we first need to know where to center the search. The background star and any foreground host play different roles. Identifying the wrong background star could put the entire search area in the wrong place. None of the stars below has been identified as the lens or its host.

## What held up across instruments

We compared five predicted locations with 35 guided Roman F146 images. The initial calibration failed because too few bright reference stars had usable, unsaturated cores. We then used the centers of the saturated regions on other stars to locate the field. This second analysis is exploratory. It leaves the failed test in the record.

| Peak | East and north from the reported location | Guided Roman matches | Distance to the nearest Hubble peak |
| --- | --- | ---: | ---: |
| A | +0.345″, −0.527″ | 35 of 35 | 10.9 milliarcseconds |
| B | −0.902″, −0.111″ | 35 of 35 | 5.5 milliarcseconds |
| C | −0.665″, +0.455″ | 28 of 35 | 10.6 milliarcseconds |

The two other forecasts matched only seven and four Roman frames. The three agreements above are smaller than the typical position errors of individual Roman field references. They support the presence of repeatable peaks. They cannot measure such small proper motions reliably.

## Why A remains tentative

The original alert and a later reduction of the same survey agree closely in sky position. The [MOA-II survey tables](https://doi.org/10.3847/1538-3881/ace689) identify the event as MOA-9y-2415. Their simple fit puts the background star about 4.5 magnitudes below the catalog object. The catalog position of a bright blend can be a poor guide to the location of a much fainter star.

For a check on positional accuracy, we matched other events on the same MOA detector to contemporaneous OGLE alerts. After removing events with multiple matches, 37 pairs had a robust scatter of 0.27″ east and 0.28″ north. The seven unambiguous pairs in the same smaller subfield suggest a shift of +0.25″ east and −0.15″ north. These are two ground-based reference systems with different blends. Neither comparison supplies the missing event-specific position.

The independent optical test compared the stars with a group of bright giants called the red clump. A fell inside the expected color and brightness windows for both apertures and all three field radii. So did another star 1.18″ from the original position, outside the one-arcsecond Roman search. B passed three of the six comparisons. More importantly, the bright reference stars showed signs of saturation. Their central pixels stopped getting much brighter while their surrounding light continued to increase. We therefore rejected this calibration for a unique identification.

The arrow in the last two panels marks a separate feature. It was bright in a single April F606W exposure. Nothing comparably bright appeared at that position in May, when A and B both repeated. Its shape and lack of a second detection are consistent with a detector hit. A transient cannot be ruled out. C changed by 0.46 magnitude, but 31 of 1,036 comparison stars with similar brightness and background showed changes at least that large. Neither feature warrants a new astronomical classification.

**What would change the result?** An image taken during the 2011 brightening, registered against the surrounding stars after subtracting their ordinary light, could locate the actual source. A reliable source assignment would justify the planned injection tests for wide companions. No sensitivity limit, host exclusion or claim of a free-floating planet follows from these images alone.

[Decisions and prior work](JOURNAL.md) · [Full reproduction](REPRODUCE.md) · [Measured positions](evidence/optical_checks.json) · [Image selection](evidence/guided_result.json)

This investigation used public NASA Roman program 1054 and HST GO-17776 data from MAST, ESA Gaia DR3, MOA-II and OGLE. OpenAI Codex performed the analysis and drafted this report under human direction. There has been no outside verification of this extraction.
