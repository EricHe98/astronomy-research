# Inconclusive — Three stars remain near the site of a brief brightening

**Maintainer’s brief · Inconclusive · Research record · 18 December 2026**

Three stars near the old alert position appear in both Roman and Hubble images. Star A looks plausible, but a second star just outside our search circle passes the same colour and brightness checks. We cannot say which star brightened in 2011.

**Why this stops the planet search.** An alert can point to a bright neighbour when the star that flared is much fainter. Saturation also weakens the colour test. A specialist would ask to see where the extra light appeared during the event. Subtracting a quiet image from an image taken during the brightening could locate it. Until then, looking for a companion around one chosen star could give a misleading answer.

![Four registered cutouts of the same field showing three persistent peaks. A bright April feature marked with an arrow does not repeat in May.](evidence/moa274_field.png)

North is up and east is left. The cross is the published event location. The circles mark peaks that recur in the Roman data and have counterparts in independent Hubble imaging. A bright star just north of the cross saturates part of the Roman detector. The gray region shows where the combined image has no usable data.

## Why the identity matters

A brief brightening in June 2011 may have been caused by an object with roughly the mass of a giant planet. [Choi et al.](https://arxiv.org/abs/1111.4032) measured an unusually small angular scale for the event. [Freeman et al.](https://arxiv.org/abs/1412.1546) proposed a nearby planetary-mass lens based on a tentative parallax measurement. They considered whether the planet might orbit a star far enough away that the star left little trace on the light curve.

Fifteen years later, the reported relative motion corresponds to about 0.17 arcsecond as a rough scale. To look for a possible host, we first need to know where to center the search. The background star and any foreground host play different roles. Identifying the wrong background star could put the entire search area in the wrong place. None of the stars below has been identified as the lens or its host.

## Prior work and new measurements

The source is the star that brightened. The lens is the intervening object. The following checks concern the **source** and use [the survey coordinates](evidence/event_astrometry.json) and [Hubble comparison stars](evidence/optical_checks.json).

| Quantity | Prior observation or expectation | New comparison |
|---|---|---|
| Source location | MOA-9y-2415 at 17h54m42.343s, −28°54′59.28″ | Peak A lies 0.345″ east and 0.527″ south, 0.630″ away |
| Brightness | [Freeman et al.](https://arxiv.org/pdf/1412.1546#page=11) give dereddened I = 17.96 ± 0.10, about 3.55 mag fainter than the reference clump | A is 3.47–3.67 mag below the measured clump in F814W |
| Colour | Dereddened V − I = 0.76 ± 0.10, about 0.30 mag bluer than the reference clump | A is 0.015–0.224 mag bluer in F606W − F814W across six reductions |
| Source versus blend | MOA-II simple fit gives I = 20.24 for the source versus 15.78 for the catalogue object | Two stars meet all six optical screens, including one 1.18″ from the alert |

The colour and brightness comparisons use different filters and a [reference red clump](SOURCE_TEST.md). Saturation compromises the local calibration. The MOA-II magnitudes above include extinction, unlike the dereddened literature values.

## Physical parameters

| Quantity | Value | Origin and limit |
|---|---:|---|
| Angular Einstein radius | About 0.083 mas | [Finite-source light-curve fit](https://arxiv.org/pdf/1412.1546#page=16) |
| Relative proper motion | 11.18 or 9.29 mas per year | [Choi et al. and Freeman et al., compared in Table 2](https://arxiv.org/pdf/1412.1546#page=16), different light-curve fits |
| Expected displacement after 15 years | About 0.17″ or 0.14″ | Rate times elapsed time, direction undetermined here |
| Lens mass and distance | 0.80 ± 0.30 Jupiter masses and 0.80 ± 0.25 kpc | [Freeman et al.](https://arxiv.org/abs/1412.1546), conditional on tentative terrestrial parallax |

## Methods

[Alard & Lupton](https://arxiv.org/abs/astro-ph/9712287) describe how difference imaging isolates variable light in a crowded field. The missing input here is the brightening itself. The later images test the surrounding field only.

We tested five predicted locations on 35 guided Roman images. After the primary reference-star alignment failed, we used saturation masks for an exploratory registration. We matched recurring peaks to Gaia-aligned Hubble images, checked their colours and brightnesses at two apertures and three field radii, and compared April and May observations. To estimate the scale of ground-based position errors we separately matched MOA and OGLE events on the same chip. The [reproduction guide](REPRODUCE.md) retains the failed alignment and the alternate extraction. The ambiguous identification stopped the host-sensitivity analysis.

## Error budget and review status

The three nearest Hubble matches are within 11 milliarcseconds of the Roman peaks. The scatter between two ground-based alert systems is about 270–280 milliarcseconds per axis. That larger uncertainty, possible blending and saturated comparison stars dominate the identification. No calibrated source probability or companion limit is available.

A host search for *The Astronomical Journal* would first require event-time difference positions, calibrated unsaturated references and a recovery curve versus separation and brightness for each event. A sample of short alerts would be useful only where those inputs exist.

This review applies the later reporting standard retrospectively. No pre-observation science or story score is claimed.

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
