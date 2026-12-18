# Testing the candidate positions on guided Roman visits

**18 December 2026, before acquiring the guided images.** The September 15 attempt failed the six-frame minimum after checking blur. Of ten exposures, nine passed a central quality mask. All five first exposures are trailed. Only four second exposures passed both the mask and an exploratory image correlation check. The first analysis cannot identify the lensed source. This second experiment measures which neighboring peaks are real and repeatable. It cannot repair the first test.

### What to test

Coordinates below are offsets east and north from the published event location, in arcseconds. The first two peaks appeared clearly in all four usable images. Keep all of the other fitted locations as alternatives, including inconsistent and one-frame peaks. An intrinsically faint or blended source may have no counterpart in this list.

| Label | East | North | Training evidence |
| --- | ---: | ---: | --- |
| A | +0.342 | −0.532 | Four detections |
| B | −0.878 | −0.068 | Four detections |
| C | −0.677 | +0.486 | Three detections with discrepant north offsets |
| D | −0.495 | −0.670 | Two weak detections |
| E | −0.060 | +0.541 | One detection |

Use all 35 guided WFI07 F146 frames in chronological order on September 29–30. Measure each on its native pixel grid, with the same central mask (central pixel and at least 20 of 25 usable), Gaia reference stars, robust local Gaussian fit, and inner peak cuts as on September 15. Require at least five Gaia ties, a median leave-one-out residual no larger than 0.06 arcsecond and a field correlation above 0.75 with the first guided frame. Report every exclusion. Require at least eight usable frames in each half, defined by the first 18 and last 17 scheduled measurements.

Match at most one fitted peak per location per exposure within 0.12 arcsecond. Require a match in at least 60% of usable exposures in each half, median displacement from the forecast at most 0.08 arcsecond and a difference between half-sample median positions below 0.3 pixel (0.033 arcsecond). This tests persistence, not association with the event. Examine other peaks in the one-arcsecond circle as exploratory candidates. Report ambiguous pairs and sensitivity to masks. The two epochs share a detector but use distinct detector positions.

The event is [MOA-9y-2415](https://doi.org/10.3847/1538-3881/ace689) in the MOA-II catalog. Its fitted source is much fainter than the catalog blend. The same-chip comparison events have appreciable coordinate offsets against Gaia. Do not force an identification based on a small formal position error. October Roman and the Hubble frames remain reserved. No physical companion claim or upper limit without the separate sensitivity and association tests in [the original plan](PLAN.md).
