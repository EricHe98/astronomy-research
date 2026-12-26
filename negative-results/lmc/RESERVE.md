# Follow-up after a masked-pixel failure

18 December 2026 · The first 75 WFI14 cutouts have been measured. All pixels in the 48 additional exposures below are still unseen.

The first validation passed the two position checks. Both difference images peak within 0.01″ of the newer candidate. It **failed the planned photometric gate**. At 2.1 pixels just 5 primary, 4 secondary and 9 baseline samples passed the veto at both sources. The 1.5-pixel measurements suggest 32% and 22% losses. Because coverage was too low for the larger radii, these smaller apertures do not count as a pass. Values that were unavailable are stored as null in [the first results](validation.json). One flagged detector pixel at zero-based column 1985, row 462, DQ 32785, accounts for all 46 flagged samples within 2.6 pixels of the candidate. Dithering moves it through the source.

## Separate detector-position test

Use only [these 48 exposures](selection.json). This is a new, conditional test of localization and depth, using other observations of the **same eclipses**. It cannot establish repeatability over many cycles. The first test remains failed. Archive sky footprints and the observed relation between pointing and detector position predict the distance to that single detector defect. Use the measured star centers rather than the nominal OGLE coordinates. The prediction must agree within 0.1 detector pixel across the 75 inspected frames.

Exclude all opened visits. Require a predicted distance of at least 2.65 pixels from the defect for both stars. Use absolute distance in phase below 0.035 from each eclipse center and alternate eligible baseline frames, ordered by visit. These choices use expected sample counts and include the eclipse shoulders. The resulting 11 primary, 14 secondary and 23 baseline frames were fixed before downloading them. Score the tests from [the first protocol](VALIDATION.md) without changing its flux, count, reference, localization, alternative aperture or relative depth thresholds. Keep the control on 12694 with the first sample, where its minimum was explicitly scheduled. Check synthetic deficits at each location, two smoothing scales and disjoint subsets. No further retuning of the photometric thresholds will be used to claim a detection.

An independent selection of six PID 1006 exposures per filter at phases away from eclipse resolves both peaks. The older peak is fainter in F062 and brighter in F146. This color contrast motivates direct optical checks. It cannot tell which photometric reference flux entered the OGLE catalog.
