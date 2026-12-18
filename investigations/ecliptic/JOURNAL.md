# Ecliptic research log

## 18 December 2026 · What to test first

The starting aim was a moving-object discovery supported by an independent arc. Several groups have already searched the same Roman commissioning exposure sequence. The [initial plan](PLAN.md) records the closest reports. A previously cataloged short arc raised a question that matters for any recovery search. How much of the allowed distance range is discarded if one compares only a distant example to an inner branch near 8 au?

The STScI visit list yielded 24 F146, 48 F106 and 48 F158 exposures. The [WFI01 headers](evidence/wfi01_headers.json) span 13.77 hours. One F158 frame has an antenna-motion flag. Pre-focus observations and small attitude oscillations merit care in interpreting subpixel locations. See [STScI’s observing notes](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/high-cadence-time-series-datasets).

An unrestricted JPL SB Identification request timed out. A [V ≤ 24 control query](evidence/wfi01_identification.json) returned 14 predictions in the wider search box. Five projected onto WFI01 in the pilot frame. The first console summary read the wrong response key and printed zero. The saved response and corrected code use `data_second_pass`. These predictions are potential controls, with no claim of recovery.

## 18 December 2026 · Orbit calculation

Local commit `1654cd0` fixed the primary test before fitting the supplied positions. The catalog’s reported classifications were already known. The initial range spacing was 0.10 au. Refining it to 0.025 au preserved the four passing primary examples. We then tested the stronger radial limits and repeated the comparison with a wider gap. The [report](README.md) retains the two tracks where even the best sampled bound orbit missed the absolute fit criterion.

The first comparison to Horizons exposed a time endpoint roundoff and a nearly constant difference of 116 km between the two barycentric ephemerides. We now test the endpoint tolerance and publish both the comparison at fixed absolute state and that at fixed relative position. The differential discrepancy is below 60 metres. The ephemerides may share underlying orbit data. This check cannot supply a separate solar-system observing arc.

## 18 December 2026 · Follow-up prediction

The NMSR08 astrometry ends after two filters. In the later F158 filter both example paths reach the WFI09 edge. The projected positions give 12 usable exposures in common under the five-pixel criterion. Commit `93d71ea` records the planned extraction, controls and exposure rule before acquiring its F158 target pixels. The next step is to compare the forced measurement with control trajectories and the two earlier bands. Keep that result separate from this orbit analysis.

## 18 December 2026 · F158 follow-up

The original F146 and F106 detections passed the control tests. Both fixed trajectories passed the F158 screen on the same 12 images. The primary path gave a score of 7.59. The aperture and time-order checks are subsequent diagnostics. A first time-order calculation stopped because image 2 masked three off-path locations. Keeping all 12 measured fluxes and using only the five fully sampled pairs for the time-order diagnostic avoids comparing permutations of different sizes.

The [original catalog](https://github.com/Belzedar94/roman-day1-13-ultrafaint-tnos/blob/c43dc3a92f723a60b6e118a5328cca742ecb4a58/data/ROMAN_ALL18_NOVEL_CATALOG.csv) lists `v4B_full_013` as a two-band source. Searches using NMSR08, the candidate ID, its published coordinates, WFI09, F158 and Roman 1083 located the originating report and no separate third-band position. Indexing is incomplete. The [follow-up](NMSR08.md) claims a signal along the predicted path, without asserting priority. Next, test the edge astrometry against field stars and ask whether public images supply an independent date.

## 18 December 2026 · Additional coverage and registration plan

A [fixed-field MAST search](evidence/archive_screen.json) recovered the one 1083 sequence. All 56 other Roman rows were calibration records. The multi-mission search returned no Hubble or Webb observations. A fixed cone misses a moving object at other sky positions. Revisit on an expanded archive or with a trajectory-dependent search.

The cutouts contain several dozen bright peaks per filter. Before comparing the measured cross-filter offsets with the image coordinate transforms, set this diagnostic. In the same 24, 48 and 12 frames used for the source, compare compact stationary peaks with the predicted positions of a fixed sky coordinate in each filter. Exclude the moving target. Use F146 as the reference. Measure the median displacement and robust scatter with at least ten common sources. Check the nearest half of the field, the brightest half of the sources and a linear spatial model. A shared displacement would need to reproduce the horizontal target drift to within 0.2 pixel with consistent sign in the subsets to explain most of it. This is an exploratory check on the original pixels. It will not change the primary trajectory, photometry or orbital classification.

## 18 December 2026 · Registration outcome

The [24 common sources](evidence/nmsr08_field_registration.json) show small horizontal shifts relative to F146 of −0.010 pixel in F106 and −0.021 in F158. The shift at the predicted F158 position from the spatial fit is −0.014 pixel. Neither filter passes the shared-shift criterion recorded in `2888b38`. The target's F158 drift after subtracting the median is −0.63 pixel. The nearest reference lies 56 pixels from the target. A local bias remains untested. Preserve the original flux experiment and exclude this stack from precision orbit fitting. For a future revisit, use independent images at moving sky positions or inject synthetic moving sources near column zero to measure edge bias. Shift current priority to the coverage of old, high relative proper motion microlensing events.
