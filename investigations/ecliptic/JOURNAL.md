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
