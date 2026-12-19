# LMC two-frequency audit · Research journal

## 18 December 2026

- Started with [the selection record](SELECTION.md) at `c1da2c3`. The expected signal, risks, comparison group, denominator and outcomes predate this project's photometry. The design uses the two long blocks of program 1018. Only this investigation is active.
- Set the [ground algorithm](OPTICAL.md) in `9c33f81` and froze all target frequencies in `93ce134`. Seven of nine known doubles in the selected band passed. Of 266 nominal singles, 22 passed the ground screen, 242 failed it and two lacked enough observations. The adjacent bands also produced many high scores. The screen alone cannot identify double pulsators.
- At `67a42c8`, recorded the [failed phase extrapolation](VALIDATION.md) and independent tests. No single passed the across-star fixed-phase test in later OGLE seasons. Nothing in a later amplitude test reverses that outcome.
- At `0dcf083`, recorded the [Roman rules](ROMAN.md) and the [1990s comparison](historical.csv) on earlier photons. The strongest optical case is 08375. Both locked frequencies recur in OGLE-II. A neighbour shows the primary at lower amplitude. The catalogues do not resolve the point of origin. The OGLE-II check was selected after the OGLE-IV screen. Its statistical reach is limited to this case.
- **In progress.** Obtaining the full long visit for all 18 detectors, including every failure and all six full-window known doubles. A header and stamp check shows a crowded field, with the brightest close catalogue neighbour about nine times as bright as the matched source in the first F146 frame. No short-visit fits yet. Cached catalogue patches and cutouts belong in the ignored cache. The reduced lists and checksums will let readers recover the inputs.

## Re-entry

Run `catalogues.py late` to fill missing files. For each completed detector run `align.py late --sca N`, then `scan.py late --sca N`. Collect only after all 18 have finished. For the image test run `images.py late`. Test for contamination using the position of the fluctuating light at each frequency, including systematic uncertainty from detector position and time blocks. Check matched sky controls, the strongest daily rival, combination frequencies and the six known positives. Then apply the fixed analysis to the November 17 visit. Report the complete sample and all failures before interpreting any population count. The plan does not permit replacing a failed locked test with an exploratory fit.
