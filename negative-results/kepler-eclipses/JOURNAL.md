# Investigation log

### 18 December 2026 · Selection

[Prospective design](SELECTION.md), commit `9158d68`, preceded all new time series. This is a follow-up to the 1043 inventory and the [heated-companion coverage limit](https://github.com/EricHe98/astronomy-research/blob/b0e0c594d12675bebae3872dd7e05b463c4c0e44/investigations/irradiated/README.md). Inspection of published results suggested a population question. The 20 high-inequality pairs all sit near the temperature bound in a model whose authors already called those systems ambiguous. That is motivation, not an independent discovery. Villanova's bulk polynomial search returned HTTP 500. The catalogue overview pages supplied the individual values. No selection used WISE brightness changes.

### 18 December · Optical clocks

Commit `96f9050` froze the [analysis rules](RULES.md), code and [optical gates](clocks.csv) before any inspection of infrared time series. Downloads to the ignored cache were allowed to overlap with software work. Of 91 population targets 61 pass the timing and optical requirements, comprising 15/20 unequal, 23/36 intermediate and 23/35 similar systems. Three further field cases pass. KIC 2854752 has 2,066 points all flagged. KIC 11305087 has no DR24 object inside the matching radius. The empty input first exposed a time conversion error and was retained explicitly. Compare released counts with `nobsrel`, since `nobs` includes unreleased data ([DR24 notes, §10 item 11](https://irsa.ipac.caltech.edu/data/ZTF/docs/releases/dr24/ztf_release_notes_dr24.pdf#page=11)).

### 18 December · Roman decision before pixels

Only KIC 9776718 has an adequate optical clock and repeated coverage of both eclipses and both maxima with the timing allowance, in three of 40 star–filter trials. See [all visits](windows.csv) for those filters and [all 40 checks](roman_windows.csv). It is outside the population selection and nearly equal in r, A = 0.026 with a leave-year-out error of 0.007. The expected change to F129, F158 and F184 is just 0.011, 0.013 and 0.014. Using real optical points nearest each Roman phase separately in eight calendar years gives [sampled minus year-fit differences](roman_thinning.csv) of +0.000 ± 0.015, −0.020 ± 0.012 and −0.023 ± 0.038 (mean ± scatter across years). The reference is a four-harmonic yearly fit. This exercise includes optical measurement error, varying star surfaces, residual clock error and the estimator change. It is an estimate of interference with the proposed test. It is not a measurement of Roman errors.

The apparent shrinking can be as large as the effect sought even before detector calibration. Only one comparison in J and two in H within 0.5 mag survive the common-footprint, neighbour and quality cuts ([controls](comparisons.csv)). Changing the comparison set at each visit could expand the pool, but would leave the sampling problem. Stop here by the signal-versus-systematic rule. No new Roman pixels opened for this investigation, no test of achromaticity from Roman. Reopen with several additional visits near the missed minima of the unequal systems, and a timing and control demonstration with scatter well below the predicted shift. Remaining work is the independent WISE population test.

### 18 December · Reserved measurements

Commit `2a523bc` records the sampling limit, temperature calculation and original error budget before the WISE fits. Of 91 optical candidates, 58 pass both groups of cuts. All 14 measured high-inequality pairs move toward more similar eclipses in W1. The 21 low-inequality pairs have a much smaller median change, with the remaining 23 in between. The difference of the outer groups is 0.101 with a working envelope of 0.045–0.168. The [full results](REPORT.md) label this **probable**. No result for six missing high-inequality systems is implied.

### 18 December · Adversarial review

The main objection was a missing or underestimated infrared primary eclipse. We checked the actual image footprint list, forced even missing edge frames into a stress fit, and compared phase coverage, alternating scan directions and real data at overlapping dates. Of 212 absences in 5,695 top-quality frames for the high group, 203 were within about 30″ of a footprint edge. All high-group changes were positive in the primary analysis but the KIC 4947528 value reverses with the tightest quality cut. The expanded object-level ranges include the extra quality, date and scan variation. Five now include zero, compared with three originally. Both ranges remain in [the evidence](uncertainties.csv).

A second objection was treating an eclipse colour as a thermometer. We checked whole passbands and model spectra after the main result. The red and infrared fits systematically overshoot the blue inequality. This persists using common optical nights. Temperature, geometry and spots remain unresolved. These were follow-up tests of the same investigation.

### Next checkpoint

The [report](REPORT.md), [technical replay](REPRODUCE.md) and private short draft are prepared. No external contact. Before any new photometry, screen independent multicolour epochs or spectroscopy for the blue discrepancy. Compare the achievable precision with the 0.048 contrast residual. New Roman coverage of both minima in 9654476 and 9717924 would also justify reopening.

### 18 December 2026 · Independent paired-colour follow-up

Gaia DR4 had epochs for all 91. The [precommitment](GAIA_SELECTION.md) in `c8e5a9d` reserved the fluxes. We committed the paired estimator in `2260d39`, made the detector times explicit in `5966956`, then recorded [additional challenges](GAIA_CHALLENGES.md) and code through `c4d413f` before fitting. Coverage, flags and transfer format were known before measurement. Only the earlier ZTF and WISE fits trained the forecast. Gaia uses new photons, but the prediction, group assignments and sky positions are shared.

The primary result failed. All six earlier missing unequal pairs supplied Gaia measurements. KIC 10861842 failed the summed-depth cut. Individual scans caused two physically impossible fitted minima even among nominal passes. The budget script initially stopped on a nullable clock flag. We repaired the boolean mask without changing the fits or thresholds. Source-accumulation flags were examined after seeing the spikes. This is an additional diagnosis. We retained every original pass and failure.

[Full assessment](GAIA.md) · [All test variants](gaia_stress.csv) · [Contamination test](gaia_neighbours.csv). No separate discovery or temperature measurement. Close this question until more complete contemporaneous data or component spectra become available. Return to Roman cadence and archival clocks.
