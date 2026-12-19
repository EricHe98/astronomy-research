# Referee challenge before writing the report

19 December 2026. All comparisons were scored before this review. See the [chronology](JOURNAL.md).

## The most serious objection

**You chose stars because DR3 could fit an eclipse to them. Of course DR3 agrees with itself. You then chose comparison stars that another survey had already found. A real variable with a poor period and a lucky fit to noise can pass every one of your processing tests. The repeat field repeats this bias.**

Yes. There is no valid estimator of the binary fraction here. In particular, 164/169 is the frequency of a smaller fitted coefficient, even if the difference is tiny. It is not the frequency of a lost eclipse, a bad period, an artefact or even a significant change in an individual star. Zero entries in the later orbit table cannot supply the missing truth labels. Three have a new best class of ECL and 261/515 are flagged as variable.

One narrower question survives. Would the original numerical prediction survive a change of release **on the same spacecraft visits**? Matching thousands of identifiers and times removes new observing dates as the explanation. Subtracting the two reductions on those dates gives a change in the predicted faint-minus-bright contrast of order 0.04–0.05 mag in two disjoint star samples, including a repeat whose decision rule was fixed in advance. It would be inappropriate to infer why the original pattern was selected. Regression to the mean is itself a reason to check the predicted amplitude before spending time on it.

## Could this be a clock, zero point or tracking mistake?

- Both releases use exactly the same phase vector. The model is held fixed within each pair. The largest timing difference among the analysed pairs is about 21.3 s. Clock drift is a real danger in the **later** observations. The result on shared visits requires no forward propagation from those visits.
- Each series has its own fitted constant. An additive magnitude offset cannot create the contrast. The direct contrast, inverse-variance calculation, full numeric rows and every leave-one-90-day deletion in 159/169 and 199/208 cases support the decrease. The [strongest rise](outer_result.csv) in the two main samples is +0.289 for 4658131421105706240. The effect has exceptions.
- One-to-one links, 142 decreases among 146 unchanged in-field identifiers and 39/40 with every eligible original visit paired argue against bulk source switching. A correct catalogue ID does not guarantee the same window, contributing CCDs or light assigned to that star. Gaia changed the effective passband and image processing too. Do not assign causality to one algorithm or assume DR4 has the right answer.
- Just 22 of 173 known systems can be paired to distinct candidates under the additional four-variable matching rule. The difference survives in 21, yet there are only twelve short-period positives in total. There is no trustworthy calibration for the whole sample.

## Can another telescope settle it?

The predeclared [joint test](SELECTION.md) failed. Only 14/51 were testable in both bands, one raised both flags, and the 17 required could not be reached. Only eight real binaries could test the G rule. Five of 21 testable real binaries fell below the infrared cut. One of those, OGLE-LMC-ECL-47782, shows a much larger change on the short date. Its closest matches lie 0.123″ and 0.120″ from the OGLE position. The long-date scatter includes outliers too. The light measured within that small angle need not all come from one star. Depth, central width and different colours are not interchangeable.

The directional check has an independent image but shares the Gaia data. In 11 primary cases the earlier median sign reverses, the date-and-detector envelope crosses zero, and two of only eight possible direction permutations tie or beat the measurement. The 23-star extension fares better, but has no resolved pair within 0.3″ and includes very few directions that can move within some detectors. Known binaries also respond. A detected neighbour cannot identify a spurious binary.

## Ruling

**Probable** dependence of these DR3 waveform predictions on release processing, restricted to this selection. **Inconclusive** later two-telescope test of persistent amplitude disagreement. **Suggestive** directional contamination for a subset. Withhold any contamination rate, sky-wide correction, source reclassification or discovery of a new star. The decisive next measurement would be a blind, well-sampled, spatially resolved optical comparison covering several cycles in a new field, with independently confirmed controls matched in period, brightness, colour, rank, amplitude and crowding.
