# Roman archival research

Start with a question whose answer would change an astronomical interpretation. Use the [ranked queue](ALTERNATIVES.md) and the latest dated investigation log. Continue to the next test after a discovery, a failed hypothesis or an inconclusive experiment.

1. Find the closest prior measurements and name the specific claim that could be new. Record public archive identifiers and data versions. Check observing geometry, cadence, calibration and likely sensitivity before opening a test sample.
2. Write down the hypotheses, denominator, controls, reserved data and acceptance criteria. Commit the plan. Label choices made after looking at data as exploratory. A fixed local plan is not an external preregistration.
3. Try to disprove the interpretation. Check confounders, null samples, alternative reductions, selection effects and recovery of injected sources where relevant. Separate another calculation on the same data from independent observations. Quantify the limits of any null result.
4. Preserve the decisions, code, inputs or a way to retrieve them, hashes, summary measurements and a fast offline check. Keep raw images in ignored caches. Document failed checks, unresolved questions and the next executable step.
5. Use the public repository for all work. Open one pull request per individual notable result, with the full analysis, a readable report explaining its value and uncertainty, figures where informative, credits and exact reproduction steps. Update that request for follow-up tests of the same claim. Leave it open for the owner. No direct outreach, journal submissions, paid services or automatic merges.

### Required report format

Every result, including a null result, needs a prior-work table with old and new numbers side by side, a physical-parameter table with units and assumptions, and a methods section. Compare in the same reference frame and state when filters, models or samples differ. Report the parent sample, every exclusion, any subset rationale, the measurements used, the uncertainty calculation and the validation design. Use all usable data for the final comparison when feasible and preserve the original pilot separately. Include the evidence and commands needed to check derived quantities.

### Checkpoints

- [M13G](https://github.com/EricHe98/roman-m13g/pull/1) repeats an earlier signal in independent Roman data. The pixel replay reproduced all 25 released products.
- [One-night orbit fits](https://github.com/EricHe98/roman-m13g/pull/2) demonstrate that three reported tracks admit examples on either side of Neptune’s orbit under the stated error model.
- [NMSR08](https://github.com/EricHe98/roman-m13g/pull/3) has a candidate third-filter signal. The field check leaves a positional discrepancy near the detector edge. A second observing date remains a priority.
- [Microlensing journal](investigations/microlensing/JOURNAL.md) tracks the search for light from possible lenses or companions in Roman and Hubble images.
