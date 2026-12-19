# When a result is ready

A reader should be able to explain both the result and its strongest limitation. Treat a persuasive story with weak evidence as a failed result. Keep one science investigation active. Method audits and report corrections belong to the original investigation.

## Before opening science pixels

Commit a dated [selection note](PROJECT_SELECTION.md) with these entries. Do not reconstruct a prospective score after seeing an outcome.

1. **The sentence.** Say what we hope to show in one sentence that works without a catalogue name or specialist vocabulary.
2. **The consequence.** Name a number, table, model or decision that would change, the person or group that uses it and what they would do differently.
3. **Prior work.** Search by names, coordinates and all relevant identifiers. Check the standard methods paper, the latest published work, data releases and recent unreviewed analyses of these same observations. Link the closest sources and start a table with units, uncertainties, epochs and a blank column for our values.
4. **Decisiveness.** Estimate the signal and largest likely systematic in the same units. Stop if they are comparable. State what would improve the balance. List exactly what changes and what remains shared in a reserve sample, including photons, date, instrument, detector, calibration, code and physical assumptions. A shared dominant bias survives the split.
5. **The picture.** Sketch the single image that would let a reader choose between the two explanations. If none exists, say why and account for that when scoring.
6. **Two scores, each 0–5.** Score science for novelty, decisiveness and reuse. Score story for familiarity, two clear alternatives and a picture of the deciding evidence. Explain each score. Ordinarily require at least 3 in each. A catalogue or method can qualify by naming the later measurements it enables. Record that exception explicitly.
7. **Test and sample.** State the parent population, denominator, exclusions, hypotheses, error model, failure criteria, controls, reserved evidence and conditions for reopening. Commit this before inspecting target fluxes or images.

Prefer completing or scaling up credible results, then defined samples, then targeted questions the data can answer. Only search for rarities with a population measurement and a realistic confirmation path. Validate unreviewed candidates before relying on them. Avoid repeating a better measurement or a single-object study whose outcome cannot change an interpretation. Ask whether the method can cover 20 or 100 objects. If so, normally prioritize the sample and use the first object as the example.

## Measurement and challenge

- Use every relevant observation or account for losses and their cost. Keep the original pilot and protocol alongside any later full analysis. Preserve a ledger of objects, tests, rejected frames, controls and failures.
- Choose controls that would actually fail under the suspected bias. A template injected and recovered with the same model tests the calculation. A second reduction of shared photons tests sensitivity to the method. Neither confirms the sky independently. Address missing physics and prior work before adding further variants.
- Estimate total uncertainties including systematic effects. Resample the units that share errors, such as visits, spacecraft orientations, detectors or seasons. Within-unit resampling can describe precision only. Use the larger observed scatter when controls or residuals exceed formal errors. Explain correlations and separate one-sided biases from random errors. If a term cannot be bounded, label partial errors explicitly, lower the claim and hold it as a research record.
- Treat thresholds as screening rules. Report every component of a combined test and its overall outcome. A failed combined test stays failed in every headline. Show sensitivity for non-detections. Explain finite-control probability floors without presenting the floor as a measured tail probability.
- Convert the measurement to physical scales with assumptions, familiar units, a meaningful comparison object or population and a statement of what remains unconstrained.
- Before writing, record the strongest specialist objection. Answer it with independent evidence or reduce the claim. Apply **established**, **probable**, **suggestive** or **inconclusive** consistently to the specific claim in the title, summary, brief, PR and draft. A secure measurement can have an uncertain interpretation.

## Deliverables

1. **Maintainer’s brief.** Explain what changed, the deciding evidence, the most serious failure mode, what a specialist would likely ask and the observation that would resolve it. Rank the caveats.
2. **Specialist report.** Include the side-by-side numerical prior-work comparison, physical parameters, methods, uncertainty budget, independent evidence, adverse tests, strongest objection, status, reuse, plausible venue and work still needed. Link code, input versions, compact evidence, commands and a tested replay. Identify which choices came after looking at data.
3. **Private short post.** Draft about 150 words, one image, one central caveat and clear credit for the original discovery. Store only under the ignored local `scratch/` directory. Do not commit, publish, send or include the draft in a PR. The maintainer decides whether to share it.

Use common scales where panels invite comparison. Show the competing explanation on the same axes, uncertainty on binned points and a real field image or labelled diagram alongside charts. Show the limiting object or region. Remove extrapolations lacking uncertainty. Headline precision must reflect the sensitivity to the method.

Reserve at least half the effort for work after the first signal. Check that the public report links point to the current version and that no private draft, raw image cache, identifying credential or unrelated history enters the diff. Keep one open PR per notable result. No automatic merges, external messages, submissions or fees. If evidence or presentation falls short, preserve a **research record** with the evidence needed to reopen it. Continue to the next ranked project.
