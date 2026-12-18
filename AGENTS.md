# Roman research workflow

Follow [the research standard](RESEARCH_STANDARD.md) at selection, analysis and final review. Keep one investigation active. Commit the plain-language sentence, consequence, prior numbers, signal versus systematic, deciding picture and separate science and story scores before opening pixels. Every report needs a maintainer’s brief, specialist assessment and a separate **private** local draft. Keep drafts under ignored `scratch/` and out of every public commit, PR and message. Use the standard's evidence labels throughout. Earlier work must disclose when prospective scoring was absent.

Use this repository for the research program. Preserve the M13G analysis and its original method checksums. Keep each new investigation’s scripts, evidence, test definition, dated decisions and report together in its own directory. Store large archive files, temporary products and credentials outside version control.

## One pull request per notable discovery

- Start a separate branch from the current default branch for each distinct result. Check for an existing pull request first. Keep evidence, follow-up checks and corrections for the same claim on its existing branch.
- Open a pull request here for each notable discovery. Leave it open for the owner. Do not merge it, request outside reviewers, send messages or submit findings to a journal or alert service. Continue with the next investigation without waiting for a merge.
- Include the full code path from public data to the displayed measurements and figures, dependencies, versions, source identifiers, checksums, selection and exclusion counts, exact commands and a small offline check. Keep any shared code dependencies accessible from the PR checkout. Test the documented commands and say precisely what ran.
- Lead the report with the scientific question, what was already known, the new finding and why it matters. Explain the main figure and numbers in ordinary language before the technical detail. State uncertainties, alternative explanations, selection effects, limits, independent evidence and what could overturn the claim. Credit prior work and describe the role of automated analysis.
- Link the report, code, figure, data and reproduction instructions from the PR. Distinguish a repeat extraction from independent observations. Preserve the record of failed tests and ambiguous candidates in the investigation log. A preliminary lead alone does not warrant a discovery claim.

## Required sections in every research report

Keep the plain-language result and scientific motivation up front. Include all three sections below in the report itself, even for a negative finding. Keep a linked reproduction guide for detailed commands.

1. **Prior work and new measurements** — a table pairing the published values with the new ones. Cite the exact source, table or data release. Give units, uncertainties, epochs, filters, reference frames and sign conventions. Show relevant vectors and residuals alongside scalar summaries. Label a propagated prediction, shared observations and different estimators. If the literature has no comparable value, say so and give the closest meaningful baseline.
2. **Physical parameters** — a table of measured, adopted and derived quantities, units, uncertainties, bounds, assumptions and source links. Give the relation used for any physical inference. Distinguish a model-dependent scale, a nominal lower bound and a statistical confidence limit. Leave unsupported quantities unknown.
3. **Methods** — explain the input data, sampling rule and purpose, parent counts, exclusions by reason, final counts, calibration, fitting, uncertainty calculation, controls, reserved evidence and failure conditions. If a pilot used a subset, say why and test all usable observations when practical. Keep the original test intact and identify later sensitivity analyses.

Before opening or updating a PR, compare the tables with source records and saved outputs, check the counts reconcile, rerun relevant checks, and confirm report links resolve at the current branch tip. Remember these requirements when creating a new worktree from a default branch that does not yet include this file.

## Continuing investigations

Keep a dated checkpoint with the next executable step. Check published work and archive coverage first. Fix the primary question, sample, control design and thresholds before examining reserved evidence. Revisit priorities when a new observation or sensitivity estimate changes what can be learned. Continue after a discovery, negative result or blocked investigation. Keep public commits free of personal details and unrelated research history.
