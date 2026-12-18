# Roman research workflow

Use this repository for the research program. Preserve the M13G analysis and its original method checksums. Keep each new investigation’s scripts, evidence, test definition, dated decisions and report together in its own directory. Store large archive files, temporary products and credentials outside version control.

## One pull request per notable discovery

- Start a separate branch from the current default branch for each distinct result. Check for an existing pull request first. Keep evidence, follow-up checks and corrections for the same claim on its existing branch.
- Open a pull request here for each notable discovery. Leave it open for the owner. Do not merge it, request outside reviewers, send messages or submit findings to a journal or alert service. Continue with the next investigation without waiting for a merge.
- Include the full code path from public data to the displayed measurements and figures, dependencies, versions, source identifiers, checksums, selection and exclusion counts, exact commands and a small offline check. Keep any shared code dependencies accessible from the PR checkout. Test the documented commands and say precisely what ran.
- Lead the report with the scientific question, what was already known, the new finding and why it matters. Explain the main figure and numbers in ordinary language before the technical detail. State uncertainties, alternative explanations, selection effects, limits, independent evidence and what could overturn the claim. Credit prior work and describe the role of automated analysis.
- Link the report, code, figure, data and reproduction instructions from the PR. Distinguish a repeat extraction from independent observations. Preserve the record of failed tests and ambiguous candidates in the investigation log. A preliminary lead alone does not warrant a discovery claim.

## Continuing investigations

Keep a dated checkpoint with the next executable step. Check published work and archive coverage first. Fix the primary question, sample, control design and thresholds before examining reserved evidence. Revisit priorities when a new observation or sensitivity estimate changes what can be learned. Continue after a discovery, negative result or blocked investigation. Keep public commits free of personal details and unrelated research history.
