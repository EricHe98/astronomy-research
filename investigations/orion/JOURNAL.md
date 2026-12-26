# Orion outflow journal

## 18 December 2026 · Coverage and selection

The [ranked program](https://github.com/EricHe98/roman-m13g/blob/codex/roman-microlensing/ALTERNATIVES.md) is now at Orion. The M13G and ecliptic measurements have open PRs, the microlensing host identification remains ambiguous, and the Kepler and LMC results are under review in [the public repository](https://github.com/EricHe98/roman-m13g/pulls). The latest timing result needs new epochs to distinguish its explanations.

[The Orion study](PLAN.md) tests a published relative-motion prediction with a new baseline. Relevant prior measurements include [Bally et al. 2015](https://arxiv.org/abs/1502.04711), [Near-IR spectral imaging](https://arxiv.org/abs/1604.04651) and [ALMA imaging of OMC1](https://arxiv.org/abs/1701.01906). Searches for HH 207, HVCC, JWST proper motion and Roman fingers found the earlier motion and projected convergence prediction. We have not found a later measurement of that same differential motion. Recheck at interpretation.

Run `python investigations/orion/inventory.py` in the public checkout with the root dependency lock. Of 4,320 MAST program 1083 detector records, 2,160 are associated with the 40 [dataset C](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/image-mosaics-datasets) visits. At 05h35m12.58s, −05°20′52.6″ every Roman band has one exposure on WFI18 and another on WFI16. The estimated distances to the closest detector edge are 130″ and 50″. [Inventory](inventory.json) records both sets. Public JWST program 1256 covers the field in 2022. The 2026 program 7782 observations returned by the metadata query are under exclusive access. Do not use them while restricted.

**The discovery sample uses** October 2022 JWST F212N and F162M plus Roman F213 and F158 on WFI18 only. WFI16 is reserved for independent detector sampling. F146, F106 and F062 remain unopened until the evidence warrants an explicit additional test. The two Roman detectors provide nearly simultaneous observations and share wavelength-dependent biases. No images have yet been examined. Use stars near both shocks to estimate relative registration. A line at the same sky position need not have the same contrast in a broad filter.

The next independent opportunity, if the Orion observations lack usable counterparts, is a two-epoch transient and moving-object screen in the Roman COSMOS mosaics. Check cadence, releases, lensing and prior detections before ranking it against the ecliptic and microlensing follow-ups.

## 18 December 2026 · What replicated?

The [first detector](motion_WFI18.json) exposed a problem with the molecular knot. A filament changes the match as the fitted area grows. The [locked WFI16 comparison](https://github.com/EricHe98/roman-m13g/commit/13b6622) failed for the pair. HH 207 also missed a minimum-correlation threshold beside a saturated star. Seven other selected iron neighborhoods passed the detector checks. All pointed outward under the original window choice.

The [additional check](https://github.com/EricHe98/roman-m13g/commit/c605cd5) failed to register F146. Both F158 samples could still be tested around the unshifted Webb peaks. Six areas retained comparable shifts. Region 2 changed direction. Keep this exception in any interpretation. The new measurements constrain pattern displacements in specific filters. They do not determine a collision, slowing of gas or an ejection epoch. A renewed search for Webb–Roman proper motions of the Orion fingers found the established Gemini work and [other tracer studies](https://arxiv.org/abs/2605.18438), without finding earlier measurements of this particular 2022–2026 baseline. Priority remains uncertain.

### Ranked checkpoint

1. Check the two COSMOS commissioning epochs against public transient records and deeper imaging. Inspect footprint overlap and cadence before selecting a target or spending time on pixels.
2. Revisit moving objects using independent tracks outside the previously examined region if the COSMOS epochs do not support a constrained test.
3. Revisit the Orion field after accessible matched-filter imaging becomes available. Check the public status of JWST 7782 in March 2027. Any future matched-epoch test must retain the Region 2 ambiguity and keep the original HH 207 failure separate.

## 18 December 2026 · Wider repeat-epoch check

The [metadata-only query](repeat_coverage.py) expanded the original 2″ search to 110″ around 05:35:12.58, −05:20:52.6. Of 1,114 rows returned by the JWST mission service, 260 were NIRCam. Retain every row listing F162M, F164N or F212N. The [ledger](repeat_coverage.csv) contains 97 entries including four aggregate products. These are not separate observations. Compute signed distances from each of the nine saved local positions to the nearest edge of each footprint in a local tangent plane. For a multipart outline take the largest signed margin. Positive values mean inside. A file set can span more than one detector or channel. The archive outlines are a coverage screen only.

The 93 non-aggregate rows include 82 from 2022, two public 2025 time-series sets and nine unavailable 2026 observations. No new images were retrieved. Both 2025 footprints miss all nine positions. Among the later rows, jw07782004001_03201_00003 lists a margin of +10.918″ at region 2, +2.331″ at the iron feature and −2.476″ at the molecular knot. Check its stated release on 4 March 2027, detector-specific geometry, any masked areas, line contamination and alignment before exposing a reserved test. Motion between epochs and channel-specific readouts matter near those edges. The programme has no corresponding later F212N test here. Region 2 remains ambiguous and the original joint result inconclusive.

Run `python investigations/orion/repeat_coverage.py --check` from the repository root with the existing analysis environment. The ignored snapshot resides under `data/cache/orion/`. A cold run queries MAST again. A changed access date or coverage list warrants a fresh audit rather than overwriting this snapshot. Next in the research queue is a quantitative signal and systematic-error comparison for the blended galaxy nuclei.
