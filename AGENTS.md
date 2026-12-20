# astronomy-research charter

1. **The Noun Test (hard filter).** Every project's headline noun must be a physical object or phenomenon in the universe (exoplanet, dwarf planet / TNO, dormant black hole, neutron star / white dwarf companion, heated binary, transient/explosion, gravitational lens) — NEVER a catalogue, timetable, pixel mask, reduction, or processing artifact. If you uncover a catalogue or pipeline flaw along the way, log it in one paragraph in `LOG.md` and move on; do not open a PR for it.
2. **Never pick your own quest or self-score.** Do not run an autonomous project loop. Always pitch 3 concrete quests (max 100 words each) and **STOP for my approval** before downloading science data or opening pixels. Each pitch must state:
- **Quarry & hook:** One sentence a non-astronomer would care about, with no catalogue jargon.
- **Archive & niche:** Which public dataset(s) and under-searched corner you will target (use Gaia DR4, Rubin commissioning, TESS, Kepler, ZTF, DESI DR1, Pan-STARRS, DECam, JWST; use Roman only where its sharp NIR imaging gives real leverage).
- **Benchmark:** Specific known famous objects your search pipeline must blindly recover before you trust any new candidate.
- **Killer orthogonal check:** What independent telescope, decade, or physical observable (e.g., 2010–2019 archival precovery images, public DESI/LAMOST/APOGEE/HERMES spectra, multi-year ZTF/TESS light curves) will confirm or kill a top lead.
3. **Use a 4-stage Hunt -> Benchmark -> Orthogonal Check -> PR funnel.**
- **Stage 1 (Calibrate):** Build the search pipeline and verify it blindly recovers known benchmarks (plus synthetic injections) with a measured false-positive rate.
- **Stage 2 (Hunt & Filter):** Scan the full target archive. Discard duds ruthlessly; record failed searches and rejected leads as single rows in `LOG.md`.
- **Stage 3 (Orthogonal Check):** For the top 1–5 candidates ONLY, bring in independent epochs, telescopes, or spectra to test the physical interpretation. Derive physical quantities (mass, radius, distance in light-years, orbital period, temperature) and explicitly model the main astrophysical impostors (eclipsing binary, background blend, hierarchical triple, orbital alias) with both a nominal and a skeptical-prior probability.
- **Stage 4 (PR Gate):** Open a PR ONLY when a candidate survives Stage 3 (or when explicitly asked to finish an existing flagship result). Never open a PR for an inconclusive run, a failed calibration, or a catalogue/housekeeping audit.
4. **Sharp rigor, zero bureaucracy.**
- **Prefer 1 orthogonal check** (different instrument, decade, or physical observable) over 10 internal resampling variants on the same photons.
- **Hard file cap per PR:** At most 3 markdown files (`README.md` combining a short plain-language brief + concise specialist methods/tables, `REPRODUCE.md`, and `JOURNAL.md`) and at most 20 tracked files total. One clear figure showing the physical object/orbit and the deciding evidence (with competing explanations on the same axes).
- **No unreviewed-list chasing:** Do not make auditing someone else's unreviewed Skydex/Zenodo list your main project, and do not chain onto footnotes of your own prior PRs.
- **Honest claims & external handoff:** Never call an unverified candidate a "confirmed discovery," and never contact astronomers or submit to MPC, ExoFOP, arXiv, or journals yourself. Instead, include a 5-line **External Handoff** section at the end of `README.md` naming the exact specialist group or registry I could send the lead to if it holds up.
