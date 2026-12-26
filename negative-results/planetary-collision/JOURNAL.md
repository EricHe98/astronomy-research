# Journal — planetary embryo collisions

## Frozen protocol (26 December 2026)

The quarry was fresh dust from two planetary embryos colliding around a main-sequence star. Gaia DR4 supplied the optical dip, ZTF checked the timing where it had coverage, and WISE, NEOWISE, and SPHEREx decided whether hot dust appeared in the right order and still glowed after NEOWISE ended in mid-2024. The user required two cuts up front: a main-sequence colour–magnitude selection against R CrB giants, and a flat, dust-free WISE/2MASS baseline against protoplanetary-disk dippers.

## The first sample wasn't good enough

The search began with the first 5,000 variable main-sequence stars the Gaia archive returned, which turned out to be an arbitrary northern slice between declinations +39° and +78°. We finished that scan, but a null from it wouldn't have meant much, because a collision is rare and the slice wasn't defined by anything physical. Gaia's `vari_summary` table turned out to hold exactly the statistics a dipper search needs, so the search became all-sky and server-side instead. Anonymous TAP joins timed out at sixty seconds, which is why the code queries the variability table in source-identifier chunks and joins `gaia_source` locally. About 12,266 variability rows have no `gaia_source` counterpart at all, which we verified by direct identifier lookup.

## Calibration changed the baseline rule

HD 166191 doesn't have a clean baseline, and pretending otherwise would have hidden a real limitation. Its debris disk was bright in 2010, years before the collision brightening. ASASSN-21qj does show the clean pattern, so the report keeps clean and dusty hosts in separate tiers rather than forcing one rule onto both. The injection test used real quiet epoch curves rather than white noise, because Gaia's cadence, not photon noise, is what loses short dips.

## Decisions on the top of the pool

| Star | Signal | Decision |
|---|---|---|
| 2003208072978602240 | W2 +0.85, W1 −0.01 | Bimodal W2 visits, contamination flags, ZTF flat to 0.02 mag over 3,805 points |
| 1827886030511426944 | W2 +0.67, W1 −0.09 | Same bimodal pattern, no AllWISE source, ZTF flat over 1,703 points |
| HD 166191 | W2 +0.47, W1 +0.33, one dip run | Known collision, recovered blind |
| 5076722404106123264 | W2 +0.35, RUWE 20.7 | Saturated bright binary, NEOWISE visits span 1.8 mag |
| 2920462587441265536 | W2 +0.20, dusty colours | Young disk; ZTF shows isolated 1 mag eclipses |
| 2995576720721521280 | W2 +0.13 sustained, W1 +0.09, one 131-day dip | Real coincident signal in an enormous pre-existing disk; archives can't separate collision from disk weather |
| 5814265286387569920 | Repeated 0.29-mag eclipses | W2 alternates between two levels for a decade while W1 stays flat |

Eclipsing binaries dominated everything else. Many showed several apparently sustained faint runs, because Gaia's scanning law can revisit a binary near the same phase, and that's why the infrared test ran on all 1,330 sustained dips rather than only the tidy-looking ones. Single-transit obscuration glitches were another common trap, so a faint visit had to be faint in every transit.

## SPHEREx

Forced point-source fits adapted Codex's scene-fitting code from `codex/j0413-debris`, simplified to one effective PSF plus a local plane. We measured every third image from the DR1 and QR3 inventories: 119 images for HD 166191, 174 for ASASSN-21qj, and 151 for the flagged dip. Residual scatter is large around these bright stars, and ASASSN-21qj has a neighbour under four arcseconds away, so the spectra support a dust-versus-photosphere comparison and nothing finer. Even with that caution, HD 166191's excess near 4.4 µm is unambiguous, while the flagged dip follows the photosphere.

## What couldn't be checked

SIMBAD's TAP service didn't answer after repeated retries, so priority checking rests on the benchmark literature and the catalogue flags rather than a full name search. That matters less here than it would for a claimed discovery, because no candidate survived. ZTF has no useful series for the southern or saturated leads. The exact main-sequence denominator also stayed out of reach, with most archive chunks timing out, so the report doesn't convert this null into a collision rate.

## Independent review, and what it changed

The reviewer found two serious problems, and both were real. First, the source-identifier chunks stopped at 6×10¹⁸ while Gaia identifiers run to about 6.92×10¹⁸, so roughly 13% of the sky had never been queried. Querying the missing chunks added 1,663 main-sequence dippers and 743 epoch curves. Second, the original infrared statistic let its baseline overlap the event window, and a threshold chosen around it had quietly buried Gaia 2995576720721521280, whose dip and brightening are genuinely coincident.

The rebuilt test keeps every qualifying dip run, ends each baseline two years before its dip, and reports the 596 early dips it can't score instead of scoring them badly. HD 166191 still leads by a wide margin, the saturated binary and a crowded field follow, and the dusty lead ranks fourth. The injections also went through the catalogue preselection this time, which cut the advertised sensitivity substantially for short dips. SPHEREx measured the lead directly, and its warm dust is still there.

We didn't fix everything the review raised. Catalogued binaries and young objects still leave the sample upstream, WISE matching doesn't propagate proper motion, and the SPHEREx fits have no neighbour scene. Those limits now appear in the report rather than hiding in the code.
