# Peter Pan disks · Little warm infrared light around 69 older candidates

Why do some stars seem to keep their planet-forming material for tens of millions of years? [Ben, Jose and Hernandez](https://arxiv.org/abs/2609.13955) found stars whose long-wavelength colours look like full disks. We used SPHEREx to check how much extra light they give off at shorter wavelengths, where warmer dust should shine.

**Probable · Large warm excesses are rare among these older candidates.** Across 69 stars in clusters older than 25 million years, the typical 4.6 µm excess is about 1% of the expected starlight. The brightest excess is 47%, or 51% with a different set of comparison stars. Among 70 younger, less crowded stars selected for disk-like colours, the median excess is 237%. The [spectral atlas](data/spectra.csv) includes all 462 targets and comparison stars.

**Inconclusive · Whether their disks cleared from the inside.** The samples entered through different colour cuts. Some of the original long-wavelength light could come from neighbours or diffuse emission. The apparent age contrast shrinks substantially when we change the selection. Wavelength alone cannot locate a disk edge or tell us whether gas remains.

![SPHEREx spectra, excesses, fitted temperatures, WISE light curves, simultaneous colours and a paired comparison of the 27 least crowded older candidates with comparison stars from their own clusters.](peter-pan-spherex.png)

*Panel (a) shows the typical spectrum. Grey crosses in (b) keep the crowded stars visible. Panel (d) shows J0808 and three large changes among stars passing the crowding cut. Panel (e) shows medians and interquartile ranges. In (f) each dot pairs a candidate with a comparison star. The dotted lines mark the screening threshold. Error bars show the empirical scatter of the comparison stars along both axes, a shared scale rather than independent measurement errors.* [Evidence](data/evidence.json) · [Per-star results](data/results.csv) · [Replay](REPRODUCE.md) · [Research record](JOURNAL.md)

## The result, clean and complete

`f46` is the excess over an empirical diskless photosphere at 4.4–5.0 µm, divided by that photosphere. A value of zero means the flux matches the reference there, and 2.37 means the extra light alone is more than twice the starlight. Detection means `f46` clears the diskless median plus three robust control sigmas, a threshold of 0.163. The controls themselves clear it 14 times in 218. They were selected by colour, so this is a flag rate in that sample. It does not calibrate a false-alarm probability.

| Group | Clean median f46 | Clean detected | All stars, median f46 | All detected |
|---|---:|---:|---:|---:|
| Young full disks, <10 Myr | **2.37** (n=70) | 69/70 | 2.30 (n=88) | 87/88 |
| Old candidates, 10–25 Myr | **0.47** (n=15) | 9/15 | 0.196 (n=50) | 26/50 |
| Old candidates, >25 Myr | **0.011** (n=39) | 9/39 | 0.010 (n=69) | 13/69 |
| Confirmed systems | 1.60 (n=13) | 12/13 | **1.26** (n=19) | 16/19 |
| Diskless controls | 0.007 (n=131) | 11/131 | 0.0003 (n=218) | 14/218 |

“Clean” means the pre-registered crowding test didn't flag the star. That test is harsh, and the table doesn't hide it: the 10–25 Myr group falls from 50 stars to 15, and its median `f46` more than doubles. The >25 Myr group barely moves, though. It sits at zero either way, which is why the direction survives while the size of the contrast doesn't.

**What the matched comparison adds.** The original assignment paired a candidate with an unused star in its own cluster with similar mass, colour and brightness and no selection excess. In 27 pairs older than 25 Myr both stars passed the crowding cut. Five candidates alone cleared the 0.163 threshold, one comparison star alone did, and both stars did in another pair. With only six discordant pairs, the two-sided exact sign comparison gives p = 0.219 if pairs are independent and exchangeable. Seven clusters supply these pairs. Subtracting each comparison star’s excess from its candidate gives a median of +0.058 ± 0.038, with the uncertainty estimated by dropping whole clusters.

**The two measurements can share a reference.** In 23 of 27 pairs the comparison star contributes to its candidate’s photosphere model. In a retrospective check, we rebuilt each model using only stars from other clusters, recalibrated the threshold on those fits (0.183) and kept the pairs fixed. The median paired difference becomes +0.053 ± 0.053. Across all 69 candidates the median becomes −0.010, and 11 clear that threshold. Small excesses remain plausible. The broad difference from the young examples survives.

The largest excess under either fit belongs to source `g5524170104143518336` in Trumpler 10. Its 0.467 rises to 0.505 without its own cluster references. AllWISE flags extended emission, fits three sources and gives reduced χ² of 10.87 and 15.99 at 12 and 22 µm. This makes the original disk identification especially uncertain, even though the SPHEREx crowding rule passes.

## Test A · The spectra

The original plan specified the primary comparison as the median `f35` (3.2–3.8 µm) and `f46` for clean old stars at 10–25 Myr against those older than 25 Myr, using a two-sided permutation test that shuffles labels only inside mass tertiles. The star-level comparisons give the original screening tiers below.

| Quantity | 10–25 Myr | >25 Myr | Effect | Star-level p | Original tier |
|---|---:|---:|---:|---:|---|
| f22, 2.0–2.4 µm | 0.084 | −0.014 | 0.099 | 0.0014 | secondary |
| f35, 3.2–3.8 µm | 0.279 | 0.015 | 0.264 | 0.0006 | **Probable** |
| f46, 4.4–5.0 µm | 0.471 | 0.011 | 0.461 | 0.0001 | **Probable** |

Those p-values look decisive, but the tier rules weren't written to flatter them. Established needed p < 0.01, an effect past three control sigmas, agreement from the simultaneous detector pairs, and survival of the mass and blending sensitivities at half strength or better. The first three pass easily — the `f46` effect is 8.5 control sigmas. The sensitivities don't. Restricting masses to 0.2–1.0 solar masses leaves an `f46` effect of 0.154 (p = 0.018, n=12 against 35), and putting blended stars back leaves 0.186 (p = 0.0003, n=50 against 69). Each is roughly a third to two-fifths of the headline effect, with the same sign. That's Probable by the rules we set, and we haven't upgraded it.

### How much of the difference is selection?

These checks are retrospective. All 70 clean young examples pass a Class II colour selection that uses W1−W2, close to the wavelength we are testing. In the older bins 17/50 and 1/69 pass that reconstructed cut. All 17 of the former have detected warm excess. The [published classification](https://arxiv.org/pdf/2609.13955#page=3) instead describes “full” disks from K−W3 and K−W4. The reconstructed flags test sensitivity to inclusion rules. Removing a cut tied to the outcome also removes warm systems by design.

| Samples compared | 10–25 Myr detected | >25 Myr detected | Difference in median 4.6 µm excess |
|---|---:|---:|---:|
| Original clean sample | 9/15 | 9/39 | +0.461 |
| All recovered stars | 26/50 | 13/69 | +0.186 |
| Clean with W3 or W4 excess and no Class II flag | 4/10 | 8/36 | +0.117 |
| All with W3 or W4 excess and no Class II flag | 9/33 | 12/56 | +0.023 |

**Shared ages.** Trumpler 10 and the Pleiades contribute 29 of the 39 clean older stars. Giving each cluster one median and enumerating all 6,435 ways to assign the 7 and 8 clean clusters to two groups gives 643 equally or more extreme contrasts at 4.6 µm (two-sided p = 0.100) and 70 at 3.5 µm (p = 0.0109). With the last colour restriction applied to clean stars these become 0.483 and 0.233. This changes the question and drops mass matching. Exchangeability across clusters is uncertain, so the values describe sensitivity. The 54 clean candidates also lack a clear monotonic `f46` trend with age (Spearman ρ = −0.21, p = 0.13).

**Long-wavelength reliability.** Of 39 clean older candidates, 12 have AllWISE profile reduced χ² ≥2 in W3 and 13 do in W4. None of the 15 younger candidates does in either band. Requiring clean, unresolved, well-fitted catalogue photometry in both bands leaves 9 versus 12 stars. Six versus one have detected warm excess. The contrast persists in a small subset, but many of the claimed long-wavelength disks need sharper imaging.

**The simultaneous pairs agree.** SPHEREx dichroics send two narrow channels, not two broad ranges, to paired detectors at the same instant, and the shared `OBSID` preserves that pairing in our extraction. Dividing each long/short flux ratio by the template ratio at those exact wavelengths removes epoch and overall scale from the question. The D3/D6 pair, which checks `f46`, gives medians of 0.52 against 0.008 for the two old groups (p = 0.00005). D1/D4, checking `f35`, gives 0.18 against −0.005 (p = 0.006). This suppresses changes in overall brightness between dates. It reuses the same photons, requires positive flux in both channels and shares the reference spectra. Changing colour or a changing blend can still bias the result.

**Rim temperatures are descriptive.** Where `f46` is detected, a single blackbody fitted to the 1.6–5.0 µm excess gives medians of 1,220 K for young disks, 1,280 K at 10–25 Myr, 1,360 K for the nine detections past 25 Myr, and 1,170 K for confirmed systems. Undetected stars carry upper limits in [results.csv](data/results.csv) instead of invented temperatures. A single blackbody isn't a disk model — inclination, grain size and rim height all bend the same spectrum — so we don't turn 5 µm into a cavity radius.

**PAH is marginal, and we're not claiming it.** The per-star 3.3 µm index doesn't separate the old groups at all (effect 0.005, p = 0.79). Group stacks give 0.053 ± 0.017 past 25 Myr and 0.036 ± 0.027 at 10–25 Myr, against −0.011 ± 0.038 for young disks, −0.002 ± 0.043 for confirmed systems and −0.004 ± 0.003 for controls, where the errors are star bootstraps. A stack that looks interesting while the per-star test says nothing is a hint for a better experiment. It isn't a detection.

**Injections set the floor.** We put blackbody rims of 600, 900 and 1,400 K into diskless per-exposure fluxes, one control at a time so the rim couldn't contaminate the templates. The pipeline detects `f46` = 0.2 in 71–75% of cases, 0.5 in at least 99%, and 1.5 every time. Recovery is close to unbiased except for hot, strong rims, where the rim leaks into the 0.95–1.60 µm scaling window and biases `f46` = 1.5 low by 0.115 at 1,400 K. These injections test the fitted fluxes and adopted spectral shapes. They cannot recover flux already lost to extraction, saturation or deblending.

## Test B · Sixteen years of WISE, then SPHEREx

AllWISE and NEOWISE-R give epoch medians from 2010 onward, and SPHEREx seasons become synthetic W1/W2 magnitudes through the WISE response curves. Diskless controls set the calibration: SPHEREx-minus-NEOWISE offsets come to −0.010 mag in W1 and −0.040 mag in W2, with robust epoch scatter of about 0.04 mag in each band. A flag needs a SPHEREx season past three control sigmas from the star's NEOWISE median and past 0.15 mag, so 0.15 mag is the binding threshold.

Blending ruins this test faster than it ruins the spectra. WISE saw the neighbours inside its beam, while SPHEREx fitting separates them, so a blended star often looks as if it faded when nothing changed. Blended diskless controls make the point on their own: 25 of 87 flag, against 6 of 131 clean controls. Every light-curve claim here therefore uses clean stars only.

| Clean group | Flagged stars | Reading |
|---|---:|---|
| Young full disks | 47/70 | Inner disks move a lot |
| Old, 10–25 Myr | 6/15 | Some still do |
| Old, >25 Myr | 3/39 | Mostly quiet; all three flags are fades |
| Confirmed systems | 9/13 | Accretors stay active |
| Diskless controls | 6/131 | The floor |

The oldest candidates and clean controls have similar flag rates. Of Ben et al.’s 32 variables, 17 are clean here and 11 of those flag in SPHEREx. Differences in angular resolution, colour and calibration can also make such a flag.

J0808, the prototype, is bright in SPHEREx. Its synthetic W2 sits a median of 0.17 mag above its NEOWISE median across the three seasons with W2 coverage, reaching 0.30 mag in mid-2026, and its spectrum carries `f46` = 1.08 with a 1,170 K rim fit. That's one well-known variable star being variable, not a new outburst discovery. Seasons also span weeks — the median SPHEREx season covers 35 days — so short events blur together.

## Test C · Crowding, and what it cost

Severe blending was pre-registered from the fitted neighbours themselves: a neighbour within 6 arcsec contributing more than 20% of the target flux, or neighbours within 20 arcsec totalling more than 40%. The cut removes 186 of 462 stars. That isn't because the deblending failed. Bright cluster neighbours inside 20 arcsec are simply common, and 20 arcsec is a generous radius at SPHEREx pixel scales. Blended diskless controls still centre at zero, with median `f46` of −0.005 against 0.007 for clean controls, which is what working deblending should look like.

We kept the strict cut anyway, because changing it after seeing the answer would have been worse than living with it. The cost is visible in the first table, and it's the main reason the tier stops at Probable. Only one candidate counts as deblended away — a reconstruction-only Trumpler 10 star whose SPHEREx excess is consistent with diskless while neighbours inside the WISE beam can supply the claimed W3 excess. Crowding doesn't explain the old sample as a whole, though this test only models whether neighbours could supply the WISE flux under a blackbody at the target temperature. It doesn't re-reduce WISE.

## What the sample actually is

Ben et al. publish no source table anywhere, in either [the 2025 paper](https://arxiv.org/abs/2507.01619) or [the 2026 variability paper](https://arxiv.org/abs/2609.13955). The data are available on reasonable request, and we didn't contact anyone, so we had to recover the sample from public material in two independent ways.

The first way was a transparent reconstruction. Cantat-Gaudin members of Ben et al.'s 32 clusters, cross-matched to 2MASS and AllWISE and given PARSEC masses, reproduce their selection closely enough to match the cluster counts well. The reconstruction gives 125 unique old candidates. It isn't their sample, though, and hand-set photospheric K−W3 colours from the exploratory work sit inside it, so it serves here as a sensitivity check rather than the headline.

Figure forensics did better. Ben et al.'s figure PDFs are Matplotlib vectors, so marker centres exist as exact coordinates. The 2026 combined variability figure turns out to contain 121 Sample 1 rows, not the stated 120, plus the 13 Sample 2 markers. Recovering an undocumented step — the two-sigma separation cut from Park et al.'s NEOWISE method — made an independent pipeline reproduce plotted mean W2 values to better than 10⁻⁶ mag for most rows. We identify 101 of the 121 exactly, 18 securely, and 2 probably. The headline uses the 119 exact and secure stars, and we describe them as the plotted sample rather than smoothing 121 rows into a published 120. Two rows have only two NEOWISE exposures inside 1 arcsec, and the figure's age split doesn't match the text either. The [journal](JOURNAL.md) keeps those details, because they're findings about internal consistency and readers deserve them plainly.

The 13 confirmed systems in Ben et al. also aren't tabulated, but the figures identify them. They're the three single [Silverberg et al.](https://arxiv.org/abs/2001.05030) objects — J0808, J0501 and J0226 — plus the ten [Wang et al.](https://arxiv.org/abs/2501.04295) FULL disks. We analyse 19 Silverberg/Wang sightlines covering 21 objects, and [confirmed.csv](data/confirmed.csv) marks which 13 Ben et al. plotted. Twelve of those 13 have detected `f46`, with the same median of 1.26 as the full set. In the close doubles J0446 and J0949 we fit component A while allowing B to contribute as a neighbour. These are not summed system measurements. In particular [JWST detected gas at J0446 B](https://doi.org/10.3847/2041-8213/ad99d2). Excluding the two doubles gives 15/17 detections and median `f46` of 1.40. [Murphy et al.](https://arxiv.org/abs/1703.04544) confirmed J0808 itself rather than adding an object. This also isn't a census of long-lived accretors, since other samples contain accreting mid-M stars that neither cited paper includes.

Young full disks are Class II members of the clusters younger than 10 Myr in the reconstruction. This makes them a positive benchmark for warm dust, with substantial colour selection. Diskless controls are the nearest unused same-cluster member in mass, BP−RP and G for each old and young star, with no W3, W4 or Class II excess. The full sample is 137 old candidates, 88 young disks, 218 controls and 19 confirmed systems. Every star has usable SPHEREx exposures, a median of 380 each.

## How the spectra were measured

A five-star pilot gated the full run: J0808, a bright star, a faint one, a crowded pair and a diskless control, with an extreme-bright case added. The diskless pilot's synthetic W1 and W2 landed within 0.04 mag of AllWISE, overflow pixels stayed in the fits, and bloom stayed masked. Only then did we write the pre-registration and extract everything else.

The extraction reads byte ranges of the full Level 2 files at IRSA, never cubes or cutouts. A file is about 68 MB, but one target needs a small stamp from IMAGE and VARIANCE, the compressed FLAGS rows covering it, and a few headers. The committed table covers 33,058 unique files and 199,709 target exposures, retaining dichroic `OBSID` but with times rounded to 0.1 day. Gaia DR4 positions and proper motions place the target, and neighbouring stars share the point-spread-function fit instead of becoming noise. Of those exposures, 189,541 returned fits and 189,293 entered the wavelength grid. The original extraction allowed FULLSAMPLE pixels and rounded the exported core flag words. The revised archive code excludes bit 12 for new reductions. The historical table cannot establish the impact of those pixels. See [replay limitations](REPRODUCE.md) before reusing individual rows.

Photospheres are empirical, because a model atmosphere with the wrong gravity or spots could invent exactly the excess we're measuring. Each star's template is the median normalised spectrum of its 12 nearest diskless controls in BP−RP and mass, leave-one-out for controls themselves, scaled on 0.95–1.60 µm only and never where a disk would show. Spectra use 0.02 dex bins from 0.74 to 5.05 µm, with negative fluxes included, since dropping them would bias faint bins upward. Leave-one-out controls centre near zero in every band — medians of 0.000005, −0.0014 and 0.0003 for `f22`, `f35` and `f46` — and their scatter, not the formal pixel noise, sets the error floor. Confirmed systems often lack BP−RP, so their templates fall back to mass and published temperature, with the rung recorded per star.

## Ages, selection, and prior work

The ages deserve less trust than the spectra. Old candidates carry Ben et al.'s cluster ages. Wang et al.'s ages come from placing one star at a time on PARSEC isochrones, with no published uncertainty for any of them, and a 25.1/24.7 Myr pair straddles our boundary with no error bar to judge by. Silverberg ages come from moving groups. Carina may sit at 22–24 Myr near Beta Pictoris rather than 45 Myr, which would move J0808 and J0949 from well past the boundary to around it. J0808 alone gets 18–33 Myr from some non-magnetic models, about 60 Myr from magnetic ones, and 100–200 Myr from PARSEC. Any sentence that needs a sharp 25 Myr line is stronger than this material allows.

[Kuffmeier et al.](https://arxiv.org/abs/2609.17046) press a deeper point: a star's age isn't its disk's age, because late infall can rebuild or replenish a disk long after the star formed. That matters here. A weak near-infrared spectrum can reflect inclination, grain growth, vertical settling, second-generation debris or misassigned long-wavelength emission. A bright inner disk could also have formed recently. It could be younger material around an old star. Our spectra measure where warm dust is now. They don't date the dust, and they can't separate slow survival from late delivery without gas, accretion and environment measurements we don't have.

Selection remains the central caveat. Cluster candidates were chosen for excess at 12 or 22 µm, so finding little at 5 µm says the warm and cool dust don't travel together in that sample. Confirmed systems were chosen because gas is still falling onto the star, so finding warm dust there is partly what the selection promised. Inclination, binarity, mass and cluster environment all differ between the groups too. The mass-stratified test and the mass-restricted sensitivity address one of those, and the effect shrinks when they do.

**Priority, checked on 26 December 2026.** We searched arXiv across the last 30 days and more broadly since July 2025, reading 119 SPHEREx papers, along with Zenodo, OpenAlex and VizieR through its Harvard mirror. SIMBAD, VSX and ADS were unreachable and CDS Strasbourg was down, so the check has holes and the novelty claim stays narrow. Within what we could reach, no refereed or arXiv work takes SPHEREx spectra of a disk-selected long-lived-disk sample, and none asks the past-25-Myr inner-disk question. [Serna et al.](https://arxiv.org/abs/2610.38043) come closest, with 20,292 young stellar objects in groups under 20 Myr — the oldest group is 15.8 Myr — in a QR1 ice census that measures a 2–5 µm slope without photosphere subtraction, a rim, or disk selection. [Perez Paolino et al.](https://arxiv.org/abs/2610.36223) study photospheres at roughly 23 Myr, [Karambelkar et al.](https://arxiv.org/abs/2602.07129) join NEOWISE and SPHEREx for FU Ori objects, and [Hyogo et al.](https://arxiv.org/abs/2611.21986), from the Disk Detective team, are close enough in spirit that being scooped is a real risk. Unrefereed Zenodo deposits of SPHEREx dusty objects exist as well. Priority is unresolved. [Ben et al. (2025)](https://arxiv.org/abs/2507.01619) already reported shorter characteristic lifetimes at 1.6–4.6 µm than at 12 µm (1.6 versus 4.4 Myr) and 33 transition candidates. This atlas measures the short-wavelength continuum of the recovered sample directly.

## What would change the conclusion

1. **Probable · Large warm excesses are rare in this older sample.** A complete source list or a calibrated pixel re-extraction showing several strong warm excesses could change this. Improved cluster ages could move entire groups across the boundary.
2. **Inconclusive · The change with age.** A common selection at long wavelengths, resolved source identities and accretion spectra regardless of short-wave colour would test whether the apparent contrast survives.
3. **Inconclusive · Disk structure and composition.** Resolved imaging at 12–22 µm, longer-wavelength spectra and millimetre measurements could test for real outer material. The 5 µm cutoff prevents measurement of the 10 µm silicate feature. The 3.3 µm index does not distinguish the two old groups.

## External Handoff

- Gregory Mathews Ben, Jessy Jose and their co-authors are the first audience, since their clusters, candidates and figures made this sample possible.
- Steven Silverberg and Simon Murphy can judge whether the confirmed-system spectra and J0808's SPHEREx brightening fit the accretion picture.
- The SPHEREx Science Team can check the byte-range Level 2 extraction, dichroic pairing and synthetic WISE calibration against instrument knowledge we don't have.
- Provide [evidence.json](data/evidence.json), [results.csv](data/results.csv), the recovered 121-row table and the crowding flags, and ask whether a published source table changes the sample.
- This is a research lead for the maintainer. No one was contacted, and nothing has been submitted.

