# Journal — a star torn apart inside a DESI fiber

## Frozen protocol (25 December 2026, before any candidate was inspected)

**Quarry.** A line-emitting tidal disruption event (TDE) that DESI caught by
accident while a fiber was pointed at an ordinary galaxy, with the host still
contributing much of the light. That host-dominated corner is what's left
open: Hall et al. (2026, arXiv:2601.12611) matched DESI spectra to transients
already reported to TNS, and Yu et al. (2026, arXiv:2612.01044) inspected
only high-confidence classifier candidates whose template fit also agreed and
whose transient contribution reached 35%. A Type Ia search of DR1 galaxy
spectra (arXiv:2609.09661) likewise wasn't looking for these lines.

**Eligible sample.** Every spectrum in the DESI DR1 AGN/galaxy catalogue
(`agngal` v1.0, FastSpecFit line measurements) that is the primary coadd of
the main survey or of survey validation, lies at 0.01 ≤ z ≤ 0.45 (so Hα,
[O III] and the He II/Bowen complex all fall inside DESI), has `ZWARN = 0`,
and carries no secondary-target bit in any survey phase. The last cut keeps
the sample genuinely serendipitous, because secondary targets include
transient follow-up. Special and commissioning programs stay out. A galaxy
seen in both survey validation and the main survey contributes two epochs,
which is useful rather than a nuisance. Featureless TDEs are out of scope by
construction, and I'll say so in any claim.

**Catalogue screen.** This screen only has to be loose, since the deciding
measurements happen again on the spectrum pixels. With
SNR = flux × √ivar, a spectrum passes if any of these holds:

1. He II λ4686 SNR ≥ 4 and broad Hα or broad Hβ SNR ≥ 3;
2. He II λ4686 SNR ≥ 7 on its own;
3. broad Hα SNR ≥ 6 with σ ≥ 1200 km/s and [O III] λ5007 flux below the
   broad Hα flux (the hydrogen-only channel, with a weak narrow-line
   region).

**Pixel measurements.** For every spectrum that passes, plus the calibration
sets below, I'll retrieve the DR1 coadded spectrum and measure, in the rest
frame and against a local linear continuum from sidebands: the Bowen
N III λ4100 window, the N III λ4640 + He II λ4686 complex, broad Hβ and
Hα, the narrow [O III] λ5007 and [N II] λ6584 lines, the coronal
[Fe VII] λ6087 and [Fe X] λ6374 lines, and a blue-continuum ratio. Line
widths come from second moments of the continuum-subtracted windows. I won't
trust the catalogue's narrow He II Gaussian for anything beyond the screen,
because a TDE's He II is broad and that fit wasn't built for it.

**Calibration, before the hunt is ranked.** Three sets go through exactly
the pixel code above:

- the known DESI TDE 2022emf, observed seven days before its imaging
  discovery, with its identity withheld from the scoring code;
- real ASASSN-14li and AT2019qiz spectra from WISeREP, injected into real
  eligible DESI host spectra at a grid of transient-to-host light fractions,
  including fractions below the 35% that earlier work required;
- matched controls drawn at random from the eligible sample with a fixed
  seed, which set the false-positive rate of the pixel score.

If the code can't recover 2022emf and the injected events at plausible
fractions, the hunt stops there and the failure goes in `LOG.md`.

**Leads and reserved evidence.** Leads must show the He II/Bowen complex or
the hydrogen-only pattern on the pixels, broad Balmer emission, and narrow
[O III] that isn't dominant in the way an ordinary active nucleus requires.
I won't look at ZTF or WISE for any candidate until the ranked list of at
most five leads is frozen in a file. The deciding test is then ZTF DR24: a
nuclear flare has to rise and fade around the DESI date, because steady
light means an active nucleus rather than a disruption. WISE infrared
behaviour and any earlier or later DESI epoch of the same galaxy provide the
second check.

**Impostors.** The serious rivals are a Bowen fluorescence flare or
changing-look active nucleus, an ordinary broad-line active nucleus, a
supernova in the fiber, and a blended or mis-redshifted source. Any
surviving lead gets physical quantities (distance, black hole mass scale
from the host, line luminosities and widths, flare timescale) and a
probability under both nominal and skeptical priors. No PR for an
inconclusive run.

## Sample and a database trap (25 December 2026)

The eligible sample holds 6,435,196 spectra, mostly main-survey bright
(5,343,081). My first screen count came back at 2.5 million, which was
obviously wrong, and the reason is worth recording: Postgres sorts NaN
above every number, so a missing FastSpecFit broad-line fit passed any
signal-to-noise threshold I set. Excluding NaN explicitly — an
implementation fix, not a change to the frozen thresholds — leaves 22,226
spectra in the screen, of which 17,930 arrive through the hydrogen-only
clause and 4,238 through the He II clause. That's small enough to measure
every one on its pixels.

## Calibration changed the screen (25 December 2026)

The pixel code works, but the catalogue screen didn't, and the known events
are what showed it. DESI's spectrum of 2022emf scores 10.7 on its pixels and
passes the hydrogen lead cuts, yet FastSpecFit recorded no broad-line fit for
it at all, so none of my three frozen clauses would ever have retrieved it.
The same is true of 2021gje, whose lines are genuinely faint. What 2022emf
does show in the catalogue is strong Balmer emission with [O III] absent,
which is the signature you'd expect before a narrow-line region has had time
to form. So, before any hunt candidate was ranked, I added two clauses:
Hβ SNR ≥ 6 with Hα SNR ≥ 3 and [O III] flux exactly zero, and He II SNR ≥ 3
with Hβ SNR ≥ 3. The thresholds for leads didn't move.

Two other calibration lessons are in the code. Narrow cores have to be
masked out of the broad windows, because otherwise every star-forming galaxy
looks broad. Continuum sidebands have to be medians in tight windows, because
absorption in a wide sideband drags the continuum down and invents emission
in red galaxies. After those fixes, 2,000 random eligible controls give a
0.4% lead rate, while ASASSN-14li injected at 35% of the light is recovered
65% of the time and at 50% it's 89%. AT2019qiz is harder, as it should be,
since its real spectrum already contains its host and its lines are weaker.

## Independent review, and what it changed (26 December 2026)

A reviewer who didn't write any of this code called the window pipeline a
broad-line active-nucleus selector, and the numbers support that. The full
scan measured all 49,794 screened spectra and produced 6,593 window leads,
most of them quasars with negative helium flux. The controls were too few
and too unmatched to price that, the injections bypassed the catalogue
screen that had already lost a real event, and AT2019qiz recovery at low
light fractions is poor. Window widths are geometry rather than physics.

One thing did work. After fitting line profiles to 4,025 leads whose
[O III] wasn't dominant, the known 2022emf ranks third of 4,025 profile-fitted survivors on a
ranking built from those shapes. That's encouraging, but the rank is
retrospective and non-blind, because the screen clauses came from 2022emf
itself and I developed the shapes while looking at candidates.

Before any ZTF light curve gets opened, I'm amending the protocol. Leads
will come from model fits calibrated against labelled impostors — DESI
supernovae from the Transients Survey table, strong active nuclei, stars,
and the known events — with target-class priors included, because DESI
chose those targets from imaging taken before the spectrum existed. The
archival check will then run one frozen pipeline on the whole credible
short list plus matched controls, and it'll test whether ZTF shows the
brightness the spectrum demands on the actual exposure dates. Checking
only five objects chosen by a ranking I know is broken wouldn't be rigor.

## Correction after report review (26 December 2026)

The report reviewer showed that a 240-day ZTF median had hidden the short
flares of the top two leads. Rank 1 is the known Type Ia SN 2021aexj. Rank 2
flared at the DESI date and faded by about 0.7 green magnitudes in twelve
days, which favours an unreported supernova over a disruption. The report
now names the deciding objects, withdraws the unsupported rate claim, and
states that some leads had no ZTF coverage near DESI.

## Cleaned exposure-date test (26 December 2026)

`exposures.py` keeps the best-sampled clean ZTF source within two arcseconds
in each band and reports seven-, thirty-, pre-, post- and late-window
excesses around the actual DESI exposure span. Rank 1 shows a 0.64-mag green
excess within seven days, rank 2 shows 1.08 magnitudes, and known 2022emf
has no green point within seven days but a 0.84-mag excess within thirty.
Rank 4 has no green observation for 434 days before or 363 days after DESI,
so it remains untested rather than rejected. `dispositions.csv` now carries
the top forty leads with alerts, known classifications, coverage gaps, and
cleaned excesses.

## Archives (26 December 2026)

SDSS, LAMOST, Gaia DR4, WISE, Legacy, HEASARC, radio surveys, SIMBAD, NED,
TNS, ALeRCE and Lasair were checked for the top objects, with coverage gaps
kept separate from non-detections. Rank 6 is a mis-redshifted high-redshift
quasar, ranks 9 and 11 were variable active nuclei before DESI, and rank 13
is AT2021txg. Rank 2 is control-like in every archive, including a real XMM
constraint five months after DESI, so its fast fade remains the deciding
evidence against a disruption.

## Five-model review, and the boundary it forced (26 December 2026)

The review's central complaint was right, and it wasn't subtle. The report
claimed a defended set of the top forty plus every strong flare, then quoted
51 green thirty-day flares from a table that holds 58 of 864 usable, with 62
of 675 in the seven-day window and 85 in either green window. The 51 only
covered ranks through 1,000, while `exposures.csv` reaches rank 1,210.
Fifty-three of the thirty-day flares sit outside the top forty, and I hadn't
adjudicated them. `ledger.py` now builds 124 rows from the top forty and
every flare of at least 0.4 magnitudes in any band, and 94 of those rows say
`untested`. A large baseline scatter or activity before DESI goes in the
reason as context, because nobody checked those objects individually and
context isn't a rejection.

Two review numbers didn't reproduce, so the report uses definitions I can
state. I couldn't find 13 to 15 quiet-baseline flares under an obvious cut:
eleven green thirty-day flares have a baseline scatter no larger than 0.20
magnitudes, nine of them outside the top forty, and rank 283 remains the
clearest case. The suggested rank 2 colour of g−r about +0.19 also didn't
follow from the cached points. The same-night observed colour is
+0.45 ± 0.12 against a host baseline of +0.86, which leaves +0.11 ± 0.23
after host subtraction. That colour can't separate a supernova from a
disruption, so the rapid decline carries the argument and the object stays
unclassified.

Fixing `classify.py` removed the other leg of the old rank 2 argument. Its
best Type Ia template had been 2021aexj with a scale of −0.79, which means
the code matched an inverted supernova and called it a match. The fit now
pins the scale at zero rather than letting it go negative, and it leaves one
out by target rather than by the hardcoded name `2022emf`. After those fixes
a disruption template wins for 31 of the top forty, including known
supernovae measured at a wrong catalogue redshift. Template ranking in the
pipeline frame isn't evidence about physical class here, and the report no
longer treats it as any.

## Redshifts for the two known supernovae (26 December 2026)

SN Ia 2021aexj has four redshifts in play and only one of them is DESI's.
DESI gives 0.020, which is wrong. Zhuang et al.'s machine-readable Table 2
lists this target as Ia-pec with a TNS redshift of 0.047,
Davison et al. recover 0.051 from the DESI spectrum, and
the DESI Transients Survey table carries 0.0589. The first draft quoted
0.059 as the true value and put a LAMOST/Hectospec host redshift of 0.045 in
`archives.csv`, but I couldn't retrieve a source for that host measurement
during this revision, and the DESI spectrum itself doesn't show narrow host
lines I can measure through the supernova. The figure therefore plots the
spectrum at the TNS value of 0.047 and says so, while `impostors.py` uses the
same value for the template. Nothing in the conclusion turns on the spread
between 0.047 and 0.059, because every one of those values makes the
catalogue frame wrong.

SN Ib/c 2021too is cleaner. DESI gives z=0.367, the Transients Survey table
gives 0.0344, and Hall et al. show the object among their Type Ib/c spectra
near z=0.034. The host settles it without either catalogue, since narrow
[O II], Hβ, both [O III] lines, Hα, [N II] and [S II] in the DESI spectrum
itself agree on z=0.0349. The old figure plotted that spectrum in the
catalogue frame, which hid those lines and made the line markers meaningless.
Spectra now sit in the best available rest frame, with the pipeline redshift
in the title wherever the two differ.

## Measurement traps the code still carries (26 December 2026)

Several bugs got fixed and several got documented, because changing the
measurement would have meant rerunning a search whose boundary is already
the problem.

The pixel Hα and Hβ fluxes no longer overwrite FastSpecFit. Callers merged a
catalogue row with the pixel dictionary, and both sides owned `halpha_flux`
and `hbeta_flux`, so catalogue fluxes vanished beside their own catalogue
inverse variances in `hunt.py`, `impostors.py` and `completeness.py`. Pixel
fluxes now carry a `_pixel_flux` suffix, and a test pins that down.

The Hβ sideband stays, with its cost stated. Both the He II and [O III]
continua use 4800–4840 Angstrom, which sits inside the blue wing of broad
Hβ, so a strong broad Hβ lifts the fitted continuum and pushes the other
two lines down. Among 4,025 profile-fitted leads, 3,282 have a negative
`heii_snr` and 52 have a negative `oiii_snr`, reaching −7.8. Negative
[O III] helped leads pass a cut that was supposed to mean weak forbidden
lines, which is worth remembering before anyone reuses these windows.

Rest-frame fluxes carry a quiet 1+z factor. The code divides wavelengths by
1+z and leaves the observed flux density alone, so an integrated pixel line
flux comes out smaller than the observed line flux by 1+z, or as much as 45%
at the top of the sample. Errors scale the same way, so signal-to-noise
ratios, scores and ratios at one redshift don't move. Absolute pixel fluxes
shouldn't travel across redshift without restoring the factor.

Profile fits sit on their bounds far too often to read literally. Centres can
wander ±60 Angstrom in `vet.py`, and 3,312 of 4,025 He II offsets and 1,294
Hβ offsets land within 1% of that bound, because two broad Gaussians in one
region happily swap jobs. The Hα offset hits its bound only 11 times, but
rank 1 is one of them. `shortlist.py` has a related trap in the ranking
itself, since a negative `core_wing` earns the clipped maximum bonus: eight
leads have a negative ratio, twelve reach the +6 clip, and ranks 7, 12 and 19
all benefited from a wing measurement that doesn't mean a smooth broad line.
Sixteen more have no ratio at all.

Timing has its own limits. Coadds in `exposures.csv` span as much as 342
days, 103 of them join several nights, and the windows run from the first
exposure minus the window to the last plus the window, so a thirty-day test
around a long coadd isn't a thirty-day test. Each band now records whether
it was usable, missing a baseline, missing a near-epoch observation, or
missing a clean source altogether. One cached light curve per target also
means a galaxy with coadds in two survey phases keeps only its
highest-ranked epoch in that table, which the code now says out loud.

## Priority check (26 December 2026)

Hall et al. classified the labelled events this report uses as controls, and
Zhuang et al. and Davison et al. both recovered 2021aexj before I ranked it
first, so there's no discovery claim to protect here. Yu et al.'s December
2026 classifier paper reports one newly classified disruption, but that
object comes from later DESI data rather than this DR1 sample, and Clark et
al.'s coronal-line search covers the Early Data Release. I checked the
Transients Survey table by target for every profile-fitted lead, and the
only matches are ranks 1, 3 and 18. The frozen protocol above describes Yu
et al.'s inspection thresholds more confidently than their paper supports, so
read that paragraph as what I believed on 25 December rather than as a
summary of their method.

## Can the flares that were left open survive an independent check?

29 December 2026. This follow-up starts from the published ledger, with all its verdicts and windows known. The original survey and ranking are not blind. I have not inspected fresh photometry or spectra for the follow-up. The question is whether a black hole tearing a star apart is needed to explain any of the neglected brightening events. A month of disruption light can double an unresolved galaxy’s brightness. Noise and ordinary activity in its nucleus can imitate a single bright night. A persistent nuclear spectrum years before DESI, multiple similar seasons or a measured off-center flare could change which events deserve spectroscopic follow-up.

1. Keep all 124 original rows and their verdicts. Cross-check the nine untested green flares with quiet baselines (30-day excess ≥0.40 mag and distant scatter ≤0.20 mag), plus both previously unclassified flares 2 and 8. The positive check is 2022emf. The rivals include SN 2021aexj and SN 2021too, the known active nuclei 9 and 11 and the original comparison windows. The known supernova at rank 18 peaked long before its spectrum. Do not force its peak into the simultaneous sample.
2. Compare the DESI date with separate seasons of the same source, taking one vote per night, separating filters, field IDs and observations from a single exposure. A repeat requires ≥3 nights in a 60-day interval, at least 400 days away, with median brightening as large as the original green gate. Also test using the pre-event baseline alone. Report weak and sparse cases. Repeated activity challenges a one-off interpretation but cannot exclude a disruption in an active galaxy.
3. Look for an independent earlier optical spectrum with persistent broad lines. Check image-level localization and difference flux on the originally highlighted rank 283 and any promising survivors, with the known disruption and off-center or variable objects as controls. Keep competing explanations on the table if localization, color or classification remains weak. Do not count a forced measurement of ZTF photons as an independent telescope. No population limit, no automatic promotion and no re-use of these tests to tune a search score.

### A falsification test for the fast flare

The two Sloan spectra of rank 283 and the other archives are now open. Rank 2 looks more promising for an identification. Its green light fell quickly, its DESI spectrum has broad troughs and the original same-redshift comparison did not identify it. I have seen the catalog redshift, the 13-day decline, the initial difference fluxes and the target spectra. No fresh comparison with the public SNID 2.0 library has been scored. Another analyst has been asked for a separate blind spectral interpretation.

Retrospectively test the possibility that a wrong recession speed defeated the earlier comparison. Scan z = 0.01–0.45. Remove smooth color and compare the blue features (observed 3800–6250 Å) of the library and DESI at positive scale. Ask whether the same template, phase, wavelength shift and sign then predict the red features (6350–8350 Å) without retuning. Check whole-spectrum agreement separately. Require at least three distinct supernovae of the same broad family to agree within 0.015 in z, positive red transfer and stronger transfer than in the known disruption and both active nuclei before even suggesting a type. Check fixed DESI redshift too. Show both labelled supernovae including the weak late one. Do not turn a template rank into odds or call this blind. Check consistency with the implied absolute brightness and rate of fading. A result without secure independent host lines stays tentative.

### Calibration outside the worked examples

The blue-side search matched rank 2 to many Type Ia spectra near z = 0.14. A separate analyst, initially blind to the DESI redshift and the photometry, also chose Type Ia near +9 d. Both read the same spectrum. Now test transfer to other objects using the same library, phase and blue-to-red procedure. These cuts are chosen after seeing ranks 1, 2, 3, 8, 9, 11 and 18. They are a retrospective specificity test.

Use all remaining 117 disposition rows as a stress sample, not known negatives. For a positive comparison take every named SN in the 264-row Zhuang et al. Table 2 with an Ia-family template, except rank 1 and repeat IDs. These were already selected for a spectrum resembling a supernova, so their recovery is not completeness. Count a coherent Ia match if the best blue template and at least four of the five best *different objects* are Ia, the top five have a redshift range ≤0.03, median blue and red correlations both exceed 0.70, median red improvement over zero is positive and at least three objects give positive improvement. Report the full metrics, including failures. Compare the best non-Ia and the best fixed-catalog-redshift fit. Keep the red-side prediction separate from searching the whole spectrum. Do not use this exercise to estimate a discovery probability.

## Review results

29 December 2026. The original ledger, failures and [figure](https://github.com/EricHe98/astronomy-research/blob/a769a498f4cbee58b34672851f559ccf18e35f3c/negative-results/desi-tde/figure.png) remain the record of the first search. Its “untested” labels describe that date. The checks below extend the evidence without overwriting a disposition. Ranks 2 and 8 were already singled out. A match in either is **retrospective**.

### Can the blue spectrum predict the red spectrum?

[460c502](https://github.com/EricHe98/astronomy-research/commit/460c502) records the repeat and earlier-spectrum checks. After seeing the archival inputs, [e054e3c](https://github.com/EricHe98/astronomy-research/commit/e054e3c) specified blue-to-red transfer before searching the library. [5b5d8d0](https://github.com/EricHe98/astronomy-research/commit/5b5d8d0) specifies the cuts after inspecting seven examples and before the 117 other ledger spectra and 59 comparison objects. No existing match can validate a cut chosen with it in view.

The first procedure median-bins unmasked DESI pixels with positive inverse variance onto Δln λ = ln(4)/1024. It requires >90% coverage, interpolates missing bins and estimates the continuum separately in each arm. The pattern is the difference of two Gaussian smoothings (2 and 25 bins), divided by a local continuum with a floor. Compare against the similarly filtered [Blondin & Tonry library](https://people.lam.fr/blondin.stephane/software/snid/), requiring ≥95% span per interval. These are cosine similarities, distinct from SNID rlap. Only the highest blue correlation per template object survives. For a nonnegative blue regression amplitude a, red data y and red template t, the transfer statistic is 1 − ‖y − at‖²/‖y‖². The independent red continuum uses no blue pixels. The coverage condition uses the template span on both sides. No correction for searching over template, phase or redshift is implicit.

- The five best matches for rank 2 are SN 2008C, 1992A, 2002er, 2004eo and 2003cg. Gains range from 0.096 to 0.716, despite similar correlations. At the nearest grid step to the catalogue redshift even the best combined match is a galaxy with red correlation 0.002. The same procedure finds the known SN Ia at rank 1 near 0.044 (literature 0.047–0.0589), the late SN at 18 fails the transfer test and the disruption at 3 has median red correlation 0.407. Ranks 9 and 11 give 0.277 and 0.218.
- Of 264 rows in [Zhuang et al. Table 2](https://doi.org/10.3847/1538-4357/ae7083/data1), use each unique TARGETID with a name beginning “SN” and Ia-family best template, excluding rank 1. All 19 passing standards agree with their tabulated TNS redshifts to within 0.012. Forty fail. These are spectral matches selected in advance by other authors. The 117 other ledger entries are a stress sample with unknown labels. Zero other passes estimates neither false-alarm probability nor purity.

### A second reduction and its strongest objections

The second analyst knew supernovae were being tested. For rank 2 the analyst picked a normal Type Ia near z = 0.139 at +9 rest days before seeing the redshift, date, photometry, catalogue labels or the other fit. The later comparison and its cuts were open. These tests share the original spectrum. The archived replay uses inverse-variance summaries at Δln λ = 0.0005, then Δln λ = 0.002 bins. The weighted 3800–9250 Å fit masks sky regions, subtracts a smooth continuum, and includes a 3.5% fractional floor. It compares the Hsiao v3 and [Nugent sequences](https://c3.lbl.gov/nugent/nugent_templates.html) with positive-scale fits and free emission-line mixtures. With an entirely separate continuum in each interval, fitting Hsiao on 3800–5950 Å accounts for 76% of the signal around the proposed silicon line (6610–7420 Å). The chosen window is retrospective. At z = 0.139 no individual narrow emission line in the host check gains four χ² units. A late host spectrum remains critical.

**Could Gaia21fum be a foreground binary?** An unrestricted zero-redshift line mixture gets a better score (0.736) than the low-redshift stripped sequence (0.678). It fits 31 strengths, chooses the velocity boundary and assigns a broad peak to Paschen 10 with much weaker adjacent lines. Direct local continuum fits give P9/P10 = 0.24–0.36 and P8/P10 = 0.08–0.17. Requiring P9 ≥ P10 ≥ P11 ≥ P12 reduces the score to 0.581. Even known SN 2021too scores 0.761 with free foreground lines. These are model sensitivities, with atmospheric bands, optical depth and line reversals a concern. Resolving a different recurrent variable at the position would undermine this interpretation.

**Could it instead be a distant active nucleus?** A free positive H, He and N emission model gives 0.666 at z = 0.372. Removing the neighborhood of its supposed Hα and everything above 8100 Å leaves 0.219 at that redshift. Even the known comparison SN mimics z = 0.366. Narrow [O II], Hβ, [O III] and Hα arise near z = 0.039 in Gaia21fum. At these redshifts, broad structure near oxygen and calcium coincides between the objects. Removing the reddest blends still gives correlation 0.675 below 6200 Å. Different blends imply different velocities. Neither a shared ejecta speed nor a secure elemental identification follows. Five narrow lines fix the galaxy's redshift, not the transient's distance by themselves.

Gaia21fum faded from G ≈ 18.57 to 19.00 in 18 days. At the time of DESI, at least 67 rest days had elapsed at the low redshift. A nominal 44-day template is too early. Restricting explosion ages to ≥67.16 days leaves the stripped fit nearly unchanged. Normal II-P and II-L models explain about 38%. Type IIb is plausible (SN 1993J wins over both arms). Gaia's low-resolution alert spectra cannot settle this. The exploratory shape comparison recovered only 2/5 CV and 1/5 Type II controls. Neither BP/RP nor an alert classifier established a subtype.

### Independent light curves and earlier spectra

Measure fixed-position difference flux with the public ZTF PSF and a plane in 13×13 pixels. Reject missing pairs, edge/fill patches and fewer than 12 of 24 usable blank fits. Subtract the blank median. Use the largest of the fit error, robust blank scatter, image depth converted to a one-sigma scale and a calibration term. For rank 2 in i, replace the blank centring by 131 nearby comparison sources and apply their robust scatter as another floor. In nine field 476 images these sources have reference magnitudes 18.4–20.35, ≥20 good catalogue points and χ² below 2.5. The shallowest suspicious point has seeing 3.99″, 18.8 µJy field scatter and 22.0 µJy adopted error. The i check was added after the excursion was noticed.

341 main frames were selected. Three products were unavailable and three rank 283 stamps were filled. Keep all 335 measurements, including negative ones. In g and r the normal window is −65 to +65 days around DESI. For dense ranks 9 and 18 use the deepest good image per band/night within 35 days of the event centre (−96 days for 18). Positions use a ±2″ local profile search with nonnegative frame amplitudes within ±30 days and one average score per night. Fitted offsets are 0.09″ (rank 2), 0.29″ (8), 0.19″ (283). Known active nuclei reach 0.32″ and the known SN Ia sits 0.08″ from its fibre. A 0.32″ systematic scale dominates several small night-jackknife errors. There is no secure separation from the galaxy centres.

Rank 2 synthetic photon-counting g/r/i fluxes use the public [P48 response curves](https://sncosmo.readthedocs.io/en/stable/bandpass-list.html) without an extra atmospheric correction. The phase and redshift come from spectroscopy. The scale uncertainty is common to all predictions, so add its outer product to the covariance of the other 27 points. This score assumes one spectral sequence. Its intrinsic dispersion is unknown. The g measurement on day +16 is 1.0 ± 2.4 versus 7.2 ± 0.6 µJy. The r residuals on days +4 and +55 also reach about two error scales. The point at +3 days in i gives 1.6 after the forced fit. These are genuine residuals.

As a competing flare model, fit a constant-temperature continuum (7000–50,000 K), peak between day −24 and 0, exponential rise and either exponential decay or (1 + t/τ)⁻⁵ᐟ³. All models refit a common brightness. Allowing 0 / 3 / 6 µJy of shared offset per band gives costs of 36.6 / 35.7 / 35.3 for the Ia sequence, 47.4 / 45.4 / 43.3 for power-law decay and 54.2 / 47.0 / 42.0 for exponential decay. The last floor exceeds the errors of many frames. This is a sensitivity range, not a measurement of the reference error. The model family does not cover all disruptions or engines.

**Repeat activity.** The 267 object light curves yield 51,572 nightly summaries. Use the most nights per filter and break ties by separation then ID. Ranks 24, 35, 38 and 39 have no qualifying green series, and 14 lacks a usable repeat comparison. Require ten nights for the distant baseline. On each observed night at least 400 days away, compare the next 60 days including that night against the distant median. A 0.4 mag excess on the window median triggers at 50/119 (≥3 nights), 39/117 (≥5), or 62/118 using only earlier baselines. Accepting any field gives 55 triggers. Among the nine quiet-baseline green targets outside the first forty, 276, 575, 671 and 916 repeat. Ranks 283, 378, 739, 869 and 968 do not.

These detections are subject to threshold selection. Rank 2 passes with four catalogue nights (0.458 mag) but drops to 0.224 with five required. A further 10 forced green measurements in that season have no individual point above 2.05 error scales, with an inverse-variance mean +2.47 ± 1.09 µJy before shared errors. The apparent red repeat of known SN 2021too gives +1.82 ± 1.82 over 13 frames. Neither verifies a second event. Every forced measurement, failed image and alternative term is available in the replay tables.

**Older data.** SPARCL returned 19 earlier Sloan spectra of 17 objects within 1″ and more than a year before DESI. Three are among the nine. For 276 and 378 the mean broad-wing excess was already 60% and 24%. For 283, interpolate the local continuum between 6380–6430 and 6770–6830 Å. Average the fractional excess on 6460–6520 and 6610–6670 Å. March 11 and 27, 2003 give 14.4% and 19.8% against 16.8% in 2022. Wider anchors give 18.6%, 18.8% and 24.6%. This comparison checks prior broad emission, not constant line luminosity. Fibre sizes and calibrations differ. A disruption in an already active galaxy remains possible.

### Priority and attribution

- Checked the two DESI TARGETIDs, coordinates and aliases, including SDSS J134656.92+021110.8, Gaia21fum, AT2021agxx and ZTF22aaaeohh. The rank 2 TNS 15″ export was empty, as were the nearby ALeRCE and VSX searches. The Gaia alert list has Gaia21fum 0.45″ from rank 8 and no event within 10″ of rank 2. [Gaia](https://gsaweb.ast.cam.ac.uk/alerts/alert/Gaia21fum/) calls it a candidate SN, class unknown. [Lasair](https://lasair-ztf.lsst.ac.uk/objects/ZTF22aaaeohh/) associates the alert. [Rochester](https://www.rochesterastronomy.org/sn2021/snname.html) cites Gaia for the conflicting CV label. ALeRCE had already ranked a supernova first. See [KiDS DR5](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=II/383) and the ESO catalogue for the host photo-z estimates.
- Neither is in the 198-row [Hall final classification table](https://doi.org/10.5281/zenodo.18234629). The archive **does** list 39627782564610090_20220307.csv among the input spectra. That local observing night is 8 March UTC. Neither ID occurs in [Zhuang Table 2](https://doi.org/10.3847/1538-4357/ae7083/data1), which omits ambiguous matches. The [Yu et al. deposit](https://doi.org/10.5281/zenodo.24619815) has models and figure data, no complete per-object ledger. Absence there cannot establish priority.
- The DESI transient/supernova sweep for 28 November–29 December found 36 arXiv records, 252 Zenodo records and 578 OpenAlex results, including [CoNNTACT](https://arxiv.org/abs/2612.01044). Searches of returned metadata are incomplete by construction. SIMBAD queries failed and direct TNS classification history for Gaia21fum was inaccessible. The record could already contain an equivalent classification. **Priority unresolved.** No external submission.
