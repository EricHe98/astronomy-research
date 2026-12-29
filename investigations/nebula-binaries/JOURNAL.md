# Binary orbits inside planetary nebulae · decisions before testing

## 27 December 2026 · frozen before downloading any outcome table or epoch

The maintainer commissioned this quest directly, with its archive, benchmarks and
checks spelled out. That commission is the approval the charter asks for, so I
haven't re-pitched it. The commission also named several objects and quoted
inclinations for some of them (NGC 3132, WeBo 1, Hen 2-187, Fr 2-2, Fr 2-15,
M 3-4), which means the analyst isn't blind and this report won't pretend
otherwise. Only the solvers are blind: no period, inclination or identity from
the commission or the literature gets passed to a fitting routine, and every
object in the sample goes through the same code. At this point I've read the
charter, the VizieR column headers and Gaia's DR4 table schema and epoch
documentation. No science rows have been downloaded.

The question is physical. A dying star throws off a glowing shell, and a
companion can shape that shell into rings and lobes. Gaia DR4 may now resolve
the companion's orbit in three dimensions, which lets us ask whether the orbit
and the nebula share a plane. Part A tests DR4's published orbits against the
raw epochs. Part B looks for short-period eclipses or irradiation that no
catalogue has listed yet. The two parts have separate denominators and separate
claims, and a null in either one stays in the report.

### Frozen sample

The parent sample is the union, by Gaia EDR3 identifier, of Chornay & Walton
(2021, VizieR `J/A+A/656/A110/tablea1`) with `Rel >= 0.5` and
González-Santamaría et al. (2021, `J/A+A/656/A51/tablea1`) Groups A and B.
Nothing else filters it. In particular I won't cut on RUWE, excess noise,
magnitude, colour or nebula status, because several of those are outcomes or
close cousins of outcomes. Where the two catalogues disagree on a name for one
identifier, both names stay in the ledger. If one nebula appears under two
different EDR3 identifiers, both sources stay too, flagged as a disputed
counterpart rather than quietly resolved.

I'll map EDR3 to DR4 through `gaiadr4.dr3_neighbourhood`, taking the unique
`probable_match`. Sources with no probable match, or with more than one, remain
in the denominator as unmatched. I won't rescue them with a cone search, since a
rescue rule chosen after seeing which stars failed would bias the census. The
one exception is identity auditing, described below, and audited neighbours
never enter the denominator.

Identity matters more here than in most Gaia work. A catalogue "central star"
can be the hot ionizing white dwarf, a bright resolved companion, or a blend
that Gaia never separated, and the companion-mass arithmetic flips depending on
which star is moving. So for every source with any DR4 orbit, acceleration or
eclipsing solution, plus both named NGC 3132 sources
(`5420219732228461184`, HD 87892, and `5420219732233481472`, the faint ionizing
star), I'll list every DR4 neighbour within 10 arcsec with its magnitude,
colour, parallax and proper motion. Each hit then gets a recorded identity —
ionizing star, probable ionizing star, resolved companion, or unresolved blend —
with the reasoning in the ledger. Colour alone won't settle it, because
extinction and nebular contamination both redden a hot star.

### Stage 1 · calibration, before the hunt

The benchmarks are LoTr 5, MPA J1508-6455 and LoTr 1, the known long-period
binary central stars whose periods come from ground-based spectroscopy. If a
benchmark isn't in the frozen union it joins a calibration-only set and never
enters the census. Calibration queries touch the benchmarks only. Recovery
means a DR4 main-table period, or a blind raw-epoch refit period, within 10% of
the published value, with harmonics reported as misses rather than successes. A
missed benchmark doesn't cancel the hunt, but it does block us from reading
absence of an orbit as absence of a companion, and it caps how much weight the
same kind of solution can carry elsewhere.

Synthetic injections run on real cadences in both parts. For astrometry I'll
inject Keplerian photocentre motion into the benchmarks' actual transit times,
scan angles and errors, across periods from a few hundred days to beyond the
DR4 baseline and a range of amplitudes and inclinations, then measure recovery
of period and inclination. For photometry I'll inject irradiated sinusoids and
narrow eclipses into real Gaia cadences drawn deterministically from the sample.
Narrow eclipses are where a sinusoidal search is weakest, so the injection grid
has to show that weakness instead of hiding it.

### Part A · DR4 orbits, refit from raw epochs

The primary tables are `nss_two_body_orbit`, `nss_acceleration_astro`,
`nss_non_linear_spectro`, `nss_multiple_orbits`, `vari_eclipsing_binary`,
`vari_compact_companion`, `vari_classifier_result` and
`vari_classifier_feature`. I'll also query `nss_masses`, `nss_resolved_pair`,
`nss_vim_fl` and the `_supp` supplementary tables, but those are sensitivity
material only. A supplementary solution can't promote a star into the headline
census. Catalogue absence means Gaia published no solution, never that the star
is single.

Novelty gets decided against Gaia DR3 (`nss_two_body_orbit` and
`vari_eclipsing_binary`), David Jones's binary central-star catalogue, and the
literature. Each hit lands in one of three bins: known binary with a known
period, known binary with a new period, or no prior binary evidence found. The
third bin is a statement about our search, not about the sky, and it loses its
novelty wording if priority can't be resolved. Gaia's pipeline extracted these
orbits and the report will say so wherever that's true. Our contribution starts
at validation.

Every main-table astrometric orbit gets refit from raw `epoch_astrometry`,
whether or not its catalogue diagnostics look pretty. The reduction takes transit
medians of CCDs Gaia used (`used_by_agis_al`), with the published centroid
errors. Those errors exclude the single-star source excess noise, which is what
we want when the model itself contains an orbit. The fit carries five
astrometric offsets plus a Keplerian orbit, with Thiele-Innes constants solved
linearly and period, eccentricity and periastron time searched nonlinearly.
I'll run it blind from a circular periodogram and again from the catalogue
solution, and report both, because agreement between them is evidence and
disagreement is more interesting evidence.

Three failure modes get explicit tests. Scanning-law and parallax aliases show
up as rival periodogram peaks, so I'll record the strongest rival and the
profile of chi-squared against period, with 182.6, 365.25 and the precession
scale marked. Parallax-orbit degeneracy bites hardest when the parallax is
small and the orbit is large, so I'll refit with the parallax free, fixed at the
catalogue value and fixed at zero, and report how much the orbit moves.
Nebular contamination and crowding get checked through `gof`, `ruwe`,
`ipd_frac_multi_peak`, image-parameter harmonic amplitude, neighbour distance
and nebula angular radius. A high multi-peak fraction doesn't kill an orbit by
itself, but an orbit that only exists in a crowded, multi-peak source won't
carry a headline claim.

An orbit survives Stage 3 only if the blind or catalogue-seeded raw refit
recovers a consistent period and inclination, the orbit improves the fit over
five parameters by a margin the injections say noise doesn't produce, and no
alias or degeneracy test offers an equally good explanation. Accelerations
without a closed orbit stay accelerations. They can't contribute inclinations,
masses or alignment points.

### Companion masses and nebula alignment

The astrometric observable is photocentre motion, not the motion of either star.
With mass ratio q, G-band flux ratio l, photocentre semimajor axis in AU and
period in years, the constraint is
`a_phot^3 / P^2 = M_total * |q/(1+q) - l/(1+l)|^3`. Assuming a dark companion
when the companion actually contributes light understates its mass, so I won't
do it by default. Each surviving orbit gets a mass bound as a function of l,
with l constrained where possible by Gaia colours, 2MASS and CatWISE/AllWISE.
Infrared fluxes in a planetary nebula often belong to the nebula, so WISE can
bound a cool companion but rarely prove one. The assumed central-star mass
range and the identity of the moving source will be stated per object, and where
the moving source is a resolved companion the roles reverse. Uncertainties come
from resampling the raw transits, which keeps the correlations among
semimajor axis, parallax and period that formal errors throw away.

Alignment compares the orbital inclination with published morpho-kinematic
nebula inclinations for the same objects. Conventions are the trap here, since
SHAPE-style models and Gaia don't always measure inclination from the same
direction. I'll quote each paper's definition, convert everything to Gaia's
convention (0 degrees face-on, 90 edge-on), fold the orbital inclination into
0–90 degrees because a nebula can't tell i from 180-i, and show the conversion
in the table. The pre-declared statistic is the mean absolute difference between
folded orbital and nebula inclinations, tested against isotropic orbital
orientations by Monte Carlo, with measurement errors included. Fewer than four
usable pairs means no headline p-value, just the pairs themselves. Selection
effects get stated plainly either way: astrometry and spectroscopy don't favour
the same inclinations, and nebulae with published kinematic models aren't a
random draw.

### Part B · uncataloged short periods in raw epoch photometry

The discovery set is the frozen sample minus anything already in DR4 or DR3
`vari_eclipsing_binary`, minus Jones's catalogue matched by identifier, name or
position, and minus sources whose identity audit shows the Gaia source isn't
the nebula's star at all. Known benchmarks for this part come from the excluded
set itself: the same search, run on catalogued eclipsing central stars, has to
recover their periods at a stated rate before we trust it on the rest.

The search uses G-band epoch photometry with at least five CCDs per visit and
positive flux and error. I won't clip excursions, because the excursions are
sometimes the eclipses. Eligible sources need at least 40 visits. The statistic
is a floating-mean Lomb-Scargle periodogram over 0.1 to 20 days, oversampled
at least five times per peak, after removing a linear trend so slow wind
variability doesn't leak into the short-period band. Frequencies within five
resolution elements of Gaia's six-hour spin harmonics (4, 8, 12... per day, the
`0.25/n` day periods) are masked before any peak is chosen, and peaks are
refined with a two-harmonic fit.

False-positive calibration uses sign flips at the level of observing groups
separated by more than a day, which preserves the cadence and the noise
structure inside a group. Every searched source gets 32 flips of the full
masked search. A source gets nominated when its masked power reaches 0.20 and
no flip matches it, and I'll follow up at most the 25 strongest nominations,
ranked by power, with ties broken by source identifier. Before calling anything
new I'll check Gaia's own `vari_classifier_feature` frequencies and
`vari_compact_companion`, since a period Gaia's classifier already found isn't
ours to announce, even if no eclipsing-binary row exists.

Nomination isn't discovery. Each nominated period gets tested in independent
photometry — ZTF DR24 first, then ASAS-SN and TESS where coverage allows, with
ATLAS only if access doesn't need an account we don't have. The test fixes the
Gaia period and waveform and asks whether the independent data carry that
waveform in phase, with a positive amplitude per filter. A free-phase amplitude
that happens to be large doesn't count, because free phase at a fixed period
still finds something in red noise. I'll also check nearby stars in the same
independent data, since nebular background and a variable neighbour inside a
ground-based aperture imitate a central-star period very well. Only a
phase-coherent independent recovery promotes a candidate, and the number of
nominations tested stays attached to any claim.

### Orthogonal checks, priority and the PR gate

For the top surviving candidates in each part, at most five per part, I'll look
for independent spectra and velocities in DESI, SDSS, LAMOST and ESO archives,
plus Gaia's own epoch radial velocities where they exist. Gaia velocities share
the spacecraft but not the astrometric photons, so they're a weaker check than a
ground-based spectrum and the report will rank them that way. An archival check
that can't change the conclusion shrinks to one line here.

Priority searches cover arXiv, Zenodo, OpenAlex, VizieR, SIMBAD and VSX by name,
aliases, coordinates and Gaia identifiers, including the last 30 days of
preprints. DR4 is new enough that somebody else may have run this exact
crossmatch already, and finding that would change the framing, not the data. If
a key paper or table can't be retrieved, priority stays unresolved and the
novelty claim comes out.

Claims use Established, Probable, Suggestive and Inconclusive, backed by
chi-squared differences, empirical null distributions and injection recovery
rather than invented odds. The science PR opens only if a candidate survives
Stage 3. If nothing survives, the sweep gets its `LOG.md` row and, if the null
is worth preserving in full, a maintainer-directed archival report under
`negative-results/` instead of an investigation dressed up as one.

Committed data comes verbatim from the committed scripts, gzipped where it's
large, under 10 MB in total, with identifiers kept as text, nullable integers
for bitmasks, valid JSON and deterministic sort keys ending in `source_id`.
`python3 verify.py` has to pass in a clean clone with no cache and no network,
and I'll run `git diff --check` before opening anything. Amendments to this
section get appended below with their date and reason. The frozen text above
doesn't get edited.

### Amendment 1 · 27 December 2026, after the sample build, before any outcome

The union came out at 2,389 sources, and 83 of them have no probable DR4 match.
Thirty-nine of those 83 still carry their EDR3 identifier in
`dr3_neighbourhood`, just without the probable flag, usually because the
source moved or split. The frozen primary sample stays at the 2,306 probable
matches. I'll query the 39 same-identifier sources as a labelled sensitivity
set and report anything found there separately, so a reader can see what the
strict mapping cost us. Nothing from that set can join the headline census,
the alignment test or Part B.

### Amendment 2 · 27 December 2026, from the DR4 documentation

Reading the processing chapters changed two frozen choices, and I'm recording
both before the supplementary tables or the full epoch set are in hand. An
inverted epoch-flag filter lost mainly bright sources from the main
non-single-star tables, so Gaia's documentation says the `_supp` astrometric
solutions supersede the corresponding main-table ones. Treating a corrected
solution as mere sensitivity material would publish a known-wrong orbit. The
census therefore takes main plus supplementary, with supplementary winning
where both exist, and the ledger marks which table each solution came from so
the main-only count stays visible. Separately, the DPAC strongly recommends
avoiding SM centroids because their errors are significantly underestimated,
so transit medians will use AF1–AF9 only. I'll also read `gof` as what it is,
the Gaussianized chi-squared F2 near zero for a good fit, rather than a
reduced chi-squared.

The same chapters cap what any of these orbits can mean. `OrbitalPoorlyConstrained`
solutions are described as a bonus sample of which a significant portion may
simply be noise, scanning-law cycles near 63 days and one year produce
spurious solutions, and the photocentre defines the semimajor axis. Our raw
refits and alias tests were designed for exactly these failure modes, but the
labels will travel with every orbit in the tables.

### Amendment 3 · 27 December 2026, before the screen finished

The registration required phase-coherent independent recovery but didn't put a
number on it, so I'm fixing one now, before the screen has produced a single
nomination. Promotion needs a fixed-period, fixed-phase amplitude at least
four grouped standard errors above zero in an independent series, and that
amplitude has to beat every neighbouring control star tested the same way in
the same archive. IRSA's ZTF endpoint has been returning proxy errors and empty
bodies, while ASAS-SN V3 answers reliably and covers both hemispheres, so
ASAS-SN becomes the primary independent test and ZTF gets attempted for each
nomination with the failure recorded if it doesn't answer. TESS comes in for
anything ASAS-SN can't reach.

## 27–28 December 2026 · what the stages found

Stage 1 set the tone. LoTr 5 recovered within 3%, MPA J1508-6455 missed by far
more than the frozen 10%, and LoTr 1 turned out to have no published period to
recover. Injections then showed why: DR4 astrometry spans about 1,900 days, so
periods near 3,000 days almost never come back accurately even when the signal
is enormous. I kept the hunt, as registered, and capped what long periods can
mean in the report.

The census was small enough to audit by hand, which is how the identities got
caught. NGC 3132's catalogue entry is the wide A star, SuWt 2's is a field
binary, K 1-6 isn't a nebula any more, and most of the composite systems are
cool giants wobbling around hot stars Gaia barely sees. Every astrometric orbit
came back blind from the raw transits on the same peak. FP J1912-0331 was the
only weak one, with a score of 74 against a null maximum of 41, so it stays
suggestive.

**Superseded alignment and priority notes, retained for chronology.** See amendments 4–5.

Alignment produced the result I'd most want a specialist to check. Three systems
had usable geometry, so there's no headline p-value. WeBo 1 and MPA J1508-6455
both sit 14 degrees from aligned in three dimensions, while LoTr 5 sits 62
degrees away and loses its super-Chandrasekhar problem in the process. NGC 3132
looked aligned in inclination alone and wasn't, which is worth remembering
whenever someone quotes only an inclination.

Part B found strong periods and then ran into priority. An unrefereed Skydex
survey had published 18 of our 25 nominations on 15 December, five claimed and
thirteen in unclaimed tables, and Gaia's classifier already held most of the
frequencies. ASAS-SN confirmed nothing because nebular light dilutes these stars.
TESS forced photometry confirmed four in phase, and PTB 19 is the one nobody had
confirmed before. I didn't chase the rest of anyone else's list.

A few checks didn't earn more than a line. WISE and 2MASS cones in these fields
mostly measure the nebula, so they didn't constrain flux ratios. Archival
spectra for the bright southern systems were too sparse to test an orbit, which
is why Gaia's own velocities carry that part of the argument. The 58 resolved
pairs are close-pair bookkeeping rather than companions.

The screen paused overnight at 601 of 1,891 stars and resumed from its
per-source cache without losing anything. That pause is why the cache writes are
atomic now.

### Amendment 4 · 29 December 2026, after independent peer review

Review found a real math bug and several protocol gaps, so I'm recording the
fixes rather than quietly absorbing them. The alignment code folded the node
modulo 180 degrees, which throws away a genuine mirror ambiguity: astrometry
alone gives two distinct three-dimensional angles, and signed velocities plus
receding-lobe kinematics are what choose between them. That correction moves
LoTr 5 from 62 to about 29 degrees. Both 17° and 52° remain viable for the A star in NGC 3132.

Three earlier choices also weren't disclosed well enough. Commit `cd6e712`
lowered the blind astrometric scan floor from 50 to 10 days after a catalogue
hit fell below it, which makes FP J1912-0331 exploratory rather than
pre-registered. The ASAS-SN-or-TESS promotion rule grew a TESS branch when
ASAS-SN proved too diluted, and ASAS-SN matching at eight arcseconds labelled
three neighbours as targets before I tightened it to two. With 32 sign flips
the smallest attainable p-value is 1/33. Across 1,706 valid all-null tests that would allow about 52 hits before cuts. The number of false positives among 105 nominations is unknown.

The fits now use the transits and CCDs Gaia's non-single-star pipeline flagged,
period errors come from a profile of chi-squared, velocities get a signed
Keplerian template, and TESS errors come from two-day blocks with pixel-level
centroiding. Skydex PR #1641 overlaps 14 nominations by source id, and its
follow-up #1647 adds four more, including a TESS test of PTB 19 that failed a
stricter per-sector rule.

### Amendment 5 · 29 December 2026, retrospective review

**Period errors.** Interpolating χ² on the original 113-step logarithmic grid made narrow valleys look far too precise. At the old Fr 2-2 endpoints, the cost had risen by only ~0.009. We now bracket each edge on that grid, solve the threshold equation with full nuisance refits and verify the resulting heights. The 1,316 d orbit spans 1,312.5–1,319.3 d locally. HD 87892 spans 986.7–996.6 d. The 2,024 d SALT comparison for MPA J1508-6455 is a direct refit too. None of this changes the failed benchmark.

**Paired observables.** For the same period, eccentricity and inclination, the line-of-sight velocity amplitude is proportional to the primary’s orbital radius. Multiplying the photocentre radius by the ratio of measured to predicted velocity amplitudes gives the required primary radius, conditional on a common Keplerian orbit. Combining that radius with Kepler’s law then yields the mass ratio and the light fraction needed to shift the photocentre. The README reports the disagreement for Pa 27 and WeBo 1. This calculation holds the orbit and original measured velocity amplitude fixed at their point estimates. The tabulated mass envelopes separately carry both endpoints of each primary range, which the previous luminous columns missed.

**Independent observable, shared spacecraft.** We added a Gaussian velocity jitter term, profiling the amplitude and zero point at each jitter. Day-group sandwich errors compete with formal errors, and dropping each whole group also refits the jitter. A separate nuisance sine and cosine at the published [WeBo 1 rotation period](https://arxiv.org/abs/astro-ph/0209418) or [Pa 27 rotation period](https://arxiv.org/abs/2404.07152) gives −3.39 or −3.30 standard errors respectively. Geometry and rotation periods are fixed throughout. An independent high-resolution velocity orbit could overturn the assigned mirror branch. HD 87892’s joint Gaia solution failed, and its 18 velocities do not select a secure branch.

**PTB 19.** To test the twice-long cycle, fit four harmonics of 3.3761 d to Gaia. In each TESS sector remove the even harmonics, sector intercept, slope and three background components from both flux and odd template. Only a difference between successive cycles survives this projection. The 2-day-block error exceeds the expected amplitude. In a second stress test we permuted the identity of the template, leaving each other Gaia period and shape intact. The comparisons are correlated. A displaced-aperture control also exceeded six standard errors. Neither test calibrates the full search false-positive rate.

**Resolving the neighbour.** The Pan-STARRS detections used by Skydex contain separate point-source fits. This retrospective reduction keeps positive fluxes within 1″. The intermediate cut requires separation below 0.5″, positive flux error, PSF quality fraction above 0.90 and major-axis FWHM below 2.5″. Strict cuts use 0.3″, 0.95, 2″ and PSF χ² from 0 to 3. For paired fluxes, require both detections in the same image. Divide target flux by neighbour flux before normalizing separately in each band. Fit one common scale to the within-band Gaia template, unweighted, with no phase search. The jackknife standard error is the population SD of the leave-one-night estimates times √(N−1), with N nights. The checks share photons with earlier work and selection on positive catalogue detections may bias the result. Independent resolved monitoring through consecutive cycles is the deciding test.
