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
[O III] wasn't dominant, the known 2022emf ranks third of 49,794 on a
ranking built from those shapes. That's encouraging, but the shapes were
developed while looking at candidates, so I won't quote it as blind.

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
