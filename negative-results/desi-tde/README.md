> **Why this stopped** — Nine manually examined leads and 21 automated no-strong-flare checks established no defensible new TDE, while 94 leads remain untested.<br>
> Forced ZTF photometry and archival checks of those untested flares, especially rank 283, could reopen the question.

# DESI caught a known tidal disruption, and I didn't finish the rest

DESI took 6.4 million galaxy spectra in its first year, and somewhere in a
sample that large a fiber should occasionally land on a galaxy while its
black hole is tearing a star apart. I searched for those accidents, then
tested the leads against ZTF imaging taken around each DESI exposure. The
one clear disruption among the manually examined leads is already known, and
the strongest new flare looks more like a supernova. That isn't a null result
for DESI DR1, though, because most strong flares in my own tables never got
an individual archival check.

![Spectra and cleaned light curves for ranks 1, 2, 3 and 18](figure.png)

The spectra sit in the best available rest frame rather than the frame the
pipeline used. DESI's redshift is wrong for both known supernovae in the
figure, so each title gives the plotted value and the catalogue value that
produced the ranking.

## The boundary I can defend

`dispositions.csv` carries 124 rows, covering the top forty profile-fitted
leads and every checked lead whose ZTF excess reached 0.4 magnitudes in any
band within seven or thirty days of its DESI coadd. Thirty rows aren't
`untested`, but that number flatters the work behind it. Twenty-one of them
are automated `no_strong_flare` checks on usable ZTF windows, while nine got
a manual examination, and two of those nine, ranks 2 and 8, still sit at
`unclassified_flare`. The other 94 say `untested`, which means exactly that,
and the reason column records the coverage or flare context without turning
it into a rejection. No defensible new TDE has been established here, which
is a weaker statement than saying there was no new candidate.

The counts matter here, because an earlier version of this report got them
wrong. The committed `exposures.csv` holds 1,049 leads reaching rank 1,210.
Of 864 leads with a usable green thirty-day window, 58 reach 0.4 magnitudes,
and 62 of 675 do so in the seven-day window. The figure of 51 in the first
draft counted only ranks through 1,000. Fifty-three of the 58 thirty-day
green flares sit outside the top forty, and nine of the flares outside the
top forty have a green baseline scatter no larger than 0.20 magnitudes.
Rank 283 is the sharpest example. Its green excess reaches 0.40 magnitudes
over 23 points in the thirty-day window, peaking at 0.74 magnitudes two days
before DESI, on a baseline with only 0.11 magnitudes of scatter, and
ZTF22aaaybir alerted seven days after the spectrum. Nobody adjudicated it.

Coverage cuts the other way as well. Seven of the top forty, ranks 4, 24, 25,
32, 35, 38 and 39, have no usable thirty-day ZTF point in any band, while
rank 8 flared without earning a clean disposition. Twenty-one top-forty
leads show no strong flare in their usable windows, although a weak or
host-dominated disruption could still hide under a 0.4-magnitude threshold.
The defended claim therefore covers nine manually examined cases and that
specific automated no-strong-flare test. It doesn't cover the untested flares, the
profile-fitted leads that never got imaging, or the much larger population
the catalogue screen lost.

## What I searched

The sample covers 6,435,196 primary DESI DR1 spectra at redshift 0.01 to
0.45, with secondary targets removed so transient follow-up couldn't sneak
in. A catalogue screen based on helium, broad Balmer lines, and Balmer
emission without [O III] left 49,794 spectra, and I measured every one of
them on its pixels. Line-profile fits went to 4,025 leads whose narrow
[O III] wasn't already dominant. ZTF DR24 catalogue light curves cover 1,049
cached leads through `exposures.py`, which keeps one clean source per band and
now records whether a blank band means no clean source, too few distant
points for a baseline, or nothing near the DESI epoch.

Coadds deserve the same suspicion as coverage. Their spans reach 342 days in
this table, and 103 of them join several nights, so a nominal thirty-day
window around the widest coadd runs for more than a year. `exposures.csv`
flags the span and the multi-night cases, and two flare leads in the ledger
sit on spans of 87 and 7 days.

## Calibration, and why 2022emf isn't a blind recovery

The known TDE 2022emf ranks third among 4,025 profile-fitted survivors, and
that rank is retrospective and non-blind. FastSpecFit recorded no broad-line
fit for it at all, so I added the Balmer-without-[O III] screen clauses after
seeing why the frozen screen had lost it, and I developed the ranking shapes
while viewing candidates. Its rank shows that the amended route can reach a
real event. It doesn't measure how the route would have done without that
event in view.

The other DR1-era labelled disruptions set the scale of that caveat.

| Event | Outcome |
| --- | --- |
| 2022emf | Recovered at rank 3 of 4,025 after the screen changed |
| 2021gje | Eligible, failed the screen, and scored 3.8 on its pixels |
| 2022dbl | Secondary target, so ineligible; it passes the pixel cuts easily |
| 2022exr | Secondary target with DESI z=1.569, so ineligible and out of range |

Injections look better than they should if you read them as completeness.
ASASSN-14li at 35% of the light passes the exact lead cuts in 323 of 500
hosts, or 65%, and at 50% it passes in 447 of 500, or 89%. Early AT2019qiz
at 35% passes in only 26 of 500, or 5%. Every one of those fractions is
conditional on reaching the pixel stage, because a synthetic spectrum has no
FastSpecFit row to screen, and `calibration.json` now says so beside the
exact numerators and denominators that `calibrate.py` generates through
`hunt.is_lead`.

The screen loss isn't small. Nine of 3,000 randomly drawn eligible spectra
that failed every screen clause still pass the pixel lead cuts. Scaled to the
6,385,402 eligible spectra outside the screen, that rate points to roughly
19,000 window leads the screen never retrieved, against 6,593 inside it.
Most would surely be active nuclei and mis-redshifted spectra, since the
window score selects those efficiently, but the comparison means this search
can't price its own completeness.

Controls give the flare threshold its context, though they can't do much
more than that. No quiet-galaxy control reached 0.4 magnitudes in green
within thirty days, at 0 of 41 usable, active-nucleus controls did so in 3
of 44, and the leads reached it in 58 of 864. Those samples aren't matched
in redshift, brightness or host type, and their 95% Wilson intervals overlap
comfortably: 0 to 8.6% for the quiet controls, 2.3 to 18.2% for the
active-nucleus controls, and 5.2 to 8.6% for the leads. A strong flare
therefore can't carry a candidate on rate alone, in either direction.

## The manually examined cases

Rank 1 is SN Ia 2021aexj, classified Ia-pec, which DESI observed 12 days
after its TNS discovery. Its redshift needs care rather than a single
confident number. Zhuang et al. tabulate a TNS redshift of 0.047 for this
target, Davison et al. recover 0.051 from the DESI spectrum, and the DESI
Transients Survey table carries 0.0589, while DESI's own 0.020 is clearly
wrong. The figure plots the spectrum at 0.047, and `JOURNAL.md` explains why
the earlier host value of 0.045 no longer appears as a sourced result.

Rank 2, at 206.7371, +2.1863 and redshift 0.103, has no broker alert or
transient report. It stood 1.08 magnitudes above its green baseline a day
before DESI, then fell 0.66 ± 0.17 magnitudes over 13.0 days and returned
near baseline by day 50. That rapid decline favours an unreported supernova
over a disruption, though nothing classifies it. Colour adds less than the
first draft implied, because the observed g−r at the peak is +0.45 ± 0.12 on
a host whose baseline colour is +0.86, leaving a host-subtracted +0.11 ± 0.23
that doesn't separate the rivals. Corrected template fits don't settle it
either. They put a disruption template first for 31 of the top forty,
including known supernovae measured at the wrong catalogue redshift, and the
old best Type Ia match turned out to be an inverted template that
`classify.py` no longer allows.

Rank 18 shows the opposite timing problem. SN Ib/c 2021too, ZTF21abmjgwf,
peaked about 96 days before DESI at 1.44 magnitudes above the green baseline,
so DESI caught its tail rather than its rise. DESI calls the spectrum z=0.367,
but the Transients Survey table gives 0.0344 and the host's narrow [O II],
Hβ, [O III], Hα, [N II] and [S II] lines in the same spectrum give 0.0349.
Plotting that spectrum in the catalogue frame, as the first figure did, hid
the host lines entirely.

Archival checks sharpen a few more verdicts. Rank 6 is almost certainly a
high-redshift quasar that DESI mis-redshifted, with Gaia and photometric
quasar catalogues preferring redshift 2.8 to 3.7. Ranks 9 and 11 were
variable active nuclei years before DESI, in Gaia and NEOWISE as well as ZTF,
and rank 13 is the reported supernova-like transient AT2021txg. Rank 4 looks
like an active nucleus even though ZTF never tested its epoch, because its
WISE W1−W2 is about 1.18 in Vega magnitudes and `agn_maskbits=47109` sets the
Mg II, BPT, broad-line, optical and WISE active-nucleus bits. ALeRCE also
lists ZTF23abmjbof 0.3 arcsec away, with `firstmjd` 61169 in the committed
table, long after DESI.

Rank 8 stays unresolved. ZTF22aaaeohh alerted from 46 days before DESI to
five days before it, the red excess reached 0.68 magnitudes in the
thirty-day window while green stopped at 0.38, and DESI calls the spectrum a
quasar. An active nucleus, a supernova and a disruption all remain available,
so the ledger calls it an unclassified flare rather than choosing one.

| Rank | Target | Redshift | Deciding evidence |
| --- | --- | --- | --- |
| 1 | 39628007786155359 | DESI 0.020, TNS 0.047 | Known SN Ia 2021aexj |
| 2 | 39627842551552063 | 0.103 | Fast unreported flare, unclassified |
| 3 | 39633493369555948 | 0.081 | Known TDE 2022emf, retrospective rank |
| 4 | 39627899170457132 | 0.427 | No usable ZTF epoch, strong AGN colours |
| 6 | 39628117936968838 | 0.277 | Mis-redshifted high-redshift quasar |
| 8 | 39627782564610090 | 0.369 | Alert and flare, no clean disposition |
| 9 | 39628528085370460 | 0.176 | Decade-long AGN rise in Gaia and NEOWISE |
| 11 | 39627787912353461 | 0.242 | Variable AGN before DESI |
| 13 | 39627734132982387 | 0.059 | AT2021txg, with timing tension |
| 18 | 39628036651352323 | DESI 0.367, host 0.0349 | Known SN Ib/c 2021too |
| 283 | 39633090301134720 | 0.185 | Quiet-baseline flare, untested |

## What this does and doesn't prove

This isn't a claim that DR1 contains no unreported disruption, and it isn't
a rate. The screen lost a population comparable to the one it kept, the
weakest events are exactly the ones the injections say I'd miss, and 94 rows
in my own ledger still need adjudication or coverage. A five-model review
caught most of the overstatement, and `JOURNAL.md` records the code bugs and
measurement traps behind it, from a contaminated Hβ sideband to profile fits
that sit on their bounds.

The useful result is narrower. A catalogue screen that trusts FastSpecFit
broad lines misses 2022emf, while Balmer emission with absent [O III] reaches
it, and any future search should start there. It should also use forced
photometry rather than catalogue light curves, adjudicate the quiet-baseline
flares before drawing a boundary, and fit host, disruption, active nucleus
and supernova components to the same pixels from the beginning. Until then,
the honest product is a decision ledger with the unfinished part labelled.

## References

- DESI Collaboration, DESI Data Release 1 and the AGN/galaxy value-added
  catalogue, https://data.desi.lbl.gov/doc/releases/dr1/vac/agngal/
- Moustakas et al. 2023, FastSpecFit, Astrophysics Source Code Library
  ascl:2308.005, https://ascl.net/2308.005
- Hall et al. 2026, The DESI Transients Survey: Legacy Classifications and
  Methodology, arXiv:2601.12611, with data at
  https://doi.org/10.5281/zenodo.18234629
- Zhuang et al. 2026, Searching for Type Ia Supernovae in the Dark Energy Spectroscopic Instrument,
  https://doi.org/10.3847/1538-4357/ae7083
- Davison et al. 2024, STag II: Classification of Serendipitous Supernovae
  Observed by Galaxy Redshift Surveys, arXiv:2406.17204
- Clark et al. 2026, Early results in the search for
  extreme coronal line emitters with DESI,
  arXiv:2601.20964
- Yu et al. 2026, The DESI Transients Survey II:
  Convolutional Neural Networks and Transformers (CoNNTACT),
  arXiv:2612.01044
- Holoien et al. 2016, ASASSN-14li, arXiv:1507.01598, and Nicholl et al.
  2020, AT2019qiz, arXiv:2006.02454
- Yaron and Gal-Yam 2012, WISeREP, https://wiserep.weizmann.ac.il/
- Masci et al., ZTF DR24 light curves through IRSA,
  https://irsa.ipac.caltech.edu/Missions/ztf.html, and Förster et al. 2021,
  the ALeRCE broker, https://alerce.online/

## External handoff

- Send the ledger and screen failure to the DESI Transients Survey team.
- Ask whether their classifier deployment covered host-dominated spectra.
- Share the 2022emf catalogue-screen failure with FastSpecFit maintainers.
- Don't submit anything to TNS, because no new TDE has been established.
- Revisit rank 283 first if forced photometry becomes available.
