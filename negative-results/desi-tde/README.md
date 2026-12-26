
> **Why this stopped** — No lead inside the stated boundary survived as a new tidal disruption; the top flare faded like a supernova and longer flares sat on active nuclei.<br>
> DESI forced photometry, a later spectrum, or coverage for rank 4 could reopen individual leads.

# DESI caught a known tidal disruption, and no convincing new one

DESI took 6.4 million galaxy spectra in its first year, and somewhere in a
sample that large a fiber should occasionally land on a galaxy while its
black hole is tearing a star apart. I searched for those accidents. The
pipeline does find the one clear case that's already known, 2022emf, which
DESI observed about a week before imaging discovered it. It doesn't produce
a new candidate I'd defend. The credible set I can actually
defend is the top forty profile-fitted leads plus every checked lead with a
strong cleaned flare, and none of those survives as a new disruption.
Other leads weren't all tested, which is why this is a documented null for
that boundary rather than a claim about all of DR1.

![Spectra and cleaned light curves for ranks 1, 2, 3 and 18](figure.png)

## What I searched

The sample covers 6,435,196 primary DESI DR1 spectra at redshift 0.01 to
0.45, with secondary targets removed so transient follow-up couldn't sneak
in. A catalogue screen based on helium, broad Balmer lines, and Balmer
emission without [O III] left 49,794 spectra, and I measured every one of
them on its pixels. Line-profile fits went to 4,025 leads whose narrow
[O III] wasn't already dominant. ZTF DR24 light curves cover 1,049
cached leads, with cleaned sources and short windows around each exposure, with active-nucleus and quiet-galaxy controls handled by
the same code.

Calibration mattered more than the hunt did, in the end. Real ASASSN-14li
and AT2019qiz spectra injected into real DESI hosts show that this method
recovers a strong event reasonably well and a weak, host-dominated one
badly: ASASSN-14li at 35% of the light comes back 65% of the time, while
early AT2019qiz at the same fraction comes back only 5%. A random sample of
3,000 spectra that failed the catalogue screen still contains nine window
leads, so the screen is a real loss term rather than a formality. An
independent reviewer made that point forcefully during the run, and the
journal records how the method changed because of it.

## Why the candidates fail

The reviewer caught an error here, and it changed the story. My first ZTF
summary used a median over 240 days, which diluted short flares into
apparent steadiness. At the actual exposure dates, the top two leads both
flared.

Rank 1 is SN 2021aexj, a Type Ia supernova already in the DESI Transients
Survey table, with a true redshift of 0.059 rather than DESI's 0.020. Rank
2, at 206.7371, +2.1863 and redshift 0.103, has no broker alert and was
about a magnitude brighter than its green baseline one day before DESI
observed it on MJD 59624.5. Twelve days later the green light had faded by
roughly 0.7 magnitudes, and by day 50 it was back near baseline. A tidal
disruption doesn't fade that fast in the blue while keeping very broad,
undulating spectral features. The light curve and spectrum together favour
an unreported supernova, most plausibly Type Ia, although the sparse
cadence before peak keeps that classification short of certain. Template fits don't settle it,
because they put a disruption first for most of the top forty, including
known supernovae.

Objects with longer flares fail for the opposite reason. ZTF21abmjgwf rose
by about 1.5 magnitudes and peaked roughly 96 days before DESI, but brokers
classify it as a broad-lined Type Ic supernova in a foreground galaxy. Other
strong excesses sit on hosts with large baseline scatter and repeated
seasons of activity, which points to active nuclei, sometimes with
changing-look or Bowen-fluorescence behaviour.

Archival checks sharpen several of those verdicts. Rank 6 is almost
certainly a high-redshift quasar that DESI mis-redshifted, with Gaia and
photometric quasar catalogues preferring redshift 2.8 to 3.7. Ranks 9 and
11 were variable active nuclei years before DESI, in Gaia and NEOWISE as
well as ZTF. Rank 2 remains the only control-like host: no transient report,
no active-nucleus colours, and no bright X-ray counterpart five months
later. Its fast blue fade is still the problem, because archival silence
can't distinguish a missed nuclear supernova from a disruption.

The remaining alternatives don't rescue a candidate either. Known DESI
supernovae went through the same measurement code, and eight Type Ia rows
outscore 2022emf on likeness, so spectral ranking alone was never enough.
Wolf-Rayet and extreme star-forming galaxies bring narrow helium together
with strong [O III]. Stars mostly arrive through the backup programme with
nonsense redshifts, while mis-redshifted quasars and supernovae are a
central failure mode rather than a footnote. Some leads also weren't
observed by ZTF near the DESI epoch at all, including rank 4, so this search
can't claim to have tested every credible spectrum.

| Rank | Target | Redshift | Deciding evidence |
| --- | --- | --- | --- |
| 1 | 39628007786155359 | 0.020 (true 0.059) | Known SN Ia 2021aexj |
| 2 | 39627842551552063 | 0.103 | Fast unreported flare, supernova favoured |
| 3 | 39633493369555948 | 0.081 | Known TDE 2022emf |
| 4 | 39627899170457132 | 0.427 | No green ZTF near DESI |
| 5 | 39628006880187282 | 0.305 | Steady, 0.09 mag green excess |
| 6 | 39628117936968838 | 0.277 | Mis-redshifted high-redshift quasar |
| 8 | 39627782564610090 | 0.369 | Alert and flare, QSO spectrum, no clean disposition |
| 9 | 39628528085370460 | 0.176 | Decade-long AGN rise in Gaia and NEOWISE |
| 11 | 39627787912353461 | 0.242 | Variable AGN before DESI |
| 13 | 39627734132982387 | 0.059 | AT2021txg, supernova-like with timing tension |

## What this does and doesn't prove

This isn't a claim that DR1 contains no unreported disruption. `rates.py` is only a
back-of-envelope illustration, with unsourced inputs and an optimistic case
the search plainly didn't reach, so it supports no expectation. Seven of
the top forty have no thirty-day ZTF point in any band, 51 checked leads
have a green excess of at least 0.4 magnitudes, and most profile-fitted
leads were never checked in imaging. The weakest
events are exactly the ones my calibration says I'd miss, and the charter
doesn't allow a PR for an inconclusive run dressed up as a discovery.

The useful result is narrower and firmer. FastSpecFit recorded no broad-line
fit at all for 2022emf, so a search that trusts catalogue broad lines will
miss real events. Balmer emission with absent [O III], followed by profile
fits and an amplitude test in imaging, recovers that event near the top of
49,794 spectra. A future search should start there, use forced photometry
rather than catalogue light curves, and fit host, disruption, active
nucleus, and supernova components to the same pixels from the beginning.

## External handoff

- Send the method and null result to the DESI Transients Survey team.
- Ask whether their classifier deployment covered host-dominated spectra.
- Share the 2022emf catalogue-screen failure with FastSpecFit maintainers.
- Don't submit anything to TNS, because no new candidate survived.
- Revisit only if forced photometry or a later spectrum changes a lead.
