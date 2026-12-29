> **Why this stopped** — We recovered the known disruption 2022emf. No additional flare requires a star torn apart by a black hole. The survey missed too many possible events to set a rate.<br>
> A spectrum of a quiet host and a resolved flare position could reopen an individual case. A new search would need to measure losses before the first catalogue cut.

# Two probable supernovae in a search for stars torn apart

A telescope measuring the distances to galaxies sometimes catches an explosion by accident. When the flash outshines the galaxy, the telescope can get the distance wrong. That matters here. One flare looks almost nothing like an exploding white dwarf at the recorded distance. Let the distance change, and several dark stripes in its light fall into place together.

- **Probable Type Ia supernova, rank 2.** Fitting only the bluer half of the spectrum predicts the deep dip in the red half. A second telescope saw the light fade about as fast as predicted. It missed the likely maximum, and the galaxy's own distance still needs measuring.
- **Probable stripped-envelope supernova, rank 8.** Gaia found this event first. The late spectrum looks strikingly like another dying star that had lost much of its hydrogen. The subtype is **inconclusive**. A foreground eruption is a real alternative.
- **Inconclusive disruption search.** In the most conspicuous previously unexamined case, rank 283, the galaxy already showed fast-moving gas 19 years earlier. A black hole that was active all along can explain a flare without destroying another star.

These are retrospective interpretations of two previously unclassified spectra in [the original ledger](dispositions.csv). **Classification priority is unresolved.** All ranks refer to that fixed search, including the failures. [Replay the comparisons and export the data](REPRODUCE.md) or [inspect the decisions, controls and caveats](JOURNAL.md#review-results).

![DESI spectrum with an independently scored red interval, the fade measured by ZTF, Gaia21fum compared with a known supernova, and hydrogen wings in rank 283 years before the flare](figure.png)

A and C compare patterns after removing smooth colour. B shows the extra light at a fixed position even on dates the catalogue did not report a detection. D shows the actual continuum-normalized profiles. The blue and red parts in A share a telescope and an exposure. B is the independent instrument.

## What changed since the first search

| Object | Prior evidence | Follow-up |
| --- | --- | --- |
| 39627842551552063, 13h46m56.91s +02°11′10.9″ | DESI galaxy redshift 0.10293. The original green light curve faded 0.66 ± 0.17 mag in 13 days. [KiDS DR5](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=II/383) photometric estimate 0.17 [0.14, 0.20]. | Five distinct Type Ia matches at 0.134–0.145. A separate spectral sequence gives 0.139, near the lower edge of the rounded KiDS interval. No secure narrow host lines. |
| 39627782564610090, [Gaia21fum](https://gsaweb.ast.cam.ac.uk/alerts/alert/Gaia21fum/) / AT2021agxx / [ZTF22aaaeohh](https://lasair-ztf.lsst.ac.uk/objects/ZTF22aaaeohh/) | Gaia reported a possible supernova on 28 Dec 2021. [Rochester](https://www.rochesterastronomy.org/sn2021/snname.html) lists a cataclysmic variable (an erupting binary). DESI assigned quasar redshift 0.3693. | Five narrow galaxy lines give 0.0391–0.0393. KiDS gives 0.04 [0.01, 0.07]. The broad features match late SN 2021too at its own galaxy's speed. |
| 39633090301134720, [ZTF22aaaybir](https://alerce.online/object/ZTF22aaaybir) | DESI 0.1854. Green excess 0.40 mag over 23 catalogue readings, distant scatter 0.11 mag. | SDSS saw the same broad hydrogen wings in March 2003. ZTF images support a real 2022 flare. Its cause stays open. |
| Labelled controls | [Hall et al.](https://doi.org/10.5281/zenodo.18234629) list 2022emf, SN 2021aexj and SN 2021too. [Zhuang et al.](https://doi.org/10.3847/1538-4357/ae7083) and [Davison et al.](https://arxiv.org/abs/2406.17204) had identified 2021aexj. | The blue-to-red Type Ia test recovers 2021aexj. It fails, as expected, on the disruption and on the late hydrogen-poor supernova. The latter exposes a dangerous false quasar fit. |

## How the evidence was tested

**Rank 2.** We removed broad colour trends separately in two wavelength ranges. We fitted blue-side features (3800–6250 Å) with positive multiples of [SNID 2.0 templates](https://people.lam.fr/blondin.stephane/software/snid/), allowing redshift 0.01–0.45. Without changing the winning object, age, redshift or strength, we asked how much of the red-side squared signal (6350–8350 Å) the prediction explained. A value of zero means a flat baseline fits equally well. Negative means the prediction makes things worse.

| Choice from the blue side | Correlation in blue | Correlation in red | Red signal explained |
| --- | ---: | ---: | ---: |
| SN 2008C, Type Ia | 0.862 | 0.896 | 70.5% |
| Median of five different best matches, all Ia | 0.854 | 0.896 | 59.4% |
| Best other type, SN 2002ap (broad-lined Ic) | 0.756 | 0.247 | −78.7% |

A second analyst had the transient question but had not seen the catalogue redshift, light curve or this match. The [Hsiao sequence](https://doi.org/10.1086/518232) gave about nine days after maximum. It explains 68% of the weighted full-spectrum signal versus 41% for the stripped-envelope sequence and 43% for flexible emission lines. All tested supernova sequences explain less than 5% at the catalogue redshift. Both analysts used the same photons.

**Light measured separately.** We fitted the image of a point source and a sloping background at the DESI position on ZTF difference images. Only three green and red measurements within 1.15 days of DESI set the brightness scale. The 27 others cost 33.9 weighted squared residuals with the shared scale error included. The largest miss is a faint green point 16 days later (2.5 error scales). A worrying infrared-side point at day +3 is 54 ± 22 µJy against 19 predicted after checking 131 nearby sources. A 23-day gap covers the predicted maximum.

Allowing every model to refit its brightness on all dates gives χ² 36.6 for the spectroscopic Ia forecast, 47.4 for a constant-colour flare with a power-law tail and 54.2 with an exponential tail. The advantage narrows if a shared reference error is allowed. A disruption that changes colour could do better. The light supports the spectrum without deciding the type on its own.

**Rank 8.** More than 69 days after Gaia's detection, a fading stripped star should show broad blends from fast ejecta. After masking narrow galaxy lines, the spectrum correlates at 0.868 with SN 2021too from 4000 to 7400 Å. Removing the oxygen band of Earth's atmosphere and everything beyond 7100 Å leaves 0.857. This comparison uses the galaxy redshifts without aligning the broad peaks. The original blue-only winner fails in red. This interpretation rests on the late comparison, the host and the history.

A foreground model with 31 independently adjustable emission strengths actually fits better than the stripped-star template. It needs an unusually isolated hydrogen line near 9000 Å and also wins on known SN 2021too. Requiring successively weaker higher-order hydrogen lines changes which model wins. That assumption can fail in optically thick gas. [The full adversarial test](JOURNAL.md#review-results) leaves the foreground explanation open.

### Physical scale

| Quantity | Rank 2 | Gaia21fum |
| --- | ---: | ---: |
| DESI observation, UTC | 14 Feb 2022 | 8 Mar 2022 |
| Adopted redshift | ≈0.139, broad-feature estimate | ≈0.0391, narrow host lines |
| Luminosity distance | ≈655 Mpc (2.14 billion light-years) | ≈172 Mpc (562 million light-years) |
| Measured excess | 32.8 ± 4.8 µJy in g, one day before DESI | 89.5 ± 7.5 µJy in r, 46 days before DESI |
| Approximate absolute magnitude then | −19.0 | −17.2 |
| Physical check | Interpreting the 6980 Å trough as Si II gives about 10,700 km/s | At redshift 0.372 the same flare would require about −22.5 mag |

Flat cosmology, H₀ = 70 km/s/Mpc and Ωₘ = 0.3. Magnitudes subtract distance modulus only. Neither value is a measured maximum. Dust, passband shifts and the choice of galaxy affect the interpretation.

## What the survey can support

The [original search](https://github.com/EricHe98/astronomy-research/tree/a769a498f4cbee58b34672851f559ccf18e35f3c/negative-results/desi-tde) took 6,435,196 primary DESI spectra to 49,794 screened objects, 4,025 profile fits and 1,049 light-curve checks. Only 864 had usable green 30-day windows. Of 58 strong flares, 53 were outside the top 40. The ledger preserves nine manual reviews, 21 automated checks and 94 original untested rows.

The follow-up fitted spectra for **all 124 ledger objects**. Only ranks 1 and 2 met the Type Ia transfer rule, which was chosen after inspecting seven examples. It recovered only 19 of 59 additional named, spectroscopically selected comparison objects. Failure is weak evidence. We could test repeated green flares in 119 objects. Fifty triggered, including rank 2, where a four-night catalogue signal weakens in the actual images. Repeated catalogue activity alone cannot settle a case.

The original screen itself changed after missing 2022emf. It also missed 2021gje. The two other disruption benchmarks, 2022dbl and 2022exr, were secondary targets outside the sample. Even once a spectrum reached the pixel stage, injections at 35% of the light recovered ASASSN-14li in 323/500 hosts and early AT2019qiz in only 26/500. No occurrence limit follows.

## External Handoff

1. The DESI Transients Survey team could check for unpublished classifications at the two exact target IDs.
2. A host-only spectrum at rank 2 could resolve the disagreement between redshifts 0.103 and 0.139.
3. An earlier Gaia21fum spectrum could distinguish a hydrogen-poor explosion from an erupting foreground binary.
4. For rank 283, a new quiet-state spectrum would help isolate transient emission from persistent nuclear gas.
5. Keep both classifications provisional until the archival history and host associations have been checked.
