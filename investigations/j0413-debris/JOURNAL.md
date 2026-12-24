# J0413+0721 research journal · 24 December 2026 UTC

## What was decided when

Could a white dwarf show metal-rich gas, metal absorption and warm solid debris together? [SDSS J1228+1040](https://arxiv.org/abs/astro-ph/0612697) is the classic gas benchmark. [Dennihy et al.](https://arxiv.org/abs/2010.03693) and [Melis et al.](https://arxiv.org/abs/2010.03695) give comparable systems. [Lai et al.](https://arxiv.org/abs/2303.16330) show how infrared spectroscopy can distinguish a disk from a companion.

This is a retrospective account of decisions committed in the local working journal. The public branch stands alone. It is not an externally time-stamped preregistration.

1. Fix the sample, benchmark minimum, injections and line-search cuts before interpreting candidates. The investigator knew the standards. The scorer received flux, wavelength, inverse variance and masks without identities or known strengths. A driver argument error was fixed before revealing calibration results.
2. Run the whole survey after passing the minimum. Inspect the spectra and literature of all 17 triggers. Select J0413 as the fifth and final independent follow-up across the debris searches. Two previous targets were photometric. Of the gas targets J1959+2208 had an unresolved neighbour and [J2307−0002](https://github.com/EricHe98/astronomy-research/pull/22) had repeated independent line emission. J0413 had strong calcium absorption in addition to the emission. Several higher scores were known binaries, previous reports or narrow hydrogen emitters. Other single-night profiles remained ambiguous.
3. Before independent J0413 photometry, require at least two bands above three empirical noise scales with joint support ≥5, repeated epochs or instruments and credible localization. Expect roughly 600–1,800 K if warm material is present. A second optical spectrum could instead test the gas. No suitable DESI DR1 or legacy Sloan spectrum was found. All Sloan line diagnostics here use the selection visit.
4. After seeing UKIDSS and WISE, predict comovement before the unTimely analysis. After that weak check, predict a rising 2–4 µm excess on separate SPHEREx sky passes before extracting it. One setup cutout had already been inspected for format, background and pointing. Older bands suggested excesses near 60, 106 and 146 µJy. The detailed SED, error floors, blend fits and numerical odds were developed retrospectively. The previously published CatWISE flag emerged in the subsequent VizieR search. ZTF was a retrospective challenge to the CV label.

## Blind calibration and full survey

The parent had 34,501 distinct white dwarf catalogue matches to SDSS-V Astra. Require white dwarf probability ≥0.75, hydrogen proxy temperature 10,000–35,000 K, catalogue S/N ≥8 and a unique match. Of 17,074, 43 lacked daily trace coverage and 71 had trace flags. Reserve six standards and 200 comparisons from the 16,960 remaining, stratified in telescope, half-magnitude and S/N order. Use the highest S/N site per star. The hydrogen proxy limits completeness for helium atmospheres.

The 18 common line templates use three velocity shifts and six peak-width combinations. Require red S/N ≥3, support at all three lines, joint score ≥6, every member positive, median member ≥2 and wing score ≥4 outside ±165 km/s. The minimum calibration was recovery of three historical systems and one current system, at least 100 usable comparisons with ≤2% triggering and ≥50% recovery of 30 Å injections at red S/N ≥8.

| Test | Outcome |
|---|---|
| [Historical Sloan](https://arxiv.org/abs/2002.01936) | J0738+1835, J0845+2257, J1043+0855, J1228+1040 and J1617+1620 recovered. One J0738 exposure scored 4.60. Total 7/8. |
| [Current standards](https://arxiv.org/abs/2010.13807) | J0738+1835, J0846+5703 and J1930−5028 passed. J0234−0406, J0529−3401 and J1622+5840 scored 1.17, 2.23 and 1.07. Fifteen had no matched entry. |
| Comparisons | 0/198, exact two-sided 95% upper endpoint 1.85%. Two unusable. The comparison sample can contain real emitters. |
| Synthetic annuli, 8/15/30/60 Å | 28/67/94/99% recovered on 122 brighter spectra versus 1/6/62/95% on 76 noisier ones. Twelve per star per strength with independent disk physics and real sampling. Bright 30 Å recovery 1,382/1,464, star-bootstrap 95% interval 91.5–96.9%. No simulated duty cycle or extra photon noise. |

All 16,754 spectra retrieved, 16,666 usable, 17 triggers. Moving the template by −565, −325, +330 and +575 Å yielded 9/16,730, 0/16,727, 9/16,382 and 14/16,558. Such controls encounter different sky and stellar lines. No formal survey-wide false-alarm probability or population incidence follows. J0413 scored 7.83 with a 7.87 wing score. Eight other survey objects on that plate had scores ≤2.07. All triggers, standards and controls are recoverable from the scripts. The compact record includes all 17 triggers.

## Adversarial checks

**Gas or artifact?** The two same-night integrations each show all three features. The fixed ±450 km/s profile with 155 km/s width scores 7.60 in the coadd and 5.12 and 5.94 separately. Vetoing every union-mask pixel gives 7.42 in the coadd. A linear continuum lowers the score to 5.50. Sky controls range from −2.02 to +1.79. Fibre 102, selected as an active-galaxy candidate, scores 15.11 with that same profile. A high score alone would not establish calcium.

The ring model projects circular orbits with surface emissivity proportional to radius⁻³. Compare a single line, two independent narrow peaks, three symmetric components, hydrogen Paschen emission and a flat spectrum. Include a fourth window for isolated Paschen 14 with a nuisance absorption or emission width of 0 ± 2 Å. Integrate over shape, line ratios and a half-normal 12 Å strength prior. The three-component model is a proxy for splitting, not a magnetic atmosphere calculation. The reference ring weight ranges from 71–90% across noise, continuum, resolution and hydrogen assumptions, or 9–27% at the skeptical prior. No second telescope has repeated the gas measurement.

**Whose infrared light?** A Legacy Surveys source 8.6″ away contributes only about 6 µJy in W1. A much brighter star at 25″ is fit simultaneously. At the 2005 K epoch use 73 Gaia reference stars and the residuals of 39 separate faint stars. In unTimely, register each epoch on field stars, fit independent offsets by band and scan direction and take the larger variance modes from annual deletions and 30 held-out comparisons. W1 tracks 1.56 ± 0.56 times Gaia's motion, W2 only 0.58 ± 0.79. The paired fit gives 1.11 ± 0.47. W2 alone cannot reject a static contaminant.

For the independent position comparison, fit a stationary source of arbitrary position contributing 67% of K and 87% of the longer-wave light. Use the Gaia displacement at the actual K epoch and approximately 2026 for SPHEREx. Add 0.06″ and 0.12″ per axis respectively, beyond control or centroid errors and the SPHEREx pass jackknife. χ² is 2.43 for shared motion and 14.21 for the best stationary blend. At 0.15″ and 0.30″ it becomes 0.60 and 5.84. The likelihood ratio gives the blend its preferred position without a spatial prior. The weights are illustrative. Differential colour shifts and multiple contaminants are unmodelled.

**Image extraction.** Propagate Gaia positions, fit delivered effective point-spread functions and a tilted background on native pixels. Require passing quality, positive finite variance, flags clear except bits 12 and 21, at least 150 usable pixels and ≥65% of target squared-profile support. Nine core, three mask and one edge exclusions leave 145, 109 and 115 images. At 3.55 µm the passes give 134 ± 17, 157 ± 19 and 141 ± 19 µJy. Dropping neighbours inside 16″ shifts any combined bin by ≤3.7 µJy. Widening the profile by 8% matters more. In 69 frames no bright star passed the registration cut. Excluding them removes all 4.64 µm coverage.

One blank had an almost masked core. Weighting it by the target variance produced a 252 µJy spurious blank mean near 4.05 µm. Recompute each blank with its own inverse variance. Both versions are recorded. Dropping this whole band still leaves the 3.55 and 4.64 µm excesses.

**Interacting binary?** ZTF DR24 yielded 1,002 measurements, 910 free of catalogue flags. No half-magnitude brightening even before cuts. With two detections required, 20,000 random starts per duration recover 11%, 29%, 50% and 64% of one-magnitude events lasting 1, 3, 10 and 30 days. This tests actual detection times, so bright events during gaps could be missed. The recurrence example assumes Poisson arrivals and ten-day flat tops. The joint g/r sinusoid scan over 10 minutes to one day searched 1,580,006 grid frequencies. Its best 0.012 mag semi-amplitude at 134.72 cycles/day was exceeded in 12/199 whole-night sign flips. That is weak evidence after searching. Neither this test nor Hα absorption excludes weak or infrequent transfer.

## Priority and next observations

SIMBAD searches by Gaia ID and 5.4″ cones covered all triggers. J0413 had five indexed references. Checks used the coordinate, short and full WD names, both final digits, Gaia and SDSS identifiers, VizieR and recent literature including [Swan et al.](https://arxiv.org/abs/2609.04314). The VizieR infrared entry is a concrete example of why SIMBAD alone is insufficient. The combination appears worth specialist review even if spectroscopy is already pending elsewhere.

A plausible scientific venue would be a short observational study in MNRAS after independent spectroscopy, mixed-atmosphere abundance modelling, and infrared localization or spectroscopy. No submission or outreach is planned.
