> **Why this stopped** — The two Webb bands disagree on wing motion. Only the test that changed filters passed, and changing filters on the same day also passed.<br>
> Repeated images at different telescope orientations in the same continuum filter could show whether both edges swing together or only one strip changes.

# The Serpens Bat Shadow · A brighter edge with no clear repeat motion

A young star lights up a cloud like a lamp behind a screen. A small disk close to the star blocks some rays, casting two immense dark wings. Hubble caught the shadow changing in 2017–18. Did the wings swing in opposite directions again?

**Established for the images.** From 2023 to 2025, a strip near one wing brightened by about a quarter relative to nearby sky in Webb’s 2.10 µm images. We picked that direction after seeing the change in both Hubble and Webb. The quoted 685 au is the width of our ±3° measuring sector at 15″ from the star. It is not a measured size for a physical structure.

**Inconclusive for a repeat.** Turning the measured 2023 edge by just 3° reproduces almost the whole local brightening. Hubble changed filters, including one sensitive to iron emission. Of two follow-up checks, the short-wave comparison also changed filters and the same-filter 3.60 µm comparison failed its rank requirement. Emission from warm molecular hydrogen can enter both main Webb bands. We cannot tell whether illumination, lines from gas or a moving edge produced the change. **Priority unresolved.**

![A Webb image of the dark wings and two change maps with a strip outlined southwest of EC 82. It brightens in both. A 3° rotation can mimic that strip but misses the other edge. The longer wavelength check fails.](shadow.png)

*North up, east left. A shows the 2023 field on a log stretch. B and C compare later and earlier light on a common clipped log scale. Blank cores are missing data. D rotates either the measured edge or the entire 2023 pattern. E shows the chosen 202° direction, two same-day color controls and the two reserved tests on shaded rows. Bars are systematic sensitivity scales. NASA/ESA Hubble and NASA/ESA/CSA Webb via [MAST](https://mast.stsci.edu/). Product and investigator credits are in the [journal](JOURNAL.md).*

## What the archives add

| Earlier work | Prior measurement or prediction | Here |
|---|---|---|
| [Pontoppidan & Dullemond 2005](https://arxiv.org/abs/astro-ph/0502103) | A compact disk can project the silhouette of EC 82 on a much larger cloud. | The variable strip is thousands of au away in projection. Gas need not travel that far. |
| [Pontoppidan et al. 2020, Figs. 2 and 5](https://arxiv.org/abs/2006.05965) | ~5° western change in Hubble images. Opposite wing motions could reflect a warp or a displaced light source. | Our fit recovers +3.40° west in sky coordinates for those images. Webb gives +1.13° west and +0.33° east at 2.10 µm, both below the 1.6° floor. |
| [Green et al. 2024, §3](https://arxiv.org/abs/2406.13084) and [Webb GO 7087](https://www.stsci.edu/jwst-program-info/program/?program=7087) | F140M highlights reflection. Molecular hydrogen likely dominates much of the extended F210M light in this field and contributes weaker lines to F360M. | Only F210M and F360M repeat in 2023 and 2025. The fraction from gas in this specific strip is unknown. |

## Methods and results

**Wing positions.** Use the 12–18″ annulus, divided into six 1″ slices on each side. Fit a Gaussian dip relative to a line between the shoulders. Take the median center change in acceptable paired slices. Positive position angle (PA) runs from north through east. The [journal](JOURNAL.md) documents the Hubble sign convention, injection recovery, cuts, inner slices and the original failed prediction.

| Later minus earlier | East | West | East minus west | Accepted outer slices E/W |
|---|---:|---:|---:|---:|
| Hubble 2018 minus 2017, F164N vs F160W | −0.62 ± 1.60° | +3.40 ± 2.02° | −4.02 ± 2.02° | 6/6 |
| Hubble 2018 color, F125W vs F164N | +1.38 ± 1.60° | +0.16 ± 1.60° | +1.22 ± 1.60° | 6/6 |
| Webb 2025 minus 2023, F210M | +0.33 ± 1.60° | +1.13 ± 1.60° | −0.80 ± 1.60° | 6/6 |
| Webb 2025 minus 2023, F360M | +1.56 ± 1.60° | −1.64 ± 2.97° | +3.21 ± 3.60° | 6/5 |

The two Webb differences have opposite signs. Neither clears its respective three- or two-error threshold. We tested what the search could have missed by planting opposite shifts on real color backgrounds. For a 2° swing of each wing, only 7–9 of 48 examples cleared even the minimum first-band threshold. At 4° each, 45–46 did. Modest bending could easily escape this test. The working error takes the largest contribution from the frozen floor, 2″ block jackknifes, background windows and changes of origin, including registration on field stars.

**Edge light.** For each ray take the natural log of later divided by earlier brightness. Within each radial slice use the median over ±3° around PA 202°, then subtract the average of the corresponding medians at 190° and 214°. Call the median over outer slices *D*. A uniform gain cancels. The relative change is exp(*D*) − 1. At 2.10 µm the central sector itself rises from 3.78 to 5.23 MJy/sr (+38% by a finer sector extraction). The flanks rise from 6.61 to 7.37 and 2.14 to 2.22 MJy/sr. **Relative to those flanks**, the main estimator gives +26%, roughly +21% to +31% allowing for systematics.

| Comparison by end date | Outer D ± sensitivity | Inner D, 6–12″ | Rank of 202° out of 360 | Role |
|---|---:|---:|---:|---|
| 2017–18 Hubble F160W → F164N | +0.234 ± 0.042 | +0.184 | 3 | Selected after inspection |
| 2018 Hubble F164N → F125W | −0.087 ± 0.058 | −0.090 | 332 | Same-day color control |
| 2024 Webb F200W → F212N | +0.126 ± 0.052 | −0.006 | 7 | Same-day color control, retrospective |
| 2023–25 Webb F360M → F360M | +0.255 ± 0.144 | +0.209 | 19 | **Reserved, failed** |
| 2023–25 Webb F140M → F162M | +0.192 ± 0.046 | +0.254 | 3 | **Reserved, passed** |
| 2023–25 Webb F210M → F210M | +0.229 ± 0.038 | +0.231 | 4 | Selected after inspection |

In our recorded commit sequence the [fixed prediction](https://github.com/EricHe98/astronomy-research/commit/3a6927a5b22a3f9c70243aeef7a0b52c29a04f47) required *D* > 0.10, rank ≤18 and ≥4 positive outer slices. Both reserved pairs gave six positive slices. They add photons but share the telescope orientation within each visit. Adjacent directions overlap. Ranks describe the field and give no false-alarm probability. The sensitivity scale takes the largest of the 2″ block jackknife, the 68th percentile absolute deviation across directions and changes under the [extraction variants](REPRODUCE.md). It is not a Gaussian confidence interval.

**What sets the long-wave rank?** Of the 18 directions stronger than 202°, 13 lie within 5° of a 2025 diffraction spike. These are overlapping rays. We retain them in the original comparison. Registering the fields on three other stars gives an east-minus-west swing of +2.90° at 3.60 µm, versus +3.21° originally. Both are inside the 3.60° error scale.

**Does the strip survive on individual detectors?** Yes. Keeping only unflagged Webb pixels gives *D* = 0.244 (+28%). Moving the reference away from a diffraction spike gives 0.248. Only four of 28 detector-image pairs cover enough of the strip individually. All four give 0.22–0.25. These are another reduction of the same exposures.

## What could overturn it?

1. **A spike or changing color.** A 2023 diffraction spike crosses the 190° flank. Registering on three other stars, moving that flank to 180°, then allowing a tilted sky gives F210M *D* of 0.218, 0.221 and 0.202 respectively. The same sky strip also appears in Hubble images. But the 2024 color control alone would pass the screen. Switching from the broad to the narrow filter reverses which interval looks stronger. We withdraw any inference about when in 2023–25 the change occurred. Molecular hydrogen emission inside F210M remains possible. A second roll angle and nearby line-free continuum would test it.
2. **A moving sharp edge.** Rotate the measured radial-median profile from 2023 by 2° or 3° over fixed cloud texture. This gives *D* = 0.155 or 0.232 against 0.229 measured. Turning the whole image by 3° gives 0.224 but raises the opposite-edge RMS from 0.050 to 0.142. A local displacement can mimic the selected strip even when a rigid turn of the whole image fits poorly.
3. **The apparent recurrence could be a selection effect.** The steep side of an existing shadow is a natural place to find large changes. The near agreement of the two selected amplitudes has no independent significance. Repeat the fixed 202° measurement alongside the full profile before inferring repeated behavior of the disk.

## Physical scale

| Quantity | Value and interpretation |
|---|---|
| Star | EC 82 / HBC 672, roughly 30 solar luminosities, 5,400–6,100 K and 2.5–3.0 solar masses in the models discussed by Pontoppidan et al. (2020). |
| Distance and projected scale | Adopt their Serpens distance of 436 ± 9 pc (~1,420 light-years). The annulus spans 5,230–7,850 au, or 30–45 light-days in projection. The scattering depth is unknown. |
| Transmission | A differential optical-depth decrease of 0.23 (~0.25 mag) would suffice under pure single scattering with a stationary cloud and no extra light. It is not a dust mass measurement. |

[Reproduce the measurements](REPRODUCE.md) · [Decision history and priority](JOURNAL.md) · [Image ledger](images.csv)

## External Handoff

1. Joel Green and the Webb GO 7087 team could use F250M, F300M and F430M to check the role of gas and color at the 2025 epoch.<br>
2. Klaus Pontoppidan and the Hubble shadow team could test whether their optical-depth fits predict both edges.<br>
3. Jes Jørgensen and the GO 5552 team could check the 2024 narrow-band structure against detector-level sky residuals.<br>
4. Repeat F210M at two roll angles with simultaneous line and nearby continuum imaging and optical monitoring.<br>
5. A feature fixed on the sky in continuum would favor changing illumination. A detector-fixed feature or a line-only knot would undermine that explanation.
