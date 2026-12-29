> **Why this stopped** — The two Webb bands disagree on how the wings moved. Only one of two reserved tests of a bright strip passed.<br>
> Repeated images at different telescope orientations in the same continuum filter could show whether both edges swing together or only one strip changes.

# The Serpens Bat Shadow brightened along one edge

A young star lights up a cloud like a lamp behind a screen. A small disk close to the star blocks some rays, casting two immense dark wings. Hubble caught the shadow changing in 2017–18. Did the wings swing in opposite directions again?

**Inconclusive for the moving wings. Established for a narrower measurement.** Between 2023 and 2025, Webb saw a strip on the southern edge of the western wing brighten by **about a quarter relative to its neighbors** in the same 2.10 µm filter. At the middle of the measured region, that strip is about 685 Earth–Sun distances wide. A smooth turn of the broad shadow misses most of that change. This gives models of the inner disk a second target beyond tracking the darkest part of the shadow.

**Suggestive repeat change in illumination.** Hubble shows a similar brightening in the same direction. We picked the strip after seeing both comparisons. Of two additional Webb tests fixed in advance, the shorter wavelengths passed and 3.60 µm missed by one rank. A filter change alone can also make a strip stand out. **Priority unresolved.** These data do not identify a companion, prove a warp or establish a repeating clock for the shadow.

![A Webb image of the dark wings and two change maps with a strip outlined southwest of EC 82. It brightens in both. A 3° rotation can mimic that strip but misses the other edge. The longer wavelength check fails.](shadow.png)

*North up, east left. A shows the 2023 field on a log stretch. B and C compare later to earlier light on the same clipped log scale after normalizing each field. Blank cores are missing data. D compares observed profiles with two rotations of the 2023 pattern. E shows the 202° strip, including two same-visit color controls and the two withheld tests on the shaded rows. Bars are systematic sensitivity scales. Image data from NASA/ESA Hubble and NASA/ESA/CSA Webb via [MAST](https://mast.stsci.edu/), products and investigator credits below.*

## What the archives add

| Earlier work | Prior measurement or prediction | Here |
|---|---|---|
| [Pontoppidan & Dullemond 2005](https://arxiv.org/abs/astro-ph/0502103) | A compact disk can project the silhouette of EC 82 on a much larger cloud. | The variable strip is thousands of au away in projection. Gas need not travel that far. |
| [Pontoppidan et al. 2020, Figs. 2 and 5](https://arxiv.org/abs/2006.05965) | ~5° western change in Hubble images. Opposite wing motions could reflect a warp or a displaced light source. | Our fit recovers +3.40° west in sky coordinates for those images. Webb gives +1.13° west and +0.33° east at 2.10 µm, both below the 1.6° floor. |
| [Green et al. 2024](https://arxiv.org/abs/2406.13084) and [Webb GO 7087](https://www.stsci.edu/jwst-program-info/program/?program=7087) | The 2023 images already show EC 82, especially in reflected light at 1.40 µm. Program 7087 targets the shadow's wavelength dependence. | Compare the 2023 and 2025 observations in two identical bands. The clearest change is on one edge. |
| [VSX 2390487](https://www.aavso.org/vsx/index.php?view=detail.top&oid=2390487) via VizieR | A 695-day variation of the star. | Gaia and ZTF have similar phases at that period. The few shadow images cannot link the two. |

## Methods and results

**Wing positions.** Use the 12–18″ annulus, divided into six 1″ slices on each side. Fit a Gaussian dip relative to a line between the shoulders. Take the median center change in acceptable paired slices. Positive position angle (PA) runs from north through east. The [journal](JOURNAL.md) documents the Hubble sign convention, injection recovery, cuts, inner slices and the original failed prediction.

| Later minus earlier | East | West | East minus west | Accepted outer slices E/W |
|---|---:|---:|---:|---:|
| Hubble 2018 minus 2017, F164N vs F160W | −0.62 ± 1.60° | +3.40 ± 2.02° | −4.02 ± 2.02° | 6/6 |
| Hubble 2018 color, F125W vs F164N | +1.38 ± 1.60° | +0.16 ± 1.60° | +1.22 ± 1.60° | 6/6 |
| Webb 2025 minus 2023, F210M | +0.33 ± 1.60° | +1.13 ± 1.60° | −0.80 ± 1.60° | 6/6 |
| Webb 2025 minus 2023, F360M | +1.56 ± 1.60° | −1.64 ± 2.97° | +3.21 ± 3.60° | 6/5 |

The two Webb differences have opposite signs. Neither clears its respective three- or two-error threshold. We tested what the search could have missed by planting opposite shifts on real color backgrounds. For a 2° swing of each wing, only 7–9 of 48 examples cleared even the minimum first-band threshold. At 4° each, 45–46 did. Modest bending could easily escape this test. The working error is the largest of the frozen floor, the 2″ block jackknife and sensitivity to centering and background windows.

**Edge light.** For each ray take the natural log of later divided by earlier brightness. Within each radial slice use the median over ±3° around PA 202°, then subtract the average of the corresponding medians at 190° and 214°. Call the median over outer slices *D*. A uniform gain cancels. The relative change is exp(*D*) − 1. At 2.10 µm the central sector itself rises from 3.78 to 5.23 MJy/sr (+38% by a finer sector extraction). The flanks rise from 6.61 to 7.37 and 2.14 to 2.22 MJy/sr. **Relative to those flanks**, the main estimator gives +26%, roughly +21% to +31% allowing for systematics.

| Images in chronological order | Outer D ± sensitivity | Inner D, 6–12″ | Rank of 202° out of 360 | Role |
|---|---:|---:|---:|---|
| Hubble F160W → F164N | +0.234 ± 0.042 | +0.184 | 3 | Selected here and below |
| Webb F210M → F210M | +0.229 ± 0.038 | +0.231 | 4 | Selected |
| Webb F360M → F360M | +0.255 ± 0.144 | +0.209 | 19 | **Withheld, failed** |
| Webb F140M → F162M | +0.192 ± 0.046 | +0.254 | 3 | **Withheld, passed** |
| Hubble 2018 F164N → F125W | −0.087 ± 0.058 | −0.090 | 332 | Color control |
| Webb 2024 F200W → F212N | +0.126 ± 0.052 | −0.006 | 7 | Color control, retrospective |

The [fixed prediction](https://github.com/EricHe98/astronomy-research/commit/3a6927a5b22a3f9c70243aeef7a0b52c29a04f47) required *D* > 0.10, rank ≤18 and ≥4 positive outer slices. Both reserved pairs gave six positive slices. They add photons but share the telescope orientation within each visit. Adjacent directions overlap. Ranks describe the field and give no false-alarm probability. The sensitivity scale takes the largest of the 2″ block jackknife, the 68th percentile absolute deviation across directions and changes under the [extraction variants](REPRODUCE.md). It is not a Gaussian confidence interval.

**Does the brighter strip survive on the camera itself?** Yes. Using only pixels with no quality flags on individual Webb detectors gives *D* = 0.244 (+28%). Moving the reference away from a diffraction spike gives 0.248. Only four of 28 possible detector-image pairs cover enough of the strip on their own. All four give 0.22–0.25. These are another reduction of the same exposures.

## What could overturn it?

1. **A spike or changing color.** A 2023 diffraction spike crosses the 190° flank. Registering on three other stars, moving that flank to 180°, then allowing a tilted sky gives F210M *D* of 0.218, 0.221 and 0.202 respectively. The same sky strip also appears in Hubble images. But the 2024 color control alone would pass the screen. Switching from the broad to the narrow filter reverses which interval looks stronger. We withdraw any inference about when in 2023–25 the change occurred. Molecular hydrogen emission inside F210M remains possible. A second roll angle and nearby line-free continuum would test it.
2. **A moving sharp edge.** Shifting the fitted smooth trough +3° over fixed cloud texture gives *D* = 0.040. Rotating the entire earlier image +3° gives 0.224, close to the observed 0.229. That rotation triples the residual RMS at the opposite edge (0.050 to 0.142). It moves the cloud texture and spikes too. A sharper moving shadow on a fixed cloud could still work. Observations that track both edges together could distinguish a turn from a changing gap in the screen.
3. **The apparent recurrence could be a selection effect.** The steep side of an existing shadow is a natural place to find large changes. The near agreement of the two selected amplitudes has no independent significance. Repeat the fixed 202° measurement alongside the full profile before inferring repeated behavior of the disk.

## Physical scale

| Quantity | Value and interpretation |
|---|---|
| Star | EC 82 / HBC 672, roughly 30 solar luminosities, 5,400–6,100 K and 2.5–3.0 solar masses in the models discussed by Pontoppidan et al. (2020). |
| Distance and projected scale | Adopt their Serpens distance of 436 ± 9 pc (~1,420 light-years). The annulus spans 5,230–7,850 au, or 30–45 light-days in projection. The scattering depth is unknown. |
| Transmission | A differential optical-depth decrease of 0.23 (~0.25 mag) would suffice under pure single scattering with a stationary cloud and no extra light. It is not a dust mass measurement. |
| Direct starlight | At 695 days the fitted semi-amplitudes are 0.270 ± 0.047 mag in Gaia G, 0.207 ± 0.042 in ZTF g and 0.183 ± 0.019 in r. A Keplerian period that long would correspond to 2.1–2.2 au at the assumed stellar mass. Seasonal aliases and non-orbital variability remain. |

[Reproduce the measurements](REPRODUCE.md) · [Decision history and priority](JOURNAL.md) · [Image ledger](images.csv) · [Optical measurements](optical.csv)

## External Handoff

1. Joel Green and the Webb GO 7087 team could compare the fixed strip with their wavelength-dependent shadow model.<br>
2. Klaus Pontoppidan and the Hubble shadow team could test whether their optical-depth fits predict both edges.<br>
3. Jes Jørgensen and the GO 5552 team could check the 2024 narrow-band structure against detector-level sky residuals.<br>
4. Repeat F210M at two roll angles with simultaneous line and nearby continuum imaging and optical monitoring.<br>
5. A feature fixed on the sky in continuum would favor changing illumination. A detector-fixed feature or a line-only knot would undermine that explanation.
