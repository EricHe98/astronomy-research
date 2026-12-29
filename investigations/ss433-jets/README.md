# SS 433 · Visible and infrared light agree on a shift in twin jets

**Established on three nights.** SS 433 fires gas in opposite directions at roughly a quarter of the speed of light. In May and June 2018, visible and infrared light from hydrogen told the same story. The midpoint between the jets’ two spectral lines moved by about 1% of the laboratory wavelength. Simply tilting a pair of equally fast, opposite jets cannot move that midpoint.

**Suggestive of different launch speeds.** If the two peaks came from matched ejections, the implied speed rose from about **24% to 28% of light speed**. We might instead be seeing different clumps light up on opposite sides. These are snapshots 38–39 days apart. They do not show one clump accelerating.

**The planned test was inconclusive.** Only four of 17 nights provided usable pairs in three blocks. The optical predictions came first out of six possible orderings, far short of the required discrimination. A wider search found five strong optical pairs. A retrospective infrared check matched three, in two blocks, and missed both July pairs. The result below is a measurement on those dates. Priority remains unresolved.

![Twin jets and visible spectra, six infrared profiles compared with two predicted positions, and the amount of reflected infrared line overlap as trial speed changes.](jets.png)

*B shows continuum-normalized Hα, with fitted wavelengths over the lines. The strong stationary features extend off scale. C uses different hydrogen transitions on a separate detector. Gaps are masked. The dashed prediction holds the observed separation fixed and sets the midpoint to the one expected at 0.2647 c. D reflects one infrared profile across each trial midpoint and measures how much of the other profile it covers. A value of 1 means identical normalized shapes. None of these curves is a probability.*

## Why this changes what we can measure

Astronomers use these jets to study how a compact object expels matter. A shift measured in only one line could reflect how that particular kind of light escapes from the gas. Here a change equivalent to **about 11,000 km/s in inferred launch speed** survives a change of hydrogen transition and detector. The next test needs to identify corresponding clumps on opposite sides. A more precise measurement of a single peak would leave that ambiguity in place.

| Prior work | What it established | This comparison |
|---|---|---|
| [Abell & Margon (1979)](https://doi.org/10.1038/279701a0) and [Eikenberry et al. (2001)](https://arxiv.org/abs/astro-ph/0107296) | Opposite precessing jets. Long-term fit 0.2647 ± 0.0008 c, 162.375 d | Test the line-pair midpoint without requiring the precession curve to predict the direction correctly |
| [Blundell & Bowler (2004)](https://arxiv.org/abs/astro-ph/0410456) and [Blundell, Bowler & Schmidtobreick (2007)](https://arxiv.org/abs/0708.2930) | Speed variations already known from radio and optical work. Long-term optical RMS 0.013 c under symmetry, with multiple peaks in a day | Compare visible and infrared profiles of the same outflows. The selected two-epoch difference is not a population RMS |
| [Waisberg et al. (2019)](https://arxiv.org/abs/1811.12564) | Five 2017 X-shooter nights, up to 20 pairs of lines. Interferometry distinguishes compact and older knots | Four of five benchmark pairs recovered in Hα. Use a separate 17-night campaign for the test |
| [Picchi et al. (2020)](https://arxiv.org/abs/2007.09615) | Used the same 2018 programme to study the binary and its wind, including variable absorption in May | Measure the **moving** line pairs. The reported July 17–18 outburst came after the July 13–14 visits |

## Methods and measurements

We used all 66 [ESO X-shooter](https://archive.eso.org/) products from programmes 099.D-0666(B) and 0101.D-0696(A). The visible and infrared detectors integrated for 1,260 and 1,248 seconds. The three arms' exposure-span midpoints agree to within 19 seconds. They share a telescope, atmosphere and epoch. They record different photons at widely separated wavelengths.

For each moving line, z is its barycentric wavelength divided by its laboratory wavelength, minus one. The average of the two values of 1 + z equals the relativistic factor γ if the two jets have equal and opposite velocities. The directional shifts cancel. Then β = √(1 − γ⁻²) and the speed is β times the speed of light, c. We use c Δγ in km/s to express a wavelength change on a familiar scale. **It is not a change in physical speed.**

| Date in 2018 (UTC) | Hα lower / higher z | Infrared lower / higher z | Apparent speed, visible / infrared | Angle to sightline from Hα |
|---|---:|---:|---:|---:|
| May 13 | −0.02543 / +0.08629 | −0.02518 / +0.08600 | 0.241 / 0.241 c | 77.0° |
| June 20 | −0.11838 / +0.20079 | −0.11882 / +0.20039 | 0.279 / 0.277 c | 56.6° |
| June 21 | −0.11727 / +0.20136 | −0.11787 / +0.20100 | 0.281 / 0.280 c | 57.1° |

These are retrospective local profile fits. Angles and speeds assume symmetric ejection. The infrared pair uses Paschen β and α in May, then α on both sides in June. The expected June Paschen β feature lands on a masked region near stationary oxygen at 1.129 μm. Switching lines after inspecting the spectra disqualifies this comparison as a pass of the original test.

### The selection matters

1. **Planned search.** Fit both systems separately within ±0.025 in z of an approximate precession model. Compare predicted Hα shifts with independently selected Paschen β on the lower side and Paschen α on the higher side. The usable dates were June 14, June 20–21 and July 13. The block-mean squared-error scores were 2.56 for the visible prediction, 17.23 for 0.2647 c and 16.84 for the best constant. Lower is better. The prediction improved on both constants in all three blocks. The best possible rank was 1/6, versus a required fraction below 0.01.
2. **Wider optical search.** Several bright May peaks fell outside the search windows. We doubled the search radius and specified five optical pairs before opening infrared data. A local infrared check retaining the same transitions passed the coverage and other cuts only on May 13. It failed as a comparison across dates.
3. **Retrospective check.** Search the infrared spectra separately over ±0.050 in z, masking stationary Brackett lines and changing the lower transition when precession puts it near 1.13 μm. Three of the five strong visible pairs matched on both sides to within 1,200 km/s. Neither July pair did. The search picked 1,246 nm instead of 1,183–1,187 nm, close to the predicted receding He I line. The five-night root-mean-square (RMS) mismatch is 6,338 km/s, essentially tied with the fixed-speed 6,329 km/s. This procedure does not reliably recover an arbitrary night.

### How much of the shift survives?

- **Detector and profile choice.** The wide searches give May-to-June shifts of 3,401 and 2,909 km/s in c Δγ. Refitting the three matched nights gives 3,357 and 3,227 km/s. Switching continuum, line shape, peak estimator and subtraction of other nights spans 3,174–3,419 km/s in the refits. Five stationary features shift by less than 100 km/s each. June 20 and 21 count as **one** block.
- **Error scale.** The 2017 injections motivate a 600 km/s comparison scale per block. Adding 210 km/s in quadrature for orbital motion gives roughly 0.008 c in May and 0.007 c in June, or 0.011 c on the difference for independent blocks. These are stress scales. The sample was selected, the two blocks cannot calibrate a tail probability, and the scales omit a mistaken physical pairing.
- **Shape versus midpoint.** With a separate center chosen from Hα on each night, 93%, 80% and 76% of the normalized infrared line cores overlap under reflection. Even giving a constant center independent ±225 km/s adjustments each night and its choice of processing variants, at least one night has at most 12% infrared overlap and at most 17% in visible light, evaluating the bands separately. This describes the observed portions. It cannot rule out emission hidden under stationary lines, absorption or gaps.

## What could overturn the interpretation?

**The strongest rival is unequal illumination.** At 0.2647 c, the two sides would need to sample directions differing by 2.2–2.8°. Smooth precession during the light-travel delay gives only about 0.02–0.24° for illustrative emission distances of 11–45 au. But different ejections can have different directions and ages. On May 16–17, visible peaks recur about 1,800 km/s apart while a bluer feature grows especially prominent in infrared. A fit can keep three velocities fixed and vary the strengths and widths. This illustrates a genuine ambiguity in pairing the gas.

**What would settle it.** Resolve individual ejections on both sides, follow their angular motion and compare their emission at matching launch times. If their speeds stay constant while their brightnesses trade places, the interpretation as changing launch speed fails. If re-extraction with telluric standards or a better separation of stationary lines removes the infrared agreement, the cross-line measurement itself weakens.

[All line candidates and flags](lines.csv) · [Optical predictions](optical.csv) · [Design, controls and failed checks](JOURNAL.md) · [Offline replay](REPRODUCE.md)

## External Handoff

1. The Global Jet Watch team could look for continuous Hα coverage of 2018 May 13–17 and June 20–21.
2. Idel Waisberg and the X-shooter programme team could check the affected oxygen and Brackett blends in individual exposures.
3. The GRAVITY Collaboration could test which infrared features arise from spatially distinct knots.
4. Simultaneous radio imaging and spectroscopy could pair oppositely directed knots by launch date.
5. Separate a change in both proper motions from a change in which clumps are bright before inferring a new launch speed.
