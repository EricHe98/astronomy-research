# Could a second hidden black hole make the other centre of this galaxy flicker?

**Prospective feasibility decision · 18 December 2026 · Before target brightness measurements**

One centre of this merging galaxy shines because a black hole is feeding, and we want to know whether its neighbour flickers too.

## Decision and score

An independently changing compact source in the northwest (NW) would give observers a reason to prioritize high-resolution spectroscopy of that nucleus. Supernovae and compact star formation would still be alternatives. An upper bound can only rule out a specified amount of *variable, unobscured light*. A constant or obscured active nucleus can evade it. Merely detecting a change in the already known southeast (SE) source has low novelty.

**Science 3/5 conditional on resolving a weak compact NW change, otherwise 1/5. Story 4/5.** The deciding image would show both nuclei, their signed changes on matched scales, the result of displacing the host by the registration uncertainty and a control galaxy. There is no discovery image if the two explanations cannot be distinguished.

## Prior work and starting numbers

| Prior source | Earlier value | Prospective comparison |
|---|---|---|
| [Civano et al.](https://arxiv.org/abs/1205.0815), [Blecha et al.](https://arxiv.org/abs/1205.6202) | z = 0.359, 0.495″ or 2.46 kpc separation. NW 3σ X-ray upper limit about 4% of observed X-ray flux | Infrared continuum changes. No assumed conversion of this upper limit to F115W |
| [Li, Zhuang & Shen, Table 1, Model A](https://arxiv.org/abs/2307.05852) | F115W SE point source 21.28, SE bulge 20.19 and NW bulge 19.49 AB mag, formal errors ±0.01 mag. No comparable NW point measurement | Calculate what residual calibration accuracy is required for a weak NW source |
| [VLA](https://academic.oup.com/mnras/article/447/2/1282/2593641) | Radio emission identified with the SE nucleus | No new radio constraint |
| [MacLeod et al.](https://arxiv.org/abs/1004.0276) | Quasar variability depends on time, wavelength and luminosity | Test explicit fractional changes, without assigning their population law to a possibly obscured nucleus |
| [Alard & Lupton](https://arxiv.org/abs/astro-ph/9712287) | Kernel matching for difference images | Test sensitivity to imperfect scale, width and registration before considering subtraction |

Searched by CID-42, CXOC J100043.1+020637.2, component, passband and survey on 18 December. No direct delayed F115W comparison found in the retrieved publications. The [earlier plan](PLAN.md) documents the coverage correction and the one mosaic mask already counted. The [coverage table](coverage.json) has six usable detector footprints of eleven. No reserved brightness measurement has been made. Compare the two epochs at their actual sampling, without counting four 2023 frames as four epochs.

## Signal versus systematic

A 21.28 AB point source supplies about 11 µJy. A hypothetical NW source with 5% as much escaping light and a 10% change would vary by 0.056 µJy. This is a design case, not a prediction or a bound from the X-rays. Also test escaping fractions of 1, 10 and 20% and variability amplitudes of 5 and 20%. The NW bulge supplies about 58 µJy in total. Even 1% of just a tenth of that total is comparable to the fiducial change. **Stop before photometry** unless the expected false residual is well below the fiducial change and the five-error test is feasible. The primary deliverable at this stage is a feasibility calculation using published profiles only.

Adopt circular Sérsic bulges and an SE point source with 0.495″ separation. At each centre estimate the background-subtracted light inside 0.062″ for Webb and 0.165″ for Roman. Vary radius by 25%, differential flux scale by 0.1, 0.5 and 1%, image width by 1, 3 and 5%, and centring by 0.03 and 0.10 pixel in both directions along the line of centres. Quote effects in point-source-equivalent µJy. These are deterministic tolerances, not calibrated probabilities. F606W and F150W stand in for the nearby Roman bands only for order-of-magnitude estimates. Do not fit or inject into the target images.

The two Webb splits vary photons and detectors but share the 2023 event, instrument, colour and reduction. Both later exposures are about 38 pixels from an edge. A single exposure per later epoch cannot reconstruct the undersampled PSF by dithering. Roman supplies new dates, filters and detector geometry. It cannot repeat the same two-year event. A method intended to infer a second active nucleus would also need an independent physical tracer.
