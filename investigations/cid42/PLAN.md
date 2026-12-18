# Does the brightness of the two cores in CID-42 change independently?

## Why look here?

[Li et al., JWST Confirms the Nature of CID-42](https://arxiv.org/abs/2307.05852) show two stellar bulges separated by about half an arcsecond in this merging galaxy. They detect an unobscured active nucleus in the southeast (SE). Their imaging leaves open the possibility of an obscured source in the northwest (NW). [Earlier VLA observations](https://academic.oup.com/mnras/article/447/2/1282/2593641) also localize the radio source to the SE. A changing compact source at the NW position would motivate a search for a second active nucleus. Star formation, a transient and imperfect subtraction can also produce a residual. A change only in the SE could measure the variability of the known nucleus in a crowded merger.

On 2026-12-18, searched by CID-42 and CXOC J100043.1+020637.2 for resolved variability and JWST, Roman and Hubble imaging. Existing work establishes the two bulges and the SE active nucleus. I found no published comparison of these four Webb observations with these Roman dates. A new detection needs a further search.

## Metadata-only split

The [frozen selection](inventory.json) uses [public MAST queries](inventory.py) and the archive position 10h00m43.10s +02d06m37.2s. Reuse the range reader from the COSMOS lens study. Actual footprint, valid pixels, detector artefacts and independence need verification. No target pixels have been opened for this study.

- Webb discovery pair, F115W on 10 April 2023 and 21 April 2025. Reserve 15 April 2023 and 11 May 2025. Check actual exposure dates and valid coverage in each mosaic. These closely spaced pairs can repeat a two-year difference. They do not provide a second two-year time interval.
- Roman discovery, F062 and F158 on 24 October and 12 November 2026. Reserve all December images, including separate detectors on 15 December. Match dates within each filter. Calibration drift and PSF changes in the commissioning observations can move light between the cores.

## Predictions and safeguards

Start with the change in SE/NW at matched wavelength. A relative change cannot by itself establish which core changed. Test the cores individually against a local reference from outside their compact centres and inspect the spatial pattern of the difference. A candidate at either nucleus requires a compact residual there. Fit and perturb the registration, photometric scale, PSF and host background. Use injections and control regions to check leakage. If only one component varies, scrambling the other must not reproduce the apparent signal.

Before unsealing the second pair or the December images, freeze the estimator and recovery thresholds. Require at least five estimated errors on the discovery difference and three in the same direction on a separate pair, with signs robust to the frozen alternative reductions. For a Roman claim require a corroborating split by visit or detector. Account for shared reference data. Cross-filter morphology alone is insufficient. A missing pair, an uncontrolled PSF or an unstable registration limits the conclusion to feasibility.

Keep query returns, cutouts and detailed residual arrays under ignored `data/cache/cid42/`. Retain the input manifests, code, compact results and diagnostic figures in Git.

## Footprint amendment before looking at fluxes

The 10 April mosaic places the query centre 19 pixels outside the array. The 21 April 2025 mosaic has only 88% valid coverage in the central 121-pixel square. That is the only science stamp whose coverage mask was counted. No brightnesses, images or nuclear contrasts have been inspected. [Individual detector headers](coverage.json) show that neither 10 April frame includes the centre, four independent exposures cover it on 15 April 2023, and one on each 2025 date. Replace the mosaic pairs above by independent calibrated exposures. The input membership is fixed from detector coverage alone.

| Split | 15 April 2023, observation 099 | 2025 |
|---|---|---|
| Discovery | exposures 1 and 3 (A2 and A4) | 21 April, observation 011, A1, sequence 03101 exposure 1 |
| Reserved | exposures 2 and 4 (A2 and A4) | 11 May, observation 007, B2, sequence 03101 exposure 1 |

Each 2025 exposure is only about 38 detector pixels from an edge. Check DQ, missing pixels and sampling in each stamp. A repeated change can test detector and photometry effects. The common 2023 date remains one astrophysical epoch. The Roman split is unchanged.
