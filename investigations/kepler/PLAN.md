# Do two periodic dimmings come from the same star?

**18 December 2026 · Before opening any target pixels or downloading transit centroids.**

The Kepler instrument often blended neighbors into the same pixels. When a target has several transit signals, a physically important question is whether they all cross the same star. Signals on different stars can invalidate orbital-spacing or dynamical arguments. Flux from another star also biases the inferred radius. Resolving another point of light cannot identify the eclipsed star by itself.

### Prior work and scope

Wilson Ching Wai Fung’s [PID 1087 survey](https://skydex.org/roman-1087-kepler-companions) already reports a search around 1,265 confirmed Kepler hosts, including six proposed companions. The [prior measurements](https://github.com/macrogrants/skydex/tree/main/findings/code/roman-1087-kepler-companions) and earlier [Robo-AO survey](https://doi.org/10.3847/1538-3881/aab042) are comparison material. [Studies of binary companions to compact multis](https://doi.org/10.3847/1538-3881/ae5622) and [Kepler validation work](https://doi.org/10.1088/0004-637X/784/1/44) motivate a differential host test. No novelty attaches to a previously reported pair.

### Feasibility and sample

Crossmatch the [DR25 KOI table](https://exoplanetarchive.ipac.caltech.edu/docs/API_kepcandidate_columns.html) to the individual WFI footprints of [dataset E](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/image-mosaics-datasets). The first query deliberately omits centroid columns. Keep pipeline candidates with archive dispositions CANDIDATE or CONFIRMED, at least eight transits and model signal-to-noise of at least 20. Require two such signals on one KIC target, with at least two WFI frames covering a five-arcsecond margin around the nominal position. Report counts including the attrition at each step. A polygon match needs a per-image transform check before inclusion in a pixel analysis. Inspect the quality of each exposure because both survey epochs have known pointing or focus issues.

Rank on the expected precision of a relative centroid, separation and brightness of neighboring stars, multiple Roman pointings, absence of a known solution and scientific consequences. Use Gaia, earlier high-resolution data and Roman positions to define possible source vectors before reading transit centroid offsets. Flag major proper motion, saturation, known binaries, harmonics, transit timing variations and earlier claims for each target.

### Decision gates

For each viable pair, freeze the predicted on-sky vector at Kepler's epoch, the signal identities, data split, error floor, comparison sample and orientation test before examining the transit-dependent evidence. A split must be reproducible on independent groups of quarters, agree with the resolved displacement in direction and size, and survive controls for dilution, systematic offsets, overlapping transits, eclipsing binaries and the sample search. Published DR25 offsets aggregate the same quarters and cannot be counted as independent evidence from Kepler pixels. Reserve them until the separate quarter tests are defined. Seek independent photometry or a separate spatial observation to verify any proposed reassignment. Do not call an eclipse a planet without validation.
