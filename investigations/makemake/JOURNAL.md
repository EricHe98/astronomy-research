# Can Makemake's moon pass in front of the dwarf planet?

## Opportunity screen · 30 December 2026 UTC

Before opening images, compare three tests using literature and MAST target and program metadata.

* **Makemake.** Is the moon's orbit now edge-on enough for shadows or transits? Rebuild the twelve [Bamberger](https://arxiv.org/abs/2509.05880) detections in 13 Hubble visits, including [Parker et al.'s discovery](https://arxiv.org/abs/1604.07461). Predict all four 2025–26 Hubble visits with both pole choices. The line of sight has changed by several degrees. At a 0.59″ orbital radius the two mirror forecasts could separate by ~0.1″ or more (vs ~0.01–0.03″ centroid errors). Test the sky position separately in Webb spectroscopy. An event season changes when and whether to watch for transits that could measure the moon's size.
* **Gonggong.** Does Xiangliu really speed up and slow down much more than most other big icy worlds' moons? For e ≈ 0.29 the characteristic departure is ~0.1″ vs errors of order 0.02″. Use the 2009–10 discovery images as benchmarks and 2017–19 Hubble visits for the orbit. One 2022 Webb IFU visit might check the solution. [Kiss et al. 2026](https://meetingorganizer.copernicus.org/EPSC2026/EPSC2026-1136.html) have already revisited this exact eccentricity with newer Hubble data.
* **Quaoar.** Has Weywot's orbit turned enough to measure the dwarf planet's flattening? The old e ≈ 0.14 vs near-circular models differ by tens of mas against ~5–20 mas astrometry. Benchmark the 2006 discovery epoch and compare the 2023 occultation, but [Proudfoot et al.](https://doi.org/10.3847/PSJ/ae18da) already fit non-Keplerian motion and [the occultation analysis](https://doi.org/10.3847/PSJ/aeb2e7) is published.

Choose **Makemake**. [Proudfoot et al. DPS 2026](https://baas.aas.org/pub/2026n7i403p08) have already announced new Hubble work on this orbit, so make no priority claim. The question here is whether a mirror solution actually predicts the subsequent images and what the geometry implies for event searches.

| Prior | Period | Orbit radius | Viewing geometry or prediction |
|---|---:|---:|---|
| Parker et al. 2016 | >12.4 d for a circular orbit | ≥21,000 km estimate | Separation ~0.58″ in April 2015, ~7.8 mag fainter |
| Bamberger v3, Table 1 and §3 | 18.023 ± 0.017 d | 22,250 ± 780 km | 83.7 ± 1.0° to the sightline, possible mutual events ~7 ± 2 years either side of January 2018 |
| New test | — | — | The near and far parts of each orbit see different projected separations as Earth and the dwarf planet move. Test both mirror families. |

## Design frozen before images

1. **Development set.** HST programs 13668, 15207, 15500 (212 archive rows). Use F350LP across visits, check F606W/F814W when useful. Count all attempted visits, including the April 2015 non-detection. Fit the primary center and subtract its glare in detector coordinates. Search the full 0.10–0.90″ annulus for compact sources, without supplying predicted positions to the peak finder. Reject cosmic rays and static optical artifacts by requiring recurrence across exposure splits and testing PSF subtraction alternatives. Check the 2015 discovery and at least 8 of the 11 later reported detections within 2 UVIS pixels (≈80 mas). Quantify selection, scatter and false maxima on off-axis rotations and injected PSFs in real images, including diffraction spikes. The identities and Bamberger's table are known.
2. **Forecast freeze.** Fit relative sky coordinates using changing observer direction, range and light time. Use east and north, with x′ west in Table 1 converted to east. Search for period aliases, compare circular and eccentric fits and both mirror poles. Before opening new visits commit predictions and selection for every visit of HST 18006 (48 public F350LP exposures at four epochs). Do not infer a position from a non-detection. Score both families with the same phase, timing and astrometric uncertainty treatment. Require ≥2 clear, repeatable new locations and a separation of fits by Δχ² ≥16 to prefer a family, stable to dropping any one new date, imposing ≥10 mas per-coordinate visit errors and checking the impact of eccentricity. Stress imperfect primary centers, background stars and secular turning of the orbit. If this fails, report surviving families together. Do not decide by a narrow phase prediction alone.
3. **Independent check.** Keep public Webb NIRSpec IFU cubes (1254 and 9453) unopened until sky forecasts are recorded. Inspect the predicted satellite against matched-radius controls, separated wavelength blocks and repeat visits where possible. Use deep methane absorption by the primary for contrast. Record angular resolution, IFU artifacts and sensitivity limits. Multiple reductions of one visit are not independent. No use of proprietary 9609 data. If sensitivity is poor, count only what independent years of Hubble data can decide.
4. **Physics.** Estimate the mass from relative orbit size and period. Test projected separation at inferior and superior conjunction from Earth and Sun separately, including the periodic change in viewpoint, the finite sizes and uncertain orbital pole. A transit season requires a limb overlap on a specific orbit. Compare plausible radii and propagate visit-level and model uncertainty. No event detection claim from geometry. If projection errors span overlap and miss, give conditional windows or an inconclusive answer. Check priority by object, aliases and coordinates before claiming novelty.

## Recorded forecasts · HST 18006 and Webb

I inspected the old images and set the following rules on them. Fit a Moffat core and wings in the calibrated detector frames, align, and subtract other 40 s F350LP visits with a regularized fit for focus. For long frames replace saturated central columns in the fit region with reference pixels. In the 2.55–22.6 pixel annulus take the strongest compact-filter peak. Require a local contrast score ≥6 in the stack and ≥3 at that position in each interleaved half, half-stack centroids within 0.8 pixel, Gaussian width 0.55 to <1.4 pixels. Search on F350LP alone for uniformity. Retain ambiguous visits as misses. Scores measure the contrast against nearby residuals, with no assumption of Gaussian tails.

Recovered Parker's 2015 April 27 moon at (+128,+560) mas vs (+124,+558) in their Table 1, plus 8 of the 11 later Bamberger detections. The three later misses are the close passes. April 29 also yields no detection. At the discovery contrast, injections at random position angles in the same glare recover 0/156 inside 3–7 pixels, 69/156 at 7–10 and 151/156 at 10–17. The 95th percentile of recovered radial errors at 10–17 pixels is 13.2 mas. No second peak passed in the 13 full-visit searches (627 off-source maxima, strongly correlated). These are development data. The early circular fits give 18.04296 and 18.04349 d. The nominal preference (χ² 2.12 vs 12.39 using 10 mas per axis) misses 16 and allowing eccentricity gives 1.56 vs 10.26. Mirror A has ascending-node vector toward the northeast, where ascending here means the satellite crosses away from us. B interchanges which end crosses away. These numerical predictions are from the early fit alone, in mas east and north of the primary. Errors are marginal 1σ model spreads from the early fit, excluding future measurement noise.

| Unopened visit | A circular | B circular | A free eccentricity | B free eccentricity |
|---|---|---|---|---|
| HST ifmc01 | +123 ±19, +555 ±21 | +178 ±9, +522 ±27 | +122, +552 | +176, +521 |
| HST ifmc02 | −57 ±23, −464 ±40 | −149 ±15, −410 ±45 | −53, −459 | −145, −400 |
| HST ifmc03 | +202 ±7, +528 ±26 | +169 ±9, +544 ±20 | +202, +528 | +169, +545 |
| HST ifmc04 | −187 ±11, −573 ±13 | −182 ±5, −575 ±8 | −185, −576 | −183, −578 |
| Webb 1254 G140M | +36 ±14, +394 ±31 | +106 ±12, +355 ±32 | +35, +390 | +104, +353 |
| Webb 1254 G235M | +35 ±14, +392 ±31 | +105 ±12, +353 ±32 | +34, +388 | +104, +351 |
| Webb 1254 G395M | +33 ±14, +388 ±31 | +104 ±12, +350 ±32 | +33, +385 | +103, +348 |
| Webb 9453 o002 | +18 ±24, +390 ±50 | +125 ±18, +331 ±53 | +16, +384 | +122, +325 |
| Webb 9453 o003 | −7 ±24, +337 ±54 | +108 ±19, +274 ±56 | −9, +330 | +105, +267 |
| Webb 9453 o001 | −149 ±16, −90 ±63 | −29 ±21, −155 ±60 | −151, −101 | −35, −170 |
| Webb 9453 o013 | −9 ±23, +297 ±59 | +80 ±21, +245 ±61 | −12, +290 | +77, +237 |

Use the same detection rules on 18006. Score forecast residuals with a full cross-visit covariance plus 10 mas per new axis. Test the Δχ² gate on joint orbit refits, allowing each family to change phase and period. Require the same winner after single new date deletions. A close conjunction or a source unrecognizable in a second instrument has no astrometric weight. Test the Webb sky predictions with both signs of the east offset allowed. Treat 1254 as one date, and the February 3–4 data as correlated.

Before sealing these coordinates, the literature search returned titles and partial metadata for two late December deposits on the system. [Jimenez Alba](https://doi.org/10.5281/zenodo.25726824) reports Webb detections in o003 and o013, and [Aryg](https://doi.org/10.5281/zenodo.25647333) reports Gaia reflex work. I know those recoveries are claimed. I have deferred reading their numerical astrometry and fitted orbits until after this forecast. No claim to priority for detection or orbit fitting.
