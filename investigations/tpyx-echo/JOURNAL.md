# Did the gas and dust around T Pyx travel together?

## Before the measurements · 29 December 2026 UTC

A nova flash illuminated six patches of dust. If the patches move with nearby gas, **can their measured speeds tell us which distance to the star makes sense?** A factor of 1.85 in distance changes the luminosity by 3.4. An alternative outcome is valuable too. If the emitting gas follows a different path from the reflectors, its speed cannot settle this distance.

Opportunity screen before opening science data. T Pyx offers six published delays, a different telescope measuring gas velocities a decade later, and a predicted 250–325 km/s separation of the extreme hypotheses across the four key patches. HH 30's [jet-source orbit](https://arxiv.org/abs/1206.3391) would give a 41 mas radius at 140 pc, comparable to the ridge registration problem between old optical Hubble and infrared Webb images. For [Eta Carinae](https://arxiv.org/abs/2305.13216) we could benchmark the −513 and −146 km/s foreground gas. Our narrow MAST query found no public post-2021 Hubble spectra at the central position for a matched 2025 test. We choose T Pyx.

| Prior evidence | What we can test independently |
|---|---|
| [Sokoloski et al. 2013](https://arxiv.org/abs/1305.5245), Fig. 3, Table 2. Four N/S delays give 4.8 ± 0.5 kpc assuming a ring centered on the nova. | At this distance the N/S gas should be close to systemic, while both western patches should recede. |
| [Izzo et al.](https://arxiv.org/abs/2312.04277), 3.55 ± 0.77 kpc from expansion of the new polar ejecta. | Older N/S knots should recede by 159–211 km/s. |
| [Santamaría et al.](https://arxiv.org/abs/2402.07879), discuss 2.6 kpc and already map MUSE velocities. At 2.6 kpc the bulk 2011 ejecta cannot yet have hit the outer ring. | At the nearer distance the old N/S reflectors must be behind the star, receding at 249–325 km/s if they coast. A changing illuminated surface can mimic proper motion. |

### Fixed design

1. Use all six published regions. Lock positions from Fig. 3 and HST GO 12448 F547M time differences before opening the velocities. Include July 2011 as a null and 2012 late images as a baseline check. Locate the star and reject diffraction features with other angles, image differences and injected sources. Benchmark the reported N/S echoes without velocity guidance. Flag a missing patch, a displacement over 0.3″ from the expected radius or an unresolved competing feature instead of moving the aperture to match the gas. Use 2013 HST F658N to check correspondence with line-emitting knots, recognizing the blend. No fit to the nova distance from our HST photometry alone.
2. Use all public ESO 108.22A4 MUSE cubes covering each region. Count sky and narrow-field exclusions. Keep the published angles in the light-travel calculation. Project to the observation epoch by radial expansion from 1866 with a shared age range of 130–165 years in 2011, ±0.2″ position stress and an additional ±0.4″ aperture stress. At 1″ seeing the two north apertures and two south apertures can overlap. Treat the field as three groups N, S and west. Use night and sky sector as blocks, never spaxels as replicates.
3. On independent E/W ring sectors outside all six regions, recover the red west and blue east signs, separation >400 km/s, midpoint within 70 km/s of +90 km/s. Search profiles without supplying predicted velocities. Require realistic narrow and double profile injections into local residuals, empirical blanks, and angularly displaced apertures on the same ring. Calibrate the recovery of signs and multiple components before interpreting target scores. Use the air or vacuum wavelength convention and velocity reference documented by the archive.
4. Primary gas tracer Hβ in 0.6″ radius apertures, subtract a local spectral continuum, search ±1,000 km/s about systemic. Report components separated by ≥150 km/s if the second is ≥1/3 the dominant height and ≥4 local noise scales. Use ≥5 scales for a main peak, a 60 km/s minimum velocity uncertainty, and the larger of block scatter and aperture shifts. Use [O III] 5007 separately as an excitation sensitivity check. Never use Hα blended with [N II] as the deciding velocity. Do not select a velocity component for agreement with a distance.
5. Compare all four N/S measurements with each fixed prediction in [forecast.py](forecast.py). Use signed residuals and mean squared standardized residual within each group, sum over groups. Require both N and S to prefer the same model, total score gain ≥9 against each rival for a preferred distance, and no >2-scale group miss in that model. Report also the score against a flat systemic prediction and angular rotations, which retain ring gradients. These are screening rules. Test group dependence and report the full nuisance envelope with shared systemic uncertainty, nominal +90 ±30 km/s, and delay limits. Do not interpret a rank among controls as a distance probability.
6. Freeze the N/S outcome before opening NW and W target spectra. Both western signs must be red and both widths and speeds compatible within two error scales, with independent spatial support for gas and dust associations. No distance claim if the identification is ambiguous, the spatial control ranks are ordinary, or a rival survives reasonable physical or reduction choices. If the full test fails, retain only independently supported narrower observations. Log inconclusive outcomes. Priority remains unresolved.

Proposed figure shows the flash over the old shell, gas profiles with all forecasts on common velocity axes, and the western check. The historical velocities and light echoes were known when this test was designed. Any independence here comes from new cross-predictions and distinct observations.

### Position lock before measuring MUSE

Figure 3 is printed without aperture coordinates. Traced polygons on its right panel at 180 dpi around (1092, 929) with 31.5 pixels per arcsec inferred from the tabulated radii. In the north-up WFC3 drizzles use west and north positive. Align the saturated source by symmetry, suppress the median radial profile and roll-dependent structure, mask spikes. Use the direction of the centroid of positive residuals relative to January–July 2012. Take September for N1/S1 and November–December for N2/S2/NW/W, following the original Figure 1. Retain Table 2 radii. Test aperture shifts even if the best gas line appears elsewhere.

| Patch | Measured radius, arcsec | Excess, 0.001 electrons/s/pixel | Rotations ≥ target / 71 |
|---|---:|---:|---:|
| N1 | 4.69 | 2.71 | 0 |
| S1 | 4.95 | 1.40 | 11 |
| N2 | 5.34 | 0.82 | 8 |
| S2 | 5.61 | 0.23 | 20 |
| NW | 3.98 | 1.10 | 0 |
| W | 3.32 | 1.97 | 0 |

These overlapping 5° rotations test position specificity on the same ring. All radial centroids agree within 0.22″ but S2 is weak and the south does not provide a strong independent spatial identification. The July 2011 image is overwhelmed by scattered starlight, as Sokoloski et al. report. It fails as a sensitive null. Flux signs alone cannot validate the assignments. Keep all six in the diagnostic test regardless. The light echoes were already identified by the original observers.

ESO metadata and header check. Two Jan 2022 wide-field observations taken eight days apart have different image quality. November 2021 narrow field does not span the full shell. Check its actual illuminated footprint on the southern and western side separately. Use barycentric air wavelengths and velocity positive away. Report the most prominent component of spatially averaged, continuum-subtracted Hβ first. Apply a line-spread matched filter of σ 1.15 Å, estimate noise from both flanks outside ±1,250 km/s, cross-check raw peak and 5007 Å. Use the same finder for calibrators. Count a component above threshold with a genuine local maximum. Keep light-travel forecasts fixed even if a neighboring peak fits better.
