# T Pyxidis · The brightest hydrogen points the wrong way for a northern light echo

**Established at the measured position.** A white dwarf erupted in 2011. Hubble saw the flash again months later as light reflected off dust. In the clearest northern patch, N1, the brightest hydrogen is coming toward us at about 156 km/s. Two oxygen lines show another layer moving away at about 410 km/s. A gas speed picked from this patch can give opposite answers about where the dust sits.

**Probable mismatch, conditional on the published delay.** At Gaia’s distance the 125-day detour puts the N1 reflector behind the star. Outward motion there should carry it away from us. The bright hydrogen would instead give a delay of about 46–57 days across the Gaia calibration choices, even taking the star's radial speed as zero. The nova's glare could easily have hidden that earlier echo. Fainter gas on the far side could carry the dust.

**Inconclusive distance test.** The original gas test failed its velocity calibration and a western prediction. We cannot identify the dust with either gas layer. The useful constraint is on the shape of the reflector. Taking all six published delays and the reconstructed centres literally, even the best flat ring through the nova misses a patch by **about 15°** at either Gaia distance. Letting the reflecting spots wander anywhere inside the broad extraction regions can erase the lower bound over the full distance range tested. Priority remains unresolved.

![Two Hubble views locate the six patches. The northern hydrogen and oxygen peaks have opposite signs. Gas velocities miss the nearby echo forecasts. The minimum angular spread falls toward the old ring distance.](echo.png)

*Hubble residuals use a common stretch. Cyan outlines reconstruct the published apertures. Some have weak contrast, especially S2. Panel B shows the two January 2022 nights after continuum subtraction and spectral smoothing. Gold varies systemic velocity alone. In C the markers use +90 km/s and the bars vary all four assumptions together. The 60 km/s data bars are working uncertainty scales. D is a retrospective geometric calculation independent of the gas and ejecta age. Its dashed curve is a lower bound for a specified set of errors, not a confidence interval.*

## What changes

A distance inferred by assuming the dust shares the gas ring's midplane sets the luminosity and hence affects estimates of the rate at which the white dwarf gains matter. At equal received flux, 4.80 kpc implies **3.4 times** the luminosity at 2.60 kpc. A distance model needs to allow for depth and for which layer a flash actually illuminates. The most informative missing measurement is a velocity tied to the **reflected** light.

| Prior work | What the comparison adds |
|---|---|
| [Sokoloski et al. 2013](https://doi.org/10.1088/2041-8205/770/2/L33), Fig. 3 and Table 2. Dust echoes gave 4.8 ± 0.5 kpc with the north and south near the sky plane through the binary. The authors also describe a shell and incomplete early coverage. | Fit every orientation of a plane through the binary. The minimum angular half-width is 3.7° at 4.8 kpc versus 15.2° at 2.60 kpc. This tests an idealized thin layer. A thick ring or part of a shell remains possible. |
| [Shara et al. 2015](https://arxiv.org/abs/1503.08840) detected diffuse hydrogen north and south in September, then west in November. | Separate Hubble images reproduce that sequence. Recombination timing cannot uniquely select the velocity of the dust. |
| [Izzo et al. 2024](https://doi.org/10.1051/0004-6361/202348875) found 3.55 ± 0.77 kpc from new polar ejecta and an older ring expanding at about 472 km/s. [Santamaría et al. 2024](https://doi.org/10.1093/mnras/stae1139) mapped an Hβ waist and bipolar oxygen lobes. | Compare those same public VLT observations at the six echo positions with predictions made from the delays. Both the bipolar structure and Gaia tension were known. [A November research proposal](https://sciscape.io/p/9a46989230adb72ed28d52fd953c387bf34305fde7b6d92c3e015bb1d097351b) also identified the Doppler test and the narrow field's coverage problem. |
| [Gaia DR4](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_main_source_catalogue/ssec_dm_gaia_source.html), source 5628258258606112768. Parallax 0.3270 ± 0.0211 mas, tentative bias −0.0574 mas, RUWE 1.07, G = 15.72, zero multi-peak fraction. | Subtracting the bias gives 0.3844 mas or 2.60 kpc (8,480 light-years). Raw inversion gives 3.06 kpc (9,970 light-years). They bracket a calibration choice on the same data. Neither is a posterior distance. |

## Measurements and methods

The table reports barycentric velocities in km/s, positive away. The oxygen columns give the leading 5007 Å peak on each night. A near tie reverses the sign at S1. Depth and the last column adopt 2.60 kpc, a radial expansion age of 145 years at the flash and the published lag. The last column is relative to the star, so add its systemic velocity before comparing to the data.

| Patch | Radius (″) | Delay (days) | Depth behind star (au) | Hβ Jan 1 / 9 | Oxygen Jan 1 / 9 | Echo prediction (km/s) |
|---|---:|---:|---:|---:|---:|---:|
| N1 | 4.52 | 125 ± 8 | 7,630 | −152 / −160 | +414 / +415 | +249 |
| S1 | 4.99 | 136 ± 5 | 8,200 | −58 / −67 | +395 / −128 | +268 |
| N2 | 5.50 | 156 ± 5 | 9,720 | −42 / −57 | +251 / +264 | +318 |
| S2 | 5.82 | 162 ± 3 | 9,940 | +24 / +28 | +267 / +333 | +325 |
| NW | 3.99 | 159 +10/−1 | 11,810 | +249 / +245 | +292 / +276 | +386 |
| W | 3.32 | 164 +20/−5 | 12,880 | +287 / +284 | +289 / +293 | +421 |

**Where the light went.** Let the projected distance be ρ = angle in arcseconds × distance in parsecs, in au. A delay of t days adds a path length L = ct. Then depth away from us is z = (L² − ρ²)/(2L), from L = √(ρ² + z²) + z. We neglect finite observer distance at a shell radius of order 0.1 pc. A point in front requires ρ ≥ L. Even using the shortest local delay and the farthest corner of the traced N1 region plus 0.2″, that requires at least 3.58 kpc. This sign test requires no expansion age. Connecting the sign to a velocity does require outward radial motion.

**How we looked for the gas.** We used all ten Hubble F547M visits, subtracted the changing scattered-light pattern and compared the echo epochs with four late visits. We used the direction of the positive residual centroid inside each mask and retained the published radii. Only N1, NW and W beat all 71 overlapping rotations. We measured Hβ and oxygen through 0.6″ radius apertures expanded to the VLT epoch, using both wide-field MUSE observations. Only W clears 70% coverage in the earlier narrow field. We found peaks without the predicted speeds, using a local linear continuum and a Gaussian filter with 1.15 Å standard deviation. The velocity scale is the greater of 60 km/s and the largest departure under night changes and shifts to 0.4″. Repeated nights share the instrument and seeing blends neighboring apertures.

**Why the distance test failed.** For each sector we averaged the squared velocity residuals in units of that scale. The north-plus-south scores were 108.65, 64.40 and 15.11 at 2.60, 3.55 and 4.80 kpc for +90 km/s systemic. Smaller is better. Simply predicting systemic throughout gave 14.88. The eastern and western calibration velocities had the correct signs but their midpoint missed the required window. The W forecast at 4.80 kpc missed by 123 km/s. Using zero systemic nearly rescues that distance, but supplies no physical link. The [journal](JOURNAL.md) reports all controls and the unsuccessful spatial checks.

**How thick would a centred ring need to be?** For each trial distance we minimized the largest angle between any echo direction from the star and a plane passing through it. This is the arcsine of the minimum, over unit normals n, of the largest absolute dot product with n. We solve it both by a convex hull and by testing triples of constraints. No common radius, gas speed or orientation is imposed. At 2.60 kpc, minimizing physical thickness separately requires about 4,150 au on either side of a symmetric layer. An equally valid geometrical rival is a thin sheet displaced from the star. A half-width of about 800 au suffices if its midplane misses the binary by 8,380 au. These are descriptions of six illuminated positions, not measurements of the thickness of the entire remnant.

## What could overturn this

1. **The delay may describe a mixture.** The published ranges surround local light-curve matches. A different lag or a different part of a wide patch could change the answer. At fixed centres, fitting a plane exactly needs at least one delay 74 days beyond its published range at 2.60 kpc, or 60 days at 3.06 kpc. Using just the three strongest recoveries reduces these requirements to 12 and 8 days. A pixel-level reconstruction of the original echo light curves is the critical test.
2. **The angles and distance share systematic errors.** Over 2.18–3.515 kpc, allowing the published delay ranges and independent 0.2″ or 0.4″ shifts gives conservative angular lower bounds of 9.4° or 7.2°. Dropping S2 leaves 8.6° at 0.2″. Letting positions range over entire masks plus 0.2″ instead leaves no guaranteed positive bound over that distance interval. A distance near 4.8 kpc could accommodate a nearly flat ring.
3. **One aperture sees several layers.** The entire N1 polygon still gives Hβ at −139/−141 km/s and oxygen 4959 Å at +406/+415. Some subregions have red hydrogen. The red component in oxygen is a plausible alternative, with no direct evidence here that it scatters the light. Nonradial gas motion, an unrelated sheet or a lag revision could break the association.

[Offline verification and archive instructions](REPRODUCE.md) · [Design, calibration and prior-work audit](JOURNAL.md)

## External Handoff

- J. L. Sokoloski and the original Hubble echo team could test the competing delays with their aperture masks and photometric uncertainties.
- Luca Izzo and the MUSE team could compare the two velocity layers at N1 with a spatially resolved model of the gas.
- E. Santamaría and collaborators could test whether the receding lobe intersects the inferred echo surface.
- At the next eruption, early high-dynamic-range imaging could catch a short-delay northern reflection during the glare.
- Spectropolarimetry of that reflection could separate scattered nova light from local emission and test which expanding layer carried the dust.
