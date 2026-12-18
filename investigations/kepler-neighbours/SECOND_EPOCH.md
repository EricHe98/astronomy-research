# A second telescope and epoch · 18 December 2026

**Can old ground-based pictures show the same faint stars next to these planet hosts?** If so we could give a specific alternative source a position close to the transit epoch, even where a nearly unchanged Roman camera orientation leaves open a diffraction feature. This is a follow-up within the [same investigation](SELECTION.md). Science **4/5**, story **5/5**. The picture is an old J-band image beside the new infrared image and the two predictions for the centre of the missing light. We have inspected Roman data. At this point we have queried [ExoFOP](https://exofop.ipac.caltech.edu/tess/Introduction_to_ExoFOP_php_functions.php) file lists but have not opened UKIRT cutouts or source lists.

| Field | Roman east, north from Gaia-predicted primary (arcsec) | Predicted 2010 east, north for a stationary background source (arcsec) | UKIRT |
|---|---|---|---|
| Kepler-827 | +1.17, +0.26 | +1.11, +0.24 | pending |
| Kepler-1906 | −1.70, +0.05 | −1.71, −0.01 | pending |
| Kepler-1752 | −2.20, +0.24 | −2.30, +0.02 | pending |
| Kepler-1134 | +2.08, +0.88 | +1.67, +0.22 | pending |
| Kepler-1254 | +0.33, −2.24 | +0.32, −2.27 | pending |
| Kepler-620 | −0.07, −2.40 | −0.06, −2.61 | pending |

The Roman column is also the co-moving prediction. The blind search found two more repeats at (+1.73, −0.74) and (−2.38, +0.97) near Kepler-827 and 1906. Include them as exploratory probes only. No reported counterpart was selected by direction. The new test does not relax the original controls.

[The Kepler team](https://keplergo.github.io/KeplerScienceWebsite/community-products.html) cites typical UKIRT seeing of 0.8–0.9″ and J ≈ 19.6 Vega depth. A 1.2–2.4″ pair spans 1.3–3 seeing widths. A 3–4.5 mag contrast means 1.6–6% of the primary flux if contrast is similar in J. At two widths a Moffat profile with exponent 3 has about 0.7% of the central peak. At 1.4 widths this rises to about 3.6%. Seeing and asymmetry can swamp a faint source. A red companion can be much fainter in J. Attempt resolved positive detections only. A 6.75 mag contrast corresponds to just 0.2%, so no motion conclusion from a non-detection at Kepler-1134. The earlier NASA positional modelling used UKIRT lists but shows only target labels in Figure 1 for all eight. Table 1 includes UKIRT 44117920049469 at Kepler-1906. Check its actual position. Do not treat old images as newly acquired or independent of the lists made from them.

Use all available J cutouts for the 108 primary fields. Work relative to the bright star, estimate its smooth wings and fit compact residuals over all angles following the general crowded-field strategy of [Stetson 1987](https://doi.org/10.1086/131977). Require a local peak at least five robust scatters above the ring background, 0.5–1.5″ fitted width and agreement within 0.30″ of either predicted position. Require a uniquely matched source, inspect the raw image, check an alternative wing treatment and report catalogue matches separately. Keep ambiguous and failed cases. Compare with Gaia-resolved pairs at the UKIRT epoch and with rotated predictions in the same images. For corroboration require at least 15 Gaia systems, 95th-percentile residual <0.30″ and under 5% false matches at wrong angles. Report host-level uncertainty. Rotation cannot rule out systematic errors common to the whole image. Do not infer gravitational binding or a planet radius from a match. The wider-seeing blue and visual survey frames have no established sensitivity to these red, close sources and are outside this test.
