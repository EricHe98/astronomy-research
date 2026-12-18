# Inconclusive — which star dims in these Kepler systems?

**A planet can look small because another star is lending light to the picture.** The change in brightness tells us how much light disappeared from the whole picture. To turn that into a planet size we need to know which star lost the light.

[Wilson Ching Wai Fung](https://skydex.org/roman-1087-kepler-companions) reported six faint neighbours using Roman images. We looked for them in much older pictures taken from Hawaii. **Three have matching spots in the 2009 images. We could not reliably assign any transit to a different star.** Keep the published planet sizes and flag the three pairs for follow-up.

![The same six fields as seen twice by Roman, once by UKIRT, then with a model of the bright star subtracted. The first three show matching light.](fields.png)

**How to read the picture.** The first two columns show the new space telescope images. In the third column the atmosphere blurs the two stars together. The last column shows what is left after subtracting a model of the bright star. Look in the ring, away from the red and blue patches in the centre where subtraction struggles. The upper three rings contain a red spot. The lower three fail our test. A faint star can disappear in that blur.

## Why the matches are interesting

Kepler-827, Kepler-1906 and Kepler-1254 have light at nearly the same place in images taken 17 years apart with different telescopes. We found a peak after two different ways of removing the bright star. Those two calculations share a picture. The independent evidence comes from the two telescopes. No peak passed at any of 66 deliberately wrong directions around these six stars. There are only six fields, so that check has limited power.

Kepler-1254 illustrates the distinction between seeing a neighbour and knowing which star dims. Three signals come from the same patch of sky. The location of the light lost in the signal called **c** points away from the faint neighbour. For **b**, the missing light is so poorly located that both stars fit. For **d**, the answer depends on how the position is measured. One cannot transfer the answer for one planet to its siblings.

## A probable diagnostic for measuring star positions

One practical lesson held up in 141 other fields. A camera can saturate at the middle of a star. On two different nights the brightest usable pixel can sit on the same edge of that hole. The measurements agree with each other while missing the star.

![Two views of a masked star beside a plot of the measured position errors](mask_check.png)

A simple check looks at all nine pixels in the square around a peak. With a clear square, typical errors were about one fourteenth of a pixel. With a masked pixel, they were about one and a half pixels. Discarding affected peaks removed all 41 large errors in this sample, at a cost of nine good matches. Brightness and saturation are tangled together, so this is a warning for this measurement method. It doesn't say how accurate Roman is overall.

## What an expert would challenge, in order

1. **Can the measurement reliably choose a star?** It failed that test. Some stars with very repeatable positions were substantially misplaced relative to Gaia. The checks on known eclipses also involved wider pairs and sometimes disagreed about which object was eclipsing.
2. **Could the second spot be glare or a coincidence?** Matching ground-based light helps. Looking only at distance from the bright star was misleading in 25 of 120 comparisons with other crowded systems. The direction matters. A chance alignment can persist for years.
3. **Can we infer a planet size from infrared brightness?** Kepler saw a different mix of colours. We lack the separate brightnesses of these stars in Kepler light. The large size multipliers in the original analysis describe what could happen under a particular model.

**What would settle it.** Observe a predicted transit while separating the two stars. Measure each star before, during and after the dip in the same optical band. Kepler-1254 is an especially useful target because three signals can be tested separately. A second sharp image at another date could also constrain relative motion, a different question from which star dims.

[Specialist report and all tests](README.md) · [Reproduce the analysis](REPRODUCE.md)
