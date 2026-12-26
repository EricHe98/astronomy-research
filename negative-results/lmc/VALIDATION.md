# A 0.62″ change in the reported position of OGLE-LMC-ECL-31706

18 December 2026 · After the first epoch, before any second-epoch pixels and before examining PID 1006 images.

## Why test this pair?

The [2016 catalog](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/AcA/66/421) and the [updated OGLE collection](https://www.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/ecl/) identify the same named binary with very similar periods but different OGLE-IV and OGLE-III identifiers. The older location is 0.16″ west and 0.60″ south of the current one. The secondary eclipse depth changed from 0.074 to 0.422 mag. Mean and maximum light conventions also differ. Neither a change in the physical system nor an error in the catalog follows from these differences alone.

The updated optical catalog reports V − I = −0.590. OGLE-IV light curves give roughly +0.1 mag for the color of the light removed at either eclipse in a preliminary window test. This discrepancy motivates a check for unequal dilution or reference flux between bands. A nearby eclipsing binary, OGLE-LMC-ECL-12694, is only 9″ away. Both are entering primary eclipse at the end of the first visit. The second series predicts separate events. This is a useful test for confusion between neighbors.

## What is still hidden?

The 26 early WFI15 stamps are exploratory. The first two fitted peaks, tied to the image WCS, are separated by about 0.62″. The newer position loses about 20% of its aperture light during the observed partial ingress. The older one changes by less than 2%. A blind search of a larger patch initially found a strong residual near a saturated neighbor. We retained both candidates with equal search areas and applied a small smoothing kernel before subtraction. There is no claim based on the early data alone.

## Frozen test on WFI14

- Use the 0-based visit indices in [validation.py](validation.py), selected by catalog phase alone from the 795-row STScI file. They include both minima, two baseline regions, intermediate points and the predicted eclipse of 12694. Do not replace missing images with favorable measurements. Keep the extra 69 pointings outside the test.
- Use the positions from [the first series](field_early.json), including the neighboring binary. Retain the early comparison stars within 8.5″ of the midpoint of the binaries. Use an aperture radius of 2.1 pixels with checks at 1.5 and 2.7. Apply the same mask, local sky, registration and flux normalization as in the early analysis.
- For 31706 use phase distance below 0.022 from zero and from 0.5 for the primary and secondary, respectively. The baseline has absolute phase between 0.17 and 0.33. Require at least eight valid exposures per eclipse and twelve baseline points at 2.1 pixels, at least 15 usable comparison stars and a physical match to the new position within 0.12″ on each difference image, at least 0.35″ away from the older peak.
- Require a fractional loss at the newer peak above 0.15 and above five times the comparison-star robust scatter at both minima. Require a loss of less than 0.06 in absolute value at the other peak. Check that the newer peak exceeds every reference loss and that all aperture sizes preserve the ordering. Require the primary to be deeper than the secondary. Test whether the adjacent 12694 dims at its own period while the two 31706 peaks stay near baseline.
- Before claiming an assignment, test aperture contamination, image subtraction residuals, reference-star variability, registration scatter and timing aliases. If a gate fails, preserve it and describe any revised measurement separately. Images at several wavelengths from the earlier PID 1006 may independently check the relative positions and brightness of neighboring peaks. The filters are not equivalent to OGLE V and I. No near-infrared flux will be converted directly into an optical correction.

The 2016 and 2024 labels themselves are public. The potentially new part is a resolved identification at **both** eclipse phases and an estimate of the effect of competing light on the measured depths. Any band-specific photometry claim requires its own checks.
