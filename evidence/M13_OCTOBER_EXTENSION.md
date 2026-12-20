# Full-cadence October audit of M13G

18 December 2026. The original October pilot and November results are known. This is a retrospective sensitivity check requested after those measurements. The following choices precede the full October extraction.

1. Request all 726 October F146 records flagged for G. Record the 722 WFI02 rows and the four WFI03 rows separately. The original pilot selected every eighth entry in time order across both detectors. All 91 selected rows were WFI02 and 90 reached the published light curve.
2. Retain the original registration, masks, PSF, nuisance model, ephemeris and uncertainty code. Run the WFI02 sequence without a stride in an isolated working directory. Report failures by cause, including any exposure retained in the ledger but missing a usable time-series measurement. Do not change cuts in response to the result.
3. Check the four WFI03 stamps and phase coverage. Do not combine their detector coordinates or photometric offsets with WFI02. Evaluate the WFI02 complement of the 90 fitted pilot rows separately to test dependence on the selected subset.
4. Compare amplitude and wrapped phase at fixed period against the pilot and November. Check the new full-sample phase difference using independent epoch errors in quadrature. A discrepancy greater than three such errors from November calls for investigation. The full fit contains the pilot, so the two are correlated. Neither provides a new observing date. Preserve the original frozen decision, inputs and verification unchanged.
