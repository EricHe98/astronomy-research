# Searching for light near old microlensing events

## 18 December 2026 · Coverage before opening the images

The foreground object that magnifies a distant star can be too close to it on the sky to see separately during a microlensing event. After a decade or two, their relative motion may reveal two stars. Measuring the brightness of a securely identified foreground star can constrain its mass. A nearby point of light could also be an unrelated star or a companion of the background source.

We screened all 20 events in [Henderson et al., Table 6](https://arxiv.org/pdf/1403.3092#page=10), plus OGLE-2012-BLG-0563 as a separate potential comparison. A three-arcsecond MAST query at each published position returned individual Roman WFI images for three sample events. All three have Hubble precursor observations in [GO-17776](https://stdatu.stsci.edu/hlsp/thor). The extra comparison event has no matching Roman image. This is a coverage result only.

| Event | Roman images | Smallest edge margin | Hubble observations to check |
| --- | ---: | ---: | --- |
| MOA-2011-BLG-040 | 80 | 114.9 pixels | ACS, April 2025 |
| MOA-2011-BLG-274 | 74 | 147.2 pixels | ACS, April and May 2025 |
| OGLE-2012-BLG-0456 | 29 | 86.0 pixels | WFC3, June 2025 |

The 183 target and image combinations represent 177 distinct WFI detector files. The ASDF coordinate transforms place all three nominal positions well inside their detectors. None of the matched headers report truncated data, an antenna move or a non-OK engineering status. Actual source identity, local masks, saturation and crowding still need to be tested. Hubble records include combined products and their parents, so counts of archive rows would overstate the independent evidence.

### Primary question

Could Roman have seen a luminous star near the putative planetary-mass lens in MOA-2011-BLG-274? [Choi et al.](https://arxiv.org/abs/1111.4032) measured the event’s finite-source signal. [Freeman et al.](https://arxiv.org/abs/1412.1546) used terrestrial parallax to propose a nearby lens and tested how close a host could have been without affecting the light curve. Their distance estimate is uncertain. A wider stellar host could escape that test. An imaging limit would apply only to the angular separations and brightnesses where such a star can actually be recovered.

The tabulated 11.2 mas per year gives about 0.17 arcsecond over 15 years as a scale. It gives neither a position angle nor an exact present-day separation. Converting the geocentric rate at the event to a heliocentric rate depends on the unknown relative parallax. A host would also be displaced from the lens. Do not use a single-radius match as a physical identification.

The [Roman commissioning catalog](https://arxiv.org/abs/2612.19240) and the [Hubble precursor pipeline](https://arxiv.org/abs/2606.18330) already cover these survey fields. Re-measuring existing stars has little novelty by itself. Searches for the event identifier with Roman, HST, Keck, adaptive optics, host, parallax and lens flux located the original analyses and no confirmed Roman host measurement. Repeat the search before making any novelty claim.

### Reproduction

Use Python 3.12 with the repository's [locked dependencies](../../requirements.lock). Run the offline check first. The other commands refresh the live archive inventories and header cache. Run them from the repository root in a fresh checkout to preserve the dated snapshot.

```sh
python investigations/microlensing/check_coverage.py
python investigations/microlensing/coverage.py
python investigations/microlensing/verify_footprints.py
python investigations/microlensing/verify_footprints.py --external
python investigations/microlensing/check_coverage.py
```

[Event list and matching files](evidence/coverage.json) · [Header versions and projected positions](evidence/wfi_headers.json) · [Independent archive dates](evidence/external_epochs.json)

## 18 December 2026 · September 15 fails the six-frame requirement

All ten [discovery cutouts](evidence/discovery_frames.json) were retrieved. Nine passed a local mask using science values, errors and quality bits 0 and 1. Frame 6 had an unusable central pixel. The first image of each pair showed severe trailing. The [STScI notes](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/high-cadence-time-series-datasets) describe unguided settling. [Terry et al.](https://arxiv.org/html/2612.19240v1) excluded this execution from their source catalog.

To measure the blur, correlate high-pass filtered images with the other compact frames, using a threshold of 0.75 chosen after inspecting the images. The five first exposures scored 0.33–0.46. The four usable second exposures scored 0.89–0.94. Only those four were used for exploratory peak measurements. Field references came from [Gaia DR3](https://doi.org/10.1051/0004-6361/202243940) at the European Space Agency Gaia archive. We advanced their positions with the catalog proper motions to September 2026, neglecting parallax. The median leave-one-out residual after fitting a translation ranged from 21 to 56 milliarcseconds. This diagnostic selects matches before leave-one-out fitting and can understate absolute errors. [Fits and exclusions](evidence/discovery_registration.json)

The first sample cannot support a source identification. We froze a [follow-up test](GUIDED_TEST.md) for all five candidate positions before acquiring the 35 guided frames. A field star that repeats can still be unrelated to the lensing event. The October and Hubble images are still reserved.

## 18 December 2026 · Guided images and the astrometric reference

Commit `a0aeb90` fixed the five predictions and code. The [original test](evidence/guided_result.json) failed its sample requirement. All 35 Galactic bulge images had usable central pixels, but none gave five acceptable unsaturated Gaia ties. The public VISTA VIRAC2 catalog also supplied too few clean peaks in a trial. Failure of this calibration says nothing about the presence or absence of a companion.

The guided data have many saturated Gaia stars. We calculated centroids of the clipped pixel masks on 30–33 reference stars per exposure. This [exploratory reduction](evidence/mask_registration.json) ignored their fluxes and left the inner 16 pixels out of the reference sample. The median leave-one-out errors were 23–38 milliarcseconds. A and B recur in 35 of 35 images, C in 28, D in seven and E in four. Only A, B and C meet the positional and recurrence thresholds under this alternative calibration. This does not reverse the failed primary test.

The [MOA-II nine-year catalog](https://doi.org/10.3847/1538-3881/ace689) identifies the event as MOA-9y-2415. The source magnitude in its survey fit is 4.46 mag fainter than the catalog object. That fit assumes a point source and gives a different crossing time from the detailed finite-source analysis. Use the dedicated analyses for physical parameters. Among 45 matches to OGLE alerts on the same MOA chip, the scatter in each coordinate is about 0.29 arcsecond. Eleven matches share the subfield. Their median OGLE minus MOA offset is (+0.33, −0.13) arcsecond, with no OGLE alert match for this event. These are [survey comparisons](evidence/event_astrometry.json), not a precise calibration for a faint source next to a bright star. Searches for event-date images in ESO and CADC ObsCore within 1.8 arcseconds and four days of the peak returned no matches. The original MOA finder link was unavailable. No MicroFUN quick-look photometry was used.

Next, test the [candidate colors and brightnesses](SOURCE_TEST.md) in the April 2025 Hubble data. Leave the May and October checks reserved.

## 18 December 2026 · Independent April Hubble images

The [April ACS measurements](evidence/acs_measurements.json) put optical peaks within 0.02 arcsecond of all three recurrent Roman positions. Their fluxes differ. The proposed color test runs into saturation near the local red clump. For example, the median F814W peak count rate levels off near 280 electrons per second as aperture brightness continues to rise. The difference between two- and three-pixel magnitudes rises from about 0.27 mag to over 0.5 mag. Treat the clump estimate as diagnostic only. Do not identify a unique source based on it.

One extra bright F606W peak at (−0.390, −0.486) arcsecond relative to the published position has no close F814W match. Its three-pixel F606W aperture gives 18.90 AB before aperture correction. It has a very sharp edge, lacks normal wings and has only one input contribution at its center. A detector hit is plausible. Before opening the independent May 8 ACS F606W image, require a match within 0.10 arcsecond and 0.40 mag in the three-pixel aperture for a persistent source. Test A, B and C as controls using their April optical positions and the same criteria. Require at least ten Gaia matches, a median leave-one-out residual below 0.05 arcsecond, positive target weights and two passing controls. A failure of the unmatched peak would exclude a persistent bright star at that location under this test. It would not rule out a transient. Do not interpret the observation as microlensing.

## 18 December 2026 · Test of the extra peak

The [May test](evidence/optical_checks.json) passed the calibration requirements. A and B repeated. C matched in position but changed by 0.46 mag, beyond the 0.40 mag criterion. The sharp extra peak had no May counterpart within 0.48 arcsecond. At the predicted position the aperture was more than eight magnitudes fainter on the same scale. A detector event is plausible, but a single image cannot settle its cause. Do not classify it as a variable star or a transient.

To gauge how surprising the change in C is, match two-epoch ACS peaks within 0.10 arcsecond, with April F814W counterparts, positive weights and no neighbor inside three pixels. Compare to other stars with mean F606W magnitude within 0.5 mag, excluding the inner two arcseconds. Also test stars with sky within a factor of three of C's positive April sky. Report the fraction with absolute changes at least as large after removing the median change. Use two- and three-pixel apertures. A rank alone cannot establish variability. This is exploratory and does not change the control test.

## 18 December 2026 · Disposition

The [matched controls](evidence/control_scatter.json) give 32 of 1,085 and 31 of 1,036 for the two aperture sizes with the sky cut. The change is insufficient to classify C as variable. The 45 cross-survey pairs include duplicate OGLE alerts. Removing every multiply matched MOA event leaves 37 unique pairs on the detector and seven in the subfield. The [report](README.md) uses these more conservative counts.

The reference calibration and unique identification requirements failed. Do not use the October data to claim an upper limit around a conveniently chosen star. The most useful new input would be original difference-image astrometry or unsaturated field calibration. For the other two covered events, prioritize a direct tie to the original OGLE alert images. In parallel with that future opportunity, advance the ranked queue to Roman imaging of Kepler transit hosts. See [reproduction instructions](REPRODUCE.md).
