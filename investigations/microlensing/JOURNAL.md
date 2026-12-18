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
