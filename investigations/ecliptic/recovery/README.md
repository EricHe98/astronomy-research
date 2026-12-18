# Inconclusive — No second view of the eight moving candidates in the archive search

**Maintainer’s brief · Inconclusive · 18 December 2026 · Research record**

Two different paths can look the same for a single night. To tell which way a faint object went, we needed a second picture taken once the paths had separated. We found no such picture in the Roman, Webb or Hubble archive records we checked. The closest other image still missed the deliberately widened search area by at least 3.58°, about seven full Moon widths.

The strongest reason to trust the coverage check is that it found the original sequence and put all eight catalogue positions on the expected detectors. The main limitation is the scope of the search. It covers a date range and sampled paths, and two candidates failed the original orbit tests. An expert should keep the orbits open. A new deep visit or a linked observation in another archive could still settle the question. A second team's measurement of the original night cannot do that.

![Time and angular distance from the original field for Roman and Webb footprints compared with the widened daily search area. There is a gap on every date.](coverage.png)

*The shading encloses the search directions, including previously rejected examples. Its width includes an allowance for observer location and propagation. It is neither a probability interval nor a forecast of the full night sky. A multi-day archive row covers its entire reported interval in the diagram, including gaps.*

## Prior work and comparison

[Jiménez Alba's catalogue](https://skydex.org/roman-1083-13-ultrafaint-tnos) gives the first two distance columns in the [selection table](SELECTION.md). [Mathur’s unreviewed stack](https://doi.org/10.5281/zenodo.25105944) overlaps five of the eight primary cases on the same 13.8-hour night. Two of the eight have no accepted solution on our [original sampled orbit grid](../README.md). We retain those failures. A zero in the last column is a geometry result and says nothing about the existence of a body.

| Candidate | Earlier inner / outer (au) | Accepted grid points | Closest accepted range from Roman (au) | Lower clearance to another Roman / Webb image (°) | Second images overlapping |
|---|---:|---:|---:|---:|---:|
| NMSR01 | 8.2 / 42.7 | 36,758 | 29.525 | 5.92 / 3.77 | 0 |
| NMSR02 | 8.4 / 43.6 | 41,927 | 15.250 | 5.82 / 3.70 | 0 |
| NMSR03 | 8.2 / 39.3 | 0 | Unknown | 5.94 / 3.74 for examples only | 0 |
| NMSR04 | 8.9 / 30.1 | 26,480 | 19.850 | 5.86 / 3.65 | 0 |
| NMSR05 | 7.8 / 46.1 | 0 | Unknown | 5.77 / 3.58 for examples only | 0 |
| NMSR06 | 8.1 / 44.1 | 42,632 | 12.625 | 6.02 / 3.84 | 0 |
| NMSR07 | 8.7 / 35.2 | 44,340 | 12.475 | 6.09 / 3.92 | 0 |
| NMSR08 | 7.7 / 45.3 | 43,034 | 9.625 | 5.81 / 3.62 | 0 |

Clearances are conservatively truncated to hundredths. Compare heliocentric catalogue distances with care. The new range column is observer-centred and is a grid endpoint, not a lower confidence bound.

![Initial Roman detector mosaic and the eight catalogue positions. Orange marks both original fit failures.](field.png)

### Same-night catalogue check

The [complete comparison](overlap.csv) includes all 13 Jiménez Alba entries to distinguish the eight primary candidates from the rest. Compare each with the 23 Mathur tracks, including the flagged one. Linearly interpolate right ascension and declination between bracketing group times, require at least two epochs in common and use the nearest median angular separation below 1″. No extrapolation. The five primary matches have median separations of 0.028–0.095″. For the other three the nearest median separation is over 135″. That is absence from a particular list, not evidence against their existence. Across all 13 there are seven unflagged matches, one positional match to a disputed entry (NMSR13) and five unmatched cases.

| Primary match | Jiménez Alba F146 (AB) | Mathur F146 (AB) | Difference (mag) |
|---|---:|---:|---:|
| NMSR01 / R1083S-17 | 28.31 | 27.22 | 1.09 |
| NMSR02 / R1083S-23 | 27.81 | 27.04 | 0.77 |
| NMSR05 / R1083S-10 | 28.11 | 27.25 | 0.86 |
| NMSR06 / R1083S-01 | 27.92 | 26.84 | 1.08 |
| NMSR07 / R1083S-14 | 27.96 | 27.12 | 0.84 |

[Mathur's report and code](https://doi.org/10.5281/zenodo.25105944) already describe this discrepancy. The flux ratio implied by the two scales is 10^(0.4 Δm), roughly 2.0–2.7. Mathur calibrated against injections and checked 18 brighter catalogue objects, reporting a difference of −0.07 ± 0.13 mag for those. The faint-end check rests on injections. We do not adjudicate the absolute magnitude here. Use the spread when forecasting required depth. NMSR05 is particularly instructive. Its location recurs in the same photons while our fit to the first catalogue still fails.

## Physical parameters

| Quantity | Reported range or adopted value | Interpretation |
|---|---|---|
| F146 magnitude | 27.81–28.31 in the first catalogue | Photometric scales differ between catalogues, so no depth or size inference here |
| Apparent motion | 0.796–1.046″/h | About 11–14″ over 13.8 h at fixed speed, unsuitable for extrapolation over months |
| Reference distance | 30 au or about 4.5 billion km | Neptune’s approximate distance from the Sun. A distance alone is insufficient for dynamical classification |
| Accepted sampled distance from Roman | Minimum 9.625 au across the six fitted cases | Assumes reported positions and errors and a bound solar orbit. Actual distances, sizes and masses remain unknown |

## Methods and error budget

1. **Archive scope.** Query [MAST](https://roman-docs.stsci.edu/data-handbook/accessing-wfi-data/the-roman-archive-in-mast) between right ascensions 290° and 316° and declinations −28° and −12°. Check starts from 1 August through 18 December 2026 at 19:00 UTC. We inspected metadata only, including publicly visible footprints whose images remain restricted. An initial equality-list query returned zero even for a known field and was rejected. The range query recovered exactly 120 × 18 original WFI files and all eight nominal positions on the expected detectors in the first F146 exposure. The closest such position to an edge was 8.06″.
2. **Accounting.** The 3,888 WFI records include 2,160 from the original programme and 1,728 F106 detector files on 9 October from programme 1086. Among 101 Webb image rows, 66 were public, of which two did not meet the one-day independence requirement, and 35 had restricted images. No Hubble rows were returned. We tested all 1,829 non-original records for geometry including the ineligible ones. A row can span several visits or be a derivative product. The count is not a number of independent exposures.
3. **Orbit coverage.** Refit all eight using the [original fit](../orbit_test.py), checking the saved χ² values. Retain 235,171 bound grid points meeting both original fit criteria, plus the eight previously recorded examples per target, including failed fits. Some examples duplicate accepted states. The number of grid points has no probability interpretation. Heliocentric states are evaluated about the original emission epoch. For every UTC day use the position plus velocity times elapsed time, then subtract the heliocentric Earth position at noon. Bound departures from this straight-line estimate instead of assuming a nominal track.
4. **Allowances.** For each state enlarge the angular extent by arcsin(δ / distance), with δ = 0.08 au + ½ GM☉ (|Δt| + 2 days)² / (6 au)² in consistent units. Every example remains beyond 6 au over the interval even allowing the local escape speed at 6 au. The quadratic term bounds solar acceleration. The deliberately large fixed allowance covers up to 0.03 au for an Earth-adjacent or L2 observatory, about 0.01 au for half a day of Earth motion, up to 0.02 au for epoch rounding and differential light time, and 0.02 au spare. These are screening assumptions, unsuitable for source matching. The largest daily extent is 6.032° after upward rounding, comfortably inside the query rectangle even with another degree of padding.
5. **Intersection test.** Bound each image by its most distant footprint vertex relative to its own centre, including all polygon parts. All returned footprints fit within a degree. Subtract that radius from the centre-to-centre separation. Compare the result with the largest daily extent during the whole archive interval for that row. A positive difference rules out overlap under the tested model. The tightest case was a public Webb MIRI observation for the rejected NMSR05 examples. No comparison reached the stage of measuring depth, searching for light or counting nondetections.

**Strongest objection.** There could be a different orbit outside the sampled grid, an exposure absent from MAST, a poorly described footprint, or a relevant observation beginning outside the date range. A missed second arc is particularly plausible if the original positions are biased. The result is only a search of the returned metadata under the described bounds. Reopen with a new visit, a linked astrometric record, another deep archive or improved astrometry. An actual linked orbit and a controlled search-efficiency study could inform an *Astronomical Journal* survey analysis. This footprint record alone does not warrant a discovery report.

## Reproduction

From the repository root, use the [locked environment](../../../requirements.lock) and Python 3.12 with assertions enabled.

```sh
python investigations/ecliptic/recovery/verify.py
python investigations/ecliptic/recovery/plot.py
python investigations/ecliptic/recovery/footprints.py --fetch --check
python investigations/ecliptic/recovery/field.py
python investigations/ecliptic/recovery/overlap.py --fetch --check
```

The first command needs only the standard library and checks all [daily bounds](daily_caps.csv) against the [per-row footprint limits](archive_edges.csv) and the [saved results](coverage.json). The plot uses these same compact files. The third command checks archive metadata, the pinned catalogue and all orbit fits. It uses the ignored cache under `data/cache/ecliptic/`. The fourth command renders the original footprint diagram from that cache. The final command compares the two published sets of measurements and verifies hashes before matching. Live catalogues can change. Preserve the current snapshot when comparing a new query. The [original calculation](../REPRODUCE.md) describes the Roman ephemeris and positions. [Archive credits](../../../CREDITS.md).
