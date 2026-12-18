# Large Magellanic Cloud research journal

## 18 December 2026 · Feasibility

After [the Kepler-132 investigation](https://github.com/EricHe98/roman-m13g/pull/4), tested [the double-eclipse idea](PLAN.md) against public metadata. Reproduce with the public checkout’s root requirements and the command below.

```sh
python investigations/lmc/coverage.py
```

The [compact output](coverage.json) identifies input tables and hashes. Of 15,570 MAST detector records for PID 1018, only 14,310 belong to the exact 795 listed visits. The 1,260 other records have been excluded. Match to the signed spherical edges of each detector, requiring at least 5″ margin. Longitudes and latitudes in the input catalog are J2000. The phase calculation is a planning approximation using the exposure start plus 33 seconds and a geocentric heliocentric correction. Check spacecraft geometry and time conventions before using actual eclipse timing.

Only OGLE-LMC-ECL-32348 of the 113 flagged double eclipsing variables has coverage at this margin. It appears on WFI10 in 216 early exposures, with none expected within 0.04 cycles of the catalog primary eclipse. The second series misses it entirely. These data do not allow the proposed two-epoch test. This says nothing about whether the object is a physical quadruple.

## Same day · Individual eclipses

The crossmatch found 1,399 catalog eclipsing systems and 754 with coverage at both epochs. Excluding the 113 flagged systems, select non-contact binaries with maximum-light I between 17 and 20.5 mag, inclusive, and a primary eclipse at least 0.35 mag deep. Require each epoch to have six or more exposures within 0.04 cycles of phase zero and ten or more at absolute phase 0.15–0.35. There are 27 candidates. These are timing opportunities, with no evidence yet of blending or new variability. Eccentricity could put a secondary eclipse in a nominal baseline window.

Next, retrieve the public OGLE time series, check literature and estimate ephemeris drift. Rank using predicted timing stability and independent evidence of close neighbors. Determine whether enough bright, unsaturated reference stars are available. No Roman image pixels have been used. The first study will use the 17 November epoch to define a signed position prediction, reserving 29–30 November for a separate test. If a blend is established, quantify its effect on the inferred eclipse depth before interpreting the binary’s physical properties. The next alternative is Orion.
