# Referee challenge before writing the report

**19 December 2026 · Before publication and before the two direct-photometry comparisons have finished.** Archive sample sizes and the optical checks are known. Keep this assessment and append the direct outcomes.

## 1. Is this a real observing yield or a property of the event list?

A researcher with four telescope hours cannot use the rest of the night to decide whether the star faded. The published dip finder can, and the authors revised their filters after low recovery of known OGLE systems. [Amendment A5](https://github.com/macrogrants/skydex/blob/3fcfac3ff962f14dd1d8af9ab2b4ad5aa80e1b9c/findings/code/roman-lmc-short-period-variable-candidates/CUTS.md) describes the original 6/949 recovery, the baseline and coincidence cuts and their replacements. The [classification code](https://github.com/macrogrants/skydex/blob/3fcfac3ff962f14dd1d8af9ab2b4ad5aa80e1b9c/findings/code/roman-lmc-short-period-variable-candidates/10_classify.py) explicitly withholds short-visit-only events because of pointing drift. The stronger statement about real short observations therefore needs a separate test.

The physical question survives in a narrower form. Which version of a timetable better places short windows on events from a fixed, already public list? The event times came from a search without an OGLE phase input. Predictions were committed before comparison. The original primary test is against quarter phases. The historical alternative is a later addition. Both old and new use the same positions and events. Measure direct flux on both sets of watches, with the same acceptance rules. Separate dates and give the full failure table. If the combined rule fails, make the failure explicit even if the original counts look strong.

## 2. Did the new table just rename the deeper eclipse?

This explains three apparent losses. Counting both possible eclipses matters. With only the designated primary the old versus updated counts are 19/79 and 40/80. Giving both schedules another chance half an orbit later gives 35/162 and 58/144. Those fractions are lower because many extra windows are empty. Removing 47 systems whose periods differ by more than 1% gives 33/152 and 54/136 on the two-centre test. The gain is not driven by those aliases. A changed period can reflect an improved estimate or a change of convention. Two catalogues alone cannot diagnose orbital evolution.

The two largest misses on the updated half-cycle grid both correspond to displaced secondary eclipses in the optical data. That inspection followed the timing comparison. The second eclipse need not happen at half phase. Do not replace any original outcomes or promote this diagnostic to a blinded forecast. Of 60 paired events, 11 have unstable or missing optical fits. The fitted phase of 13272 alone does not explain its entire residual. Do not equate the box centre with the instant of minimum light.

## 3. Could the right time have been assigned to the wrong star?

A displaced field controls random crowding, but a real variable can contaminate the closest star. Changing the radius to 0.3″ loses three primary matches. Excluding competing sources loses two. Assess the unnamed rows in the image planes, retain both masks, and separate spatial agreement from a second night of photons. For the population question describe a positional catalogue event within the watch. Avoid claiming that every binary has been spatially verified.

## 4. What does a small control probability mean?

Independent random phases almost never recreate the observed scheduling advantage. The finite test only resolves ranks down to 1/10,000. A coherent rotation of the field is harder to beat. A detector bootstrap does not measure a shared night, an incorrect absolute time convention or a wrong choice of event pipeline. The empty quarter cell cannot be assigned zero uncertainty. Treat the experiment as a benchmark in this one field, qualify the intervals as conditional, and expose the night, source, period and method dependence in the headline and body. The primary schedules are not randomized telescope pointings.
