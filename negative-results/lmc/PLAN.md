# Are both eclipsing signals coming from one unresolved position?

18 December 2026 · Metadata and OGLE catalog only. Neither Roman time series has been opened.

Some entries in the [OGLE eclipsing binary collection](https://arxiv.org/abs/2503.15596) show two eclipse periods. In the dense Large Magellanic Cloud a chance alignment of two unrelated systems can mimic a compact group of four stars. If the two signals appear at measurably different positions in the Roman images, the case for a compact quadruple weakens. A common position by itself cannot establish gravitational binding.

Start with objects labeled “double eclipsing variable” in the [public remarks](https://www.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/ecl/remarks.txt). Crossmatch with every F146 detector polygon in the [dataset M visit list](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/high-cadence-time-series-datasets), allowing a 5″ margin for extraction. Use the exact visit IDs because PID 1018 also contains observations outside this set. Save only counts, identifiers, projected phase coverage and input hashes. Large files stay in the ignored cache.

Recover both periods from the OGLE data before using Roman photometry. Check aliases, period evolution, earlier resolved imaging and any evidence for a common orbit. The catalog gives only the primary binary ephemeris. Require independent shape information and timing bounds before choosing a field. Use the 17 November images to characterize crowding and pointing systematics. Reserve the 29–30 November series. Define the target-specific time windows, comparison stars and rejection thresholds before opening reserved pixels. Require both signals to be distinguishable from dithers, variability of close neighbors and harmonic leakage. Never infer physical association from a non-detection of a split.

If the two-clock test lacks phase leverage, evaluate individual OGLE eclipses with multiple plausible optical counterparts. Next in the [ranked queue](https://github.com/EricHe98/astronomy-research/blob/codex/roman-microlensing/ALTERNATIVES.md) is the Orion ejecta search.
