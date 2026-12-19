# Cost of the edge margin

The [footprint decision](SELECTION.md) reserved a 5″ margin near detector boundaries. The limits in the archive are geometric. They cannot guarantee a reliable point-spread-function fit or enough comparison stars at the very edge. Count every lost target-exposure opportunity. These counts use star and time pairs, so several can refer to one image.

| Block | Inside footprint | Kept by margin | Windows entirely lost | Partially lost |
|---|---:|---:|---:|---:|
| 17 November | 51,375 | 49,468 | 11 | 3 |
| 29–30 November | 140,081 | 130,635 | 15 | 1 |

This matters particularly for known double pulsator 08275. Both frequencies are strong on the 387 retained long exposures. The other 261 positions are inside the polygon but within 5″ of an edge. This seventh double lacks the full interior window used to define the six controls. It cannot replace a failed control. Among short visits, 08229, 08611 and 08815 also have partially retained windows. Before inspecting the excluded edge fluxes, repeat the fits for **all four** using every inside exposure and the same source identification from the first interior exposure. We can do this because all four have complete detector coverage and the catalogue cache includes their surroundings on every scan. Keep the same flags, comparison procedure and cuts, and report changes in the number of accepted fluxes and both amplitudes. For completely lost windows there is no interior reference for a controlled comparison. Report those as missing. The margin comparison is a selection diagnostic, with no change in the denominator.
