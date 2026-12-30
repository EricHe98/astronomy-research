"""Online reduction. Save only cross products, no flux pixels."""

import sys
from spectra import ccf, V, prepare, common
from reduce import compress, BANDS
from tracks import peak
from calibrate import pack
import numpy as np

VARIANTS = {
    "base": (4800, 10, True),
    "cold": (4200, 10, True),
    "warm": (5500, 10, True),
    "hot": (6200, 10, True),
    "sharp": (4800, 0, True),
    "broad": (4800, 16, True),
    "spin": (4800, 34, True),
    "fixed": (4800, 10, False),
}


def build(instrument):
    m, x, y, w = prepare("4", instrument)
    ir = instrument == "APOGEE"
    d = {"visits": m}
    bands = []
    for lo, hi in BANDS[instrument]:
        grid, values, exposures, pixels = common(x, y, w, lo, hi)
        h = [ccf(grid, z, pixels, 6200, 3.5, 34, 5.7 if ir else 1.35) for z in values]
        a = np.array([cross / np.sqrt(norm) for cross, norm in h])
        a[exposures == 0] = 0
        va = peak(V, np.average(a, axis=0, weights=exposures))
        print(lo, hi, len(grid), np.round(va, 2), flush=True)
        bands.append((grid, values, exposures, pixels, va, a))
    d["length"] = np.array([len(b[0]) for b in bands])
    d["primary"] = np.array([b[-1] for b in bands], dtype="f4")
    for label, (t, v, allow) in VARIANTS.items():
        p = [
            compress(grid, y, e, s, t, v, ir, model=allow, va=va)
            for grid, y, e, s, va, a in bands
        ]
        pack(d, label, m, p, None)
        del d[label + "m"]
    np.savez_compressed(instrument.lower() + ".npz", **d)


if __name__ == "__main__":
    for arg in sys.argv[1:]:
        assert arg in BANDS
        build(arg)
