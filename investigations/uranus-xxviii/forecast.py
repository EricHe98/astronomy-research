"""Prospective circular forecasts from 2025 F150W2 positions. Degrees and TDB days."""

import time
import numpy as np
from geometry import RAD, download, geometry, path
from scipy.optimize import brentq
from imaging import motion
from imaging import uv

REF = np.array([60708.06806214727, 60955.26506197444])
PHASE = np.array([57.37, 71.73])
TURN = np.arange(612, 619)
RATE = (360 * TURN + np.diff(PHASE)[0]) / np.diff(REF)[0]
DIST = np.array([brentq(lambda r: motion(r) - n, 55000, 57500) for n in RATE])
EXTRA = [
    (61321.0, 61321.22),
    (59981.21, 59981.26),
    (60191.91, 60192.03),
    (60346.22, 60346.28),
    (60347.03, 60347.09),
    (60347.68, 60347.74),
    (60708.31, 60708.43),
    (60954.08, 60954.23),
]


def fetch_planet():
    for j, (a, b) in enumerate(EXTRA, 2):
        f = path(j, 799)
        if not f.exists():
            page = download(799, a, b)
            assert (
                "(799)" in page[:3500] and "(-170)" in page and "LT CORRECTED" in page
            )
            f.write_text(page, encoding="utf8")
            time.sleep(0.7)
    f = path(2, 75052)
    if not f.exists():
        page = download(75052, *EXTRA[0])
        assert "(75052)" in page[:3500] and "(-170)" in page and "LT CORRECTED" in page
        f.write_text(page, encoding="utf8")


def forecast(k, t):
    a, b, S = geometry(k, t)
    theta = (PHASE[0] + RATE * (a[..., None] - REF[0])) % 360
    off = (uv(np.deg2rad(theta)) @ np.swapaxes(S, -1, -2)) * (
        RAD * DIST / b[..., None]
    )[..., None]
    return theta, off


def table():
    for k, (a, b) in enumerate(EXTRA, 2):
        t = (a + b) / 2
        p, q = forecast(k, np.asarray(t))
        print(
            k,
            "MJD",
            round(t, 5),
            "longitude",
            p.round(2),
            "offsets",
            q.round(3).tolist(),
            flush=True,
        )


if __name__ == "__main__":
    fetch_planet()
    print(RATE, DIST)
    table()
