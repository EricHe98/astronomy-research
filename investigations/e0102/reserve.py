"""Frozen 2025 forecasts and the interval tests, with no choice of sign by sector."""

import numpy as np

from calibrate import get
from flow import (
    SITES,
    T1,
    T2,
    compare,
    examine,
    fit,
    forecasts,
    jk,
    loss,
    quality,
    ratecontrast,
    table,
)
from track import cut, pick


def earlier(p, a, b):
    old = table(p, a, b, T1)
    ok = quality(old)
    return old, ok, forecasts(old[ok])


def test(p, a, b, c, verbose=True):
    old, ok, models = earlier(p, a, b)
    later = table(p, b, c, T2)
    full = table(p, a, c, T1 + T2, span=7)
    use = ok & quality(later, 0.88)
    fast = ok & (old.speed >= old.loc[ok, "speed"].median())
    scored = later[use]

    def contrast(d):
        s = compare(d, models)
        return np.r_[
            ratecontrast(d),
            (s["single"] - s.two).mean(),
            (s["single"] - s.free).mean(),
            (s.scale1948 - s.free).mean(),
            (s.scale1738 - s.free).mean(),
        ]

    if verbose:
        print("loss means", compare(scored, models).mean())
        print(
            "sector contrast / gains over single for two and free / over 1948 and 1738 for free",
            jk(scored, contrast),
        )
        print("unscored", later.index[ok & ~use].tolist())
        for tag, d in [
            ("early", old[ok]),
            ("reserved", scored),
            ("long", full[use]),
            ("all available", later[ok & later.rho.notna()]),
            ("fast early", old[fast]),
            ("fast reserve", later[fast & use]),
            ("outer", later[use & (later.r > 10)]),
        ]:
            examine(d, tag)
        for tag, site in SITES.items():
            beta = fit(scored, site)
            print(tag, beta.round(4), np.mean(loss(scored, beta)))
    return later, full, use, fast


if __name__ == "__main__":
    import sys

    a, b, c = [get(k) for k in ("03", "13", "cont")]
    p = pick(a, c)
    x = cut(a, p)
    y = cut(b, p)
    d, ok, f = earlier(p, x, y)
    print("calibration", f)
    examine(d[ok], "old")
    if "--late" in sys.argv:
        test(p, x, y, cut(get("25"), p))
