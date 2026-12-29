"""Test the independent TESS prediction over the full available sector."""

import numpy as np
from eclipses import H, REF, timings, etv, residuals
from occult import occultation, arrival
from motion import centers

# Use the actual pre-CHEOPS speeds to score the follow-up, not those from
# the later analytic velocity Jacobian. Rows = turning, fixed. Columns =
# visits 03, 05 and 04 (chronological order), in relative outer axes/day.
CHEOPS_SPEED = np.array(
    [
        [0.160280222649134, 0.15961108917161848, 0.225364323],
        [0.23254933693123148, 0.2325493363827813, 0.152169404],
    ]
)


def locate(tess):
    t, y = tess.T
    i = (t > 5963) & (t < 5966.7)
    depth = [np.mean(y[abs(t - z) < 0.0625]) for z in t[i]]
    return t[i][np.argmin(depth)]


def inner(tess, model, span=0.19, degree=2):
    a = timings(tess, span=span, degree=degree)
    mask = (a[:, 1] > 5964.1) | (abs(a[:, 1] - 5951.75) < 1)
    m, r, z, b = residuals(a, model, mask)
    ref = (
        arrival(5965.0, REF)
        + etv(5965.0, model)
        + np.polyval(b[::-1], 5965 - a[:, 1].mean())
    )
    return ref, a[m], r[m] * 1440, z[m] * 1440


def test(tess, p, c=None, **kw):
    if c is None:
        c = locate(tess)
    ref = inner(tess, p)[0]
    trials = [
        occultation(tess, c, ref + rev, speed=vv, impact=0.012, **kw)
        for rev in [0, H]
        for vv in [0.15, 0.227]
    ]
    return min(trials, key=lambda r: r[1]), trials


def gain(u, p, p0, scale=0.017):
    x = centers(p)[-1, 2]
    y = centers(p0)[-1, 2]
    return (u[1] - y) ** 2 / (scale**2 + 0.00045**2) - (u[1] - x) ** 2 / (
        scale**2 + 0.0122**2
    )
