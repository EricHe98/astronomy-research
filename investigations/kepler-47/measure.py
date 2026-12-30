"""Phase-conditional test of a counter-moving, cool spectrum."""

import numpy as np
from orbit import search, shuffled, projected, interp
from obtain import stars

TARGET = 10020423


def build(group):
    from lines import motion, profiles, pixels

    m, b = pixels(TARGET, group)
    u, a, c = motion(m, b, stars().loc[TARGET])
    p = profiles(b, a[0] + a[1] * u)
    np.savez_compressed(group, m=m, u=u, a=a, c=c, p=p)


def at(p, v):
    d, s = [interp(x, v) for x in p]
    return np.sum(d) / np.sqrt(np.sum(s))


def assess(group, forecast=None):
    d = np.load(group + ".npz")
    m, a, u, p = [d[k] for k in ("m", "a", "u", "p")]
    g, k = a
    z = p.sum(1)
    r = search(z, g, u)
    print("primary", a, "secondary", r)
    if forecast is None:
        v = r[0]
        null = shuffled(z, g, u, n=9999, seed=4701)
    else:
        g, v = forecast
        null = shuffled(z, g, u, k=np.array([v]), exact=True)
    print(
        "phase test",
        null[0],
        (null[1:] >= null[0] - 1e-8).sum(),
        len(null) - 1,
        np.percentile(null, [50, 95, 99, 99.9]),
    )
    print("per detector", np.array([at(q, g - v * u) for q in p.transpose(1, 0, 2, 3)]))
    print(
        "stationary, reversed, topocentric",
        np.round([at(z, w) for w in (g + 0 * u, g + v * u, m[:, 1])], 3),
    )
    print(
        "best constant, opposite",
        max((at(z, h + 0 * u), h) for h in range(-140, 141)),
        search(z, g, -u),
    )
    return null, r


if __name__ == "__main__":
    import sys

    group = sys.argv[1]
    if "--build" in sys.argv:
        build(group)
    assess(group)
