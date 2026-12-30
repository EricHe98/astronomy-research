"""Apply the search without optimizing on held-out visits."""

import numpy as np
from orbit import projected, primary, search, shuffled, row_scores, KGRID, strength
from lines import TARGET, profiles
from obtain import stars


def run(group, prior=None):
    from extract import pixels, correlation

    m, b = pixels(TARGET, group)
    a = correlation(b).sum(1)
    u = projected(m[:, 0], stars().loc[TARGET])
    tr = primary(a, u) if prior is None else np.asarray(prior)
    p = profiles(b, u, tr)[:2]
    print(group, tr)
    return dict(meta=m, raw=a, u=u, tr=tr, p=p)


def check(d, k=None, n=9999):
    u = d["u"]
    g = d["tr"][0]
    c = d["p"].sum(axis=1)
    free = search(c, g, u)
    grid = KGRID if k is None else np.array([k])
    r = search(c, g, u, grid)
    s = shuffled(c, g, u, k=grid, exact=k is not None, n=n)
    print(
        "Best K, score, line scale",
        free,
        "tested",
        r,
        "exceed, total, null quartiles and max",
        sum(s[1:] >= s[0] - 1e-8),
        len(s) - 1,
        np.percentile(s[1:], [25, 50, 75, 100]),
    )
    print("Opposite and zero", search(c, g, u, -r[:1]), search(c, g, u, np.zeros(1)))
    print("Chips, at chosen K and free")
    for a in d["p"].transpose(1, 0, 2, 3):
        print(search(a, g, u, r[:1]), search(a, g, u))
    z = row_scores(c, g, u, r[:1])[:, 0]
    print("Scores and line power per visit")
    print(np.c_[d["meta"][:, 0], u, g - r[0] * u, strength(z), z[1]].round(3))
    for t in np.unique(d["meta"][:, 2]):
        use = d["meta"][:, 2] == t
        print(
            "Plate",
            t,
            "free, then chosen K",
            search(c[:, use], g, u[use]),
            search(c[:, use], g, u[use], r[:1]),
        )
    return r, s


def measure(group, prior=None, k=None):
    d = run(group, prior)
    np.savez_compressed(group, **d)
    check(d, k)
