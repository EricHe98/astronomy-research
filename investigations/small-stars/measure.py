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


def audit():
    from triple import target
    from lines import profiles

    m, b = target()
    tr = np.load("fit.npz")["tr"]
    u = projected(m[:, 0], stars().loc[TARGET])
    p = profiles(b, u, tr, replay=True)[:2]
    unmasked = profiles(b, u, tr, replay=True, mask=False)[:2].sum(1)
    amp = None
    for name, ix, k in [
        ("fit", slice(None, 17), None),
        ("reserve", slice(17, None), 113),
    ]:
        d = np.load(name + ".npz")
        np.testing.assert_allclose(m[ix], d["meta"])
        np.testing.assert_allclose(u[ix], d["u"], atol=1e-9)
        np.testing.assert_allclose(d["tr"], tr)
        if k is None:
            np.testing.assert_allclose(primary(d["raw"], u[ix]), tr, atol=1e-4)
        # The integer km/s Doppler mask is identical for the quantized replay.
        c = p[:, :, ix]
        a = search(c.sum(1), tr[0], u[ix])
        r, s = check(d, k)
        assert a[0] == (113 if k is None else 112)
        np.testing.assert_allclose(a, search(d["p"].sum(1), tr[0], d["u"]), rtol=0.0001)
        assert r[0] == 113 and abs(r[1] - (39.402 if k is None else 28.386)) < 0.002
        assert s[0] > s[1:].max() and len(s) == (10000 if k is None else 40320)
        if amp is None:
            amp = r[2]
        v = row_scores(c.sum(1), tr[0], u[ix], r[:1])[:, 0]
        assert np.all(v[0] > 0)
        # Diagnostic only. Find the highest unforced peak on each masked map.
        peaks = strength(d["p"].sum(1))[:, 50:431].argmax(1) - 190
        offset = peaks - (tr[0] - r[0] * u[ix])
        print("Independent peak locations, offsets", peaks, offset.round(2))
        assert np.count_nonzero(abs(offset) < 13) == (15 if k is None else 8)
        assert abs(offset).max() < 15
        print("gain at frozen amplitude", 2 * amp * v[0].sum() - amp**2 * v[1].sum())
        z = unmasked[:, ix]
        high = strength(z.sum(1))
        rev = search(z, tr[0], u[ix], np.arange(-180.0, -19.0))
        print(
            "Free stationary peak",
            high.argmax() - 240,
            high.max(),
            "reversed scan",
            rev,
        )
        assert high.max() < 10 and rev[1] < 0 and search(z, tr[0], u[ix])[0] == a[0]
        assert all(
            search(q, tr[0], u[ix], r[:1])[1] > 0 for q in c.transpose(1, 0, 2, 3)
        )
