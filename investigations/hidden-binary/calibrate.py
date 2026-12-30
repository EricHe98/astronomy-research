"""Reference stars, null clocks, and faint moving-spectrum injections."""

from spectra import BENCH, catalog, orbit_grid, standards, bench, C, CK
from tracks import signal, fit, shuffle
import numpy as np


def pack(d, id, m, p, a):
    d[id + "m"] = m
    for j, (n, g, w) in enumerate(p):
        # Store independent elements only. Center n before rounding.
        d[f"{id}n{j}"] = (n - n.mean(axis=0)).astype("f4")
        d[f"{id}g{j}"] = g[np.tril_indices(len(g))].astype("f4")
        d[f"{id}w{j}"] = w
        if a is not None:
            d[f"{id}a{j}"] = a[j].astype("f4")


def unpack(d, id, f=0):
    from tracks import VEL

    p = []
    for j in range(3):
        n = d[f"{id}n{j}"].astype(float)
        if f:
            n += f * d[f"{id}a{j}"]
        g = np.empty([len(VEL)] * 2)
        ix = np.tril_indices(len(g))
        g[ix] = d[f"{id}g{j}"]
        g.T[ix] = g[ix]
        p.append((n, g, d[f"{id}w{j}"]))
    return d["visits"] if "visits" in d else d[id + "m"], p


def generate(optical=True):
    from reduce import test_field

    d = {}
    d["bench"], d["ccf"] = bench()
    d["std"] = standards()
    for j, name in enumerate(
        list(catalog().query("group=='field'").target.unique())
        + (["WASP-12"] if optical else [])
    ):
        pack(d, str(j), *test_field(name, j < 10))
    np.savez_compressed("controls.npz", **d)


def run(d, count=999, limit=11):
    for name in BENCH:
        for paired in (False, True):
            print(
                name,
                paired,
                orbit_grid(d["bench"], d["ccf"], name, paired)[:, :2].ravel(),
            )
    print("Standard zero points minus NEID", d["std"][:, -1] - d["std"][:, 3])
    out = []
    for j in range(limit):
        m, p = unpack(d, str(j))
        u = signal(m[:, 0])
        trial = shuffle(p, u, 27.0, seed=3476 + j, n=count)
        est = fit(p, u)
        off = np.array(
            [fit(p, signal(m[:, 0], k / 8), refine=False) for k in [1, 2, 3, 5, 6, 7]]
        )
        values = []
        for a in ([0.02, 0.04, 0.06] if j < 10 else [0.01, 0.0173, 0.025]):
            _, q = unpack(d, str(j), a)
            values.append(fit(q, u))
        v = np.array(values)
        print(
            j,
            est.round(3),
            np.sum(trial[1:] >= trial[0]),
            round(trial[0], 2),
            round(trial[1:].max(), 2),
            off[:, 2].max().round(2),
            v.round(3).tolist(),
            flush=True,
        )
        out.append(
            [*est, np.sum(trial[1:] >= trial[0]), trial[0], trial[1:].max(), *v.ravel()]
        )
    return np.array(out)


if __name__ == "__main__":
    generate()
    run(np.load("controls.npz"))


def algebra():
    # Check normalization against an explicit pixel-space residual with uneven weights.
    from tracks import interp, profile, VEL

    rng = np.random.default_rng(333)
    y = rng.normal(size=(8, 501))
    bank = rng.normal(size=(len(VEL), 501))
    w = rng.uniform(0.1, 2, size=len(y))
    v = rng.uniform(-100, 100, len(y))
    i, r = interp(v)
    t = bank[i] * (1 - r[:, None]) + bank[i + 1] * r[:, None]
    c = lambda a: a - np.average(a, axis=0, weights=w)
    inner = lambda a, b: np.sum(a * b * w[:, None])
    n = inner(c(y), c(t))
    d = inner(c(t), c(t))
    z, f = profile([(y @ bank.T, bank @ bank.T, w)], v)
    np.testing.assert_allclose([z, f], [n / np.sqrt(d), n / d], rtol=1e-10)
