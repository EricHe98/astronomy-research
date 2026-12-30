"""Explore the Kepler timing valley, using sky-plane speed and distance as separate predictions."""

import tempfile, ctypes, subprocess
from functools import lru_cache
from scipy.integrate import DOP853
from scipy.optimize import least_squares
from dynamics import state, G, MODES, EARTH
from model import K
import numpy as np

T0 = 4969.305
RS = 0.97 * 0.00465046726
TABLE = np.vstack([DOP853.A, DOP853.B])


@lru_cache()
def build():
    with tempfile.TemporaryDirectory() as d:
        path = d + "/model.so"
        subprocess.run(
            [
                "g++",
                "-O3",
                "-shared",
                "-std=c++17",
                "-fPIC",
                "integrate.cpp",
                "-o",
                path,
            ],
            check=True,
        )
        lib = ctypes.CDLL(path)
    arr = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    lib.run.argtypes = [
        arr,
        arr,
        arr,
        ctypes.c_double,
        ctypes.c_double,
        arr,
        ctypes.c_int,
    ]
    return lib


def fast(p, span=1460, h=0.62, sign=1, mass=EARTH):
    m, q = state(p, sign=sign, mass=mass)
    # Begin one step early to bracket the initial c conjunction.
    a = np.empty((2300, 4))
    n = build().run(q, G * m, TABLE, h, span, a, len(a))
    assert n > 0
    a = a[:n]
    a[:, 1] += T0
    return a


def getpred(p, obs, rs=RS, h=0.62, span=1460):
    a = fast(p, h=h, span=span)
    out = np.zeros((len(obs), 3))
    for j in (0, 1):
        m = obs[:, 0] == j
        g = a[a[:, 0] == j]
        i = obs[m, 1].astype(int) - 1
        if len(g) <= max(i) or abs(g[0, 1] - [4977.25, 4969.305][j]) > 3:
            return np.full_like(out, 1e4)
        time, r, speed = g[i, 1:].T
        t14 = 48 * np.sqrt(np.maximum(0, ((1 + K[j]) * rs) ** 2 - r * r)) / speed
        out[m] = np.column_stack([time, t14, r / rs])
    return out


def objective(p, obs, shape=True, tfloor=1.0, dfloor=4.0, rs=RS, h=0.62):
    time, dur, impact = getpred(p, obs, rs=rs, h=h).T
    a = (time - obs[:, 3]) * 1440 / np.hypot(60 * obs[:, 5], tfloor)
    if not shape:
        return a
    b = (dur - obs[:, 4]) * 60 / np.hypot(60 * obs[:, 6], dfloor)
    return np.r_[a, b]


def fit(p0, obs, which=None, steps=60, **kw):
    if which is None:
        which = np.arange(13)
    p = p0.copy()

    def f(x):
        p[which] = x
        return objective(p, obs, **kw)

    # Scale for differences with respect to elements (period and angles included).
    eps = np.array(
        [
            0.0001,
            2.0e-8,
            0.00000015,
            0.00004,
            0.00010,
            0.0001,
            0.0001,
            4.0e-8,
            0.00000015,
            0.00004,
            0.00004,
            0.0001,
            0.0001,
        ]
    )[which]

    def jac(x):
        v = f(x)
        return np.stack(
            [(f(x + dx) - v) / a for dx, a in zip(np.diag(eps), eps)], axis=1
        )

    lo = np.array(
        [15, 19.19, 0.001, 88.1958, -720, 240, 10, 38.9, 0.001, 88.8707, -20, 100, 245]
    )
    hi = np.array(
        [70, 19.4, 0.20, 91.8042, 720, 330, 55, 39.2, 0.20, 91.1293, 20, 245, 330]
    )
    res = least_squares(
        f,
        np.clip(p[which], lo[which], hi[which]),
        bounds=(lo[which], hi[which]),
        jac=jac,
        max_nfev=steps,
        x_scale="jac",
        ftol=1.0e-8,
        xtol=1.0e-11,
    )
    r = f(res.x)
    return (
        p.copy(),
        np.sum(r[: len(obs)] ** 2),
        np.sum(r[len(obs) :] ** 2),
        res.nfev,
        res.optimality,
    )


def basefit(p0, obs, fixed=True, **kw):
    q = np.array([1, 5, 7, 12])
    x = fit(p0, obs, which=q, steps=8, shape=False)[0]
    return fit(x, obs, which=np.arange(int(fixed), 13), **kw)


def run_search(obs):
    rows = []
    for i, p in enumerate(MODES):
        f, a, b, n, o = basefit(p, obs, fixed=False, steps=180)
        rows.append([i + 1, n, o, a, b, *f])
    return np.array(rows)


def variants(obs, r, p, search):
    from reference import clock

    exemplars = search[:2, 5:]
    rows = []
    for name, kw, data in [
        ("primary", {}, obs),
        ("stretch", {}, clock(r, p, "stretch")),
        ("quadratic", {}, clock(r, p, order=2)),
        ("low_r", dict(rs=0.93 * RS / 0.97), obs),
        ("high_r", dict(rs=1.01 * RS / 0.97), obs),
        ("wide", dict(tfloor=2.0, dfloor=8.0), obs),
        ("formal", dict(tfloor=0.0, dfloor=0.0), obs),
        ("fine", dict(h=0.32), obs),
        *[(f"Q{i}", {}, obs[obs[:, 2] != i]) for i in range(1, 18)],
    ]:
        for k, start in enumerate(exemplars):
            x, a, b, n, o = fit(start, data, steps=80, **kw)
            rows.append([k, kw.get("rs", RS), a, b, *x])
            yield name, rows[-1]


def extra(obs, r, p, short, search):
    from reference import clock, free_shape

    for name, data in [
        ("fast", clock(r, p, short=short)),
        ("red", clock(r, p, limb=(0.25, 0.20))),
        ("blue", clock(r, p, limb=(0.45, 0.34))),
        ("early", obs[obs[:, 2] <= 10]),
        ("late", obs[obs[:, 2] >= 7]),
        ("free", free_shape(r, p)[1]),
    ]:
        for k, start in enumerate(search[:2, 5:]):
            x, a, b, n, o = fit(start, data, steps=100)
            yield name, [k, RS, a, b, *x]


def masses(obs, search):
    for k, start in enumerate(search[:2, 5:]):
        for mass in (31.58, 36.0, 39.0, 42.0, 44.0, 46.0, 47.11):
            y = start.copy()
            y[0] = mass
            y[6] *= mass / start[0]
            x, a, b, n, o = basefit(y, obs, fixed=True, steps=130)
            yield [k, mass, n, o, a, b, *x]


def prediction_draws(obs, alt, n=256):
    """Local, conditional orbit sensitivity. Propagate all thirteen elements together."""
    rng = np.random.default_rng(491)
    result = []
    for row in alt[0]:
        p = row[4:]
        scale = np.array(
            [
                0.001,
                2.0e-7,
                1.0e-6,
                0.0001,
                0.0002,
                0.0002,
                0.001,
                4.0e-7,
                1.0e-6,
                0.0001,
                0.0001,
                0.0002,
                0.0002,
            ]
        )
        jac = np.stack(
            [
                (objective(p + m, obs) - objective(p - m, obs)) / 2
                for m in np.diag(scale)
            ],
            axis=1,
        )
        q, s, h = np.linalg.svd(jac, full_matrices=False)
        assert s.min() > 1.0e-10
        diff = (rng.normal(size=(n, len(p))) / s) @ h * scale
        draws = []
        for x in p + diff:
            a = fast(x, h=0.50, span=6900)
            c = a[a[:, 0] == 1][167:175]
            assert len(c) == 8
            d = (
                48
                * np.sqrt(np.maximum(((1 + K[1]) * RS) ** 2 - c[:, 2] ** 2, 0))
                / c[:, 3]
            )
            draws.append(np.column_stack((c[:, 1], d)))
        result.append(draws)
    return np.array(result)


def build_grid(search, alt, mass, obs):
    orbits = []
    for pair in alt:
        both = []
        for k, row in enumerate(pair):
            q = fast(row[4:], span=7300, h=0.32)
            # Save sky chords at the same epochs across alternatives.
            both.append(
                np.vstack([q[q[:, 0] == j][:n] for j, n in enumerate([375, 187])])
            )
        orbits.append(both)
    np.savez_compressed(
        "orbits.npz",
        search=search,
        variants=alt,
        mass=mass,
        sky=orbits,
        draws=prediction_draws(obs, alt),
    )


if __name__ == "__main__":
    from reference import clock

    data = np.load("kepler.npz")
    r, p, sc = [data[k] for k in ("events", "points", "short")]
    obs = clock(r, p)
    search = run_search(obs)
    alt = np.array(
        [v for name, v in [*variants(obs, r, p, search), *extra(obs, r, p, sc, search)]]
    ).reshape(-1, 2, 17)
    mass = np.array(list(masses(obs, search)))
    build_grid(search, alt, mass, obs)
    from reference import calibrate

    records = dict(np.load("kepler.npz"))
    records["recovery"] = calibrate(r, p, records["noise"])
    np.savez_compressed("kepler.npz", **records)
