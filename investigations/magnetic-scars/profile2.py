import numpy as np
from signal2 import bands, at, control
from scipy.optimize import minimize_scalar


def best(z, p=8.9026, h=2, dp=0.018):
    r = minimize_scalar(
        lambda v: bands(*z, v, h=h)[0],
        bounds=(p - dp, p + dp),
        method="bounded",
        options={"xatol": 1.0e-10},
    )
    return r.x, r.fun


def part(z, m):
    return tuple(k[m] for k in z)


def jack(z, p, h, dp):
    t, y, e = z
    seasons = np.floor((t - t.min()) / 180)
    u = np.unique(seasons)
    f = np.array([best(part(z, seasons != s), p, h, dp)[0] for s in u])
    return len(u), np.std(f) * np.sqrt(len(u) - 1), f.min(), f.max()


def frozen(z, p, h=2):
    t, y, e = z
    early = t < (t.max() + t.min()) / 2
    u = part(z, early)
    v = part(z, ~early)
    a = bands(*u, p, h=h)[1]
    phase = 2 * np.pi * (v[0] - 60000) / p
    shape = sum(
        a[i] * f(k * phase)
        for k in range(1, h + 1)
        for i, f in [(2 * k - 1, np.cos), (2 * k, np.sin)]
    )
    w = 1 / v[2] ** 2
    obs = v[1] - np.average(v[1], weights=w)
    shape -= np.average(shape, weights=w)
    block = np.cumsum(np.r_[True, np.diff(v[0]) > 1])
    dot = np.bincount(block, weights=shape * w * obs)[1:]
    rng = np.random.default_rng(109)
    draws = rng.choice([-1, 1], size=(9999, len(dot))) @ dot
    return [
        len(v[0]),
        len(dot),
        np.sum(w * (obs**2 - (obs - shape) ** 2)),
        sum(dot) / np.sum(w * shape**2),
        int(np.sum(draws >= sum(dot) * (1 - 1e-12))),
    ]


def audit(z):
    t, y, e = z
    p, chi = best(z)
    a, b = control()
    out = {
        "P": p,
        "seasons": jack(z, p, 2, 0.018),
        "trend": at(*z, p),
        "test": frozen(z, p),
        "single": best(z, h=1),
    }
    for label, period in [
        ("favored", p),
        ("prior", 10.89426),
        ("double", 2 * p),
        ("half", p / 2),
    ]:
        out[label] = [[bands(*q, period, h=h)[0] for h in (1, 2)] for q in [z, a, b]]
    out["fourier_double"] = [bands(*z, 2 * p, h=h)[0] for h in (3, 4)]
    out["early"] = best(part(z, t < (t.max() + t.min()) / 2), p, 2, 0.035)
    out["early_test"] = frozen(z, out["early"][0])
    out["late"] = best(part(z, t >= (t.max() + t.min()) / 2), p, 2, 0.035)
    aa = bands(*z, p, h=2)[1]
    phi = np.linspace(0, 1, 2000, endpoint=False)
    g = sum(
        aa[i] * f(k * 2 * np.pi * phi)
        for k in (1, 2)
        for i, f in [(2 * k - 1, np.cos), (2 * k, np.sin)]
    )
    out["min_phase"] = phi[g.argmin()]
    out["span"] = np.ptp(g)
    out["Fe_max"] = (at(*b, p, 60000)[2] + 0.5) % 1
    out["B_max"] = (at(*a, p, 60000)[2] + 0.5) % 1
    return out
