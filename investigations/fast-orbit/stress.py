"""Sensitivity to accretion torque, orbit shape and time averaging."""

import numpy as np
from scipy.optimize import least_squares
from velocity import Pieces, GBM, BATSE, speed, cycles

SCALE = np.array([0.25, 0.003, 1.0, 15.0, 0.02, 4.0, 0.2])
NOM = np.r_[GBM, 368.3, 0.462, 310.4, 0.0]


def nonlinear(v, D=None, shape=False, aps=False, robust=False):
    # Profile over the local spin terms in every evaluation.
    free = np.array([True, True, D is None, shape, shape, shape, aps])
    start = NOM.copy()
    if D is not None:
        start[2] = D

    def convert(z):
        p = start.copy()
        p[free] += SCALE[free] * z
        return p

    def jac(z):
        return np.stack(
            [
                (v.resid(convert(z + q)) - v.resid(convert(z - q))) / 0.0004
                for q in np.eye(len(z)) * 0.0002
            ],
            axis=1,
        )

    r = least_squares(
        lambda z: v.resid(convert(z)),
        np.zeros(free.sum()),
        jac=jac,
        loss="soft_l1" if robust else "linear",
        f_scale=1.5,
        xtol=2e-7,
        ftol=1e-10,
        max_nfev=150,
    )
    assert r.success
    return convert(r.x), 2 * r.cost


def stats(v, **opt):
    runs = [nonlinear(v, D, **opt) for D in (None, -1.98, -3.7, 0)]
    return runs[0][0], np.array([c - runs[0][1] for _, c in runs]), runs[0][1]


def level(data):
    return Pieces(data[:, :6], floor=0.25)


def torque(data, method, **opts):
    # Extra nuisance directions. A common kink epoch per orbit but a separate step in each.
    v = Pieces(data[:, :6], floor=0.25, **opts)
    if method == "flare":
        b = (cycles(v.t, 53531.8, 41.478, -1.98) + 0.5) % 1 - 0.5
        y = np.tanh((b + 0.05) * 20)
    elif method == "spin":
        y = np.zeros(len(v.t))
        for k in range(len(v.blocks)):
            q = v.idx == k
            flux = data[v.used, 6][q]
            y[q] = np.cumsum(flux * v.span[q]) - 0.5 * flux * v.span[q]
    elif method == "light":
        y = data[v.used, 6]
    else:
        raise ValueError(method)
    p = v.project(y)
    norm = np.sqrt(np.bincount(v.idx, p * p))[v.idx]
    v.terms.append(p / np.where(norm > 1e-7, norm, np.inf))
    v.obs = v.project(v.y)
    return v


def versions(x):
    a = x[:, :6]
    yield "design", Pieces(a), {}
    yield "floor", level(x), {}
    yield "robust", level(x), dict(robust=True)
    for shift in [0.25, 0.5, 0.75]:
        yield f"offset{shift}", Pieces(a, offset=shift, floor=0.25), {}
    yield "quadratic", Pieces(a, degree=2, floor=0.25), {}
    for key in ("flare", "spin", "light"):
        yield key, torque(x, key), {}
    yield "shape", level(x), dict(shape=True)
    yield "turn", level(x), dict(shape=True, aps=True)
    yield "aps", level(x), dict(aps=True)
    t = a.copy()
    t[:, 3] = 0
    for k, ref in enumerate([BATSE, GBM]):
        s = t[:, 5] == k
        t[s, 4] = speed(t[s, 0], 0, ref)
    yield "instant", level(t), {}
    t = a.copy()
    t[:, 0] = (x[:, 9] + x[:, 10]) / 2
    for k, ref in enumerate([BATSE, GBM]):
        s = t[:, 5] == k
        t[s, 4] = speed(t[s, 0], t[s, 3], ref)
    yield "midpoint", level(t), {}
    t = a.copy()
    m = t[:, 5] == 1
    t[m, 4] = speed(t[m, 0], t[m, 3], (53531.650124, 41.471899683, -3.69625))
    yield "correction", level(t), {}
    # Cut spin changes by measuring the range per block after subtracting the monitor clock.
    v = level(x)
    for cut in [1.5, 2.5]:
        ranges = np.array([np.ptp(v.y[v.idx == j]) for j in range(len(v.blocks))])
        keep = ranges[v.idx] < cut
        yield f"spinRange{cut}", level(x[v.used][keep]), {}
