"""Gaia motion on the tangent plane. mas, BJD(TDB) minus 2450000, north/east."""

import numpy as np
from scipy.optimize import least_squares

CUT = 7936.875
P = 0.3641393156
T0 = 2784.554043
YR = 365.25
LIGHT = 499.004784
K = 28.08
PHI = 135.55
YEARS = 11.22


def visits(d):
    return d[d.n >= 3].sort_values("time").reset_index(drop=True)


def xy(d):
    theta = np.radians(np.asarray(d.angle))
    return np.stack([np.cos(theta), np.sin(theta)], axis=1)


def plate(d):
    u = xy(d)
    return np.c_[u, u * ((np.asarray(d.time) - CUT) / YR)[:, None], d.par]


def phase(d):
    return ((np.asarray(d.time) - T0) / P + 0.5) % 1 - 0.5


def waves(angle):
    return np.stack([np.cos(angle), np.sin(angle)], axis=-1)


def projection(d, w):
    return (w[..., None] * xy(d)[:, None, :]).reshape((*w.shape[:-1], 4))


def inner(d):
    return projection(d, waves(2 * np.pi * phase(d)))


def ellipse(d, f, e, w):
    m = (
        2
        * np.pi
        * ((np.asarray(d.time) - CUT) * np.array(f)[..., None] + np.array(w)[..., None])
    )
    e = np.array(e)[..., None]
    u = m.copy()
    for i in range(12):
        u -= (u - e * np.sin(u) - m) / (1 - e * np.cos(u))
    return projection(
        d, np.stack([np.cos(u) - e, np.sqrt(1 - e**2) * np.sin(u)], axis=-1)
    )


def size(z):
    return np.linalg.svd(np.reshape(z, (-1, 2, 2)), compute_uv=False)[:, 0]


def scale(v):
    return 1.4826 * np.median(abs(v - np.median(v)))


def project(q, x):
    return x - q @ (q.T @ x)


def blind(d):
    # Only visits. No catalogue elements or system name supplied to solver.
    d = visits(d)
    y = np.asarray(d.al)
    sig = np.hypot(np.asarray(d.err), 0.1)
    X = plate(d) / sig[:, None]
    q = np.linalg.qr(X)[0]
    v = project(q, y / sig)
    span = np.ptp(d.time.to_numpy())
    grid = np.array(
        [
            (f, e, i / n)
            for e, n in [(0, 1), (0.35, 5), (0.65, 9)]
            for i in range(n)
            for f in np.linspace(1 / 1500, 1 / 100, 191)
        ]
    )
    shapes = project(q, ellipse(d, *grid.T) / sig[None, :, None])
    score = np.sum((np.linalg.qr(shapes)[0].swapaxes(1, 2) @ v) ** 2, axis=1)

    def fit(p, full=False):
        a = project(q, ellipse(d, *p) / sig[:, None])
        b = np.linalg.lstsq(a, v, rcond=None)[0]
        r = v - a @ b
        return (float(r @ r), float(size(b)[0])) if full else r

    tried = []
    modes = []
    for ix in np.argsort(-score):
        f, e, w = grid[ix]
        if any(abs(f - t) * span < 0.36 for t in tried):
            continue
        tried.append(f)
        a = least_squares(
            fit,
            [f, max(0.01, e), w],
            bounds=([1 / 1500, 0, w - 1], [1 / 100, 0.85, w + 1]),
            x_scale="jac",
            max_nfev=180,
        )
        if a.success:
            cost, amp = fit(a.x, True)
            modes.append([cost, 1 / a.x[0], a.x[1], amp, v @ v - cost])
        if len(tried) == 10:
            break
    kept = []
    for row in sorted(modes):
        if all(abs(row[1] / p[1] - 1) > 0.001 for p in kept):
            kept.append(row)
    return np.array(kept)


def planet(d, years=YEARS, phi=PHI):
    t = (np.asarray(d.time) - T0) / YR
    return projection(d, waves(t * 2 * np.pi / years + np.radians(phi)))


def orient(angle, ci):
    # cos(theta) along the line of nodes, sin(theta) perpendicular.
    # Input K fixes a sin(i), so a increases for inclined systems.
    a, c = np.broadcast_arrays(angle, ci)
    return (
        np.stack([np.cos(a), np.sin(a), -c * np.sin(a), c * np.cos(a)], axis=-1)
        / np.sqrt(1 - c * c)[..., None]
    )


def regress(a, b):
    coef = np.linalg.lstsq(a, b, rcond=None)[0]
    return coef, b - a @ coef


def clean(x):
    u, s, _ = np.linalg.svd(x, full_matrices=False)
    return u[:, s > 1.0e-10 * s[0]]


class Plate:
    def __init__(self, d, floor=0.1, binary=True, nuisance=None, scatter=None):
        self.d = d
        x = plate(d)
        if binary:
            x = np.c_[x, inner(d)]
        if nuisance is not None:
            x = np.c_[x, nuisance]
        y = d.al.to_numpy()
        self.scatter = scale(regress(x, y)[1]) if scatter is None else scatter
        self.sig = np.hypot(np.asarray(d.err), max(floor, self.scatter))
        self.x = x
        self.q = clean(x / self.sig[:, None])
        self.param, self.v = regress(x / self.sig[:, None], y / self.sig)
        self.plx = self.param[4]
        self.cost = self.v @ self.v
        self.g = np.cumsum(np.r_[0, np.diff(d.time) > 1])

    def remove(self, arr):
        return project(self.q, arr / self.sig[:, None])

    def free(self, years=YEARS, phi=PHI):
        z = self.remove(planet(self.d, years, phi))
        b, r = regress(z, self.v)
        return [self.cost - r @ r, size(b)[0], *b]

    def constrained(self, years=YEARS, phi=PHI, k=K):
        return optimum(
            self.v, self.remove(planet(self.d, years, phi)) * self.plx / LIGHT * k
        )


def optimum(v, z):
    # Profile the two orientation angles with the measured distance fixed.
    node, c = np.meshgrid(
        np.arange(0, 360, 5) * np.pi / 180, np.sin(np.deg2rad(np.arange(-86, 87, 4)))
    )
    o = orient(node.ravel(), c.ravel())
    w = z.T @ z
    delta = np.sum((o @ w) * o, axis=1) - 2 * o @ (z.T @ v)

    def residual(x):
        return z @ orient(*x) - v

    tried = []
    for i in [
        np.argmin(delta),
        np.argmin(np.where(c.ravel() < 0, delta, np.inf)),
        np.argmin(np.where(c.ravel() > 0, delta, np.inf)),
    ]:
        a = least_squares(
            residual,
            [node.ravel()[i], c.ravel()[i]],
            bounds=([-np.inf, -0.99999], [np.inf, 0.99999]),
            ftol=1.0e-10,
            max_nfev=2500,
        )
        if a.success:
            tried.append([2 * a.cost - v @ v, a.x[0] % (2 * np.pi), a.x[1]])
    if not tried:
        raise ArithmeticError("orientation fit failed")
    return np.array(min(tried))


def inject(s, plx, n, rng, random_phase=False, noise=None):
    # Each realization uses a projected physical orbit and either the original
    # field residuals or a block randomization of the target residuals.
    node = rng.uniform(0, 2 * np.pi, n)
    ci = rng.uniform(-0.9, 0.9, n)
    theta = rng.uniform(-np.pi, np.pi, n) if random_phase else np.zeros(n)
    a = K * plx / LIGHT / np.sqrt(1 - ci**2)
    # Independent form of the injection. Rotate the projected ellipse before
    # measuring the along-scan displacements; do not reuse the fitted axes.
    ang = (
        2 * np.pi * (s.d.time.to_numpy()[:, None] - T0) / (YEARS * YR)
        + np.deg2rad(PHI)
        + theta
    )
    psi = np.radians(s.d.angle.to_numpy())[:, None] - node
    al = a * (np.cos(ang) * np.cos(psi) + ci * np.sin(ang) * np.sin(psi))
    x = s.remove(al)
    u = clean(s.remove(planet(s.d)))
    if noise is None:
        noise = s.v[:, None]
    observed = noise + x
    gain = np.sum((u.T @ observed) ** 2, axis=0)
    # Known-orbit miss relative to no planet is an upper bound on the
    # best-orientation miss. It is safe for counting false exclusions.
    miss = -np.sum(x * x + 2 * noise * x, axis=0)
    return gain, miss


def field_trials(controls, plx=1000 / 31):
    rng = np.random.default_rng(18201)
    out = []
    for key, d in controls.items():
        a = visits(d)
        if len(a) < 15:
            out.append([key, len(a), np.nan, np.nan, np.nan, 0, 0, 0, 0])
            continue
        s = Plate(a)
        gain, amp = s.free()[:2]
        n = 64
        yes, bad = inject(s, plx, n, rng)
        alt, _ = inject(s, plx, n, rng, True)
        out.append(
            [
                key,
                len(a),
                s.scatter,
                gain,
                amp,
                n,
                (yes >= 25).sum(),
                (alt >= 25).sum(),
                (bad >= 25).sum(),
            ]
        )
    import pandas as pd

    return pd.DataFrame(
        out,
        columns="source_id n scatter gain axis total recovered free_phase false_miss".split(),
    )
