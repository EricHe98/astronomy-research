"""Fixed windows and simultaneous per-eclipse nuisance fits. Times in BJD TDB."""

import numpy as np
from scipy.optimize import least_squares, minimize_scalar
from obtain import TARGET


def ephem(row):
    return [float(row[k]) for k in ("period", "epoch", "duration_h")]


def windows(row, arr, header, visit, phase=0.0, quadratic=False):
    p, t0, d = ephem(row)
    dt, crowd = header[:2]
    t = arr[:, 0]
    n = np.rint((t - t0) / p - phase)
    mid = t0 + (n + phase) * p
    if quadratic:
        mid -= 0.5 * (n + phase) ** 2 * p * (0.131 / 86400 / 365.25)
    x = (t - mid) * 24 / d
    use = abs(x) <= 1.6
    rows = []
    for cycle in np.unique(n[use]):
        j = use & (n == cycle)
        u = x[j]
        # Must span both shoulders and sample the central interval.
        step = dt * 24 / d
        cnt = [np.sum(u < -0.65), np.sum(abs(u) < 0.45), np.sum(u > 0.65)]
        if min(cnt) < max(2, 0.45 / step):
            continue
        a = arr[j]

        def ratio(col, fac):
            norm = np.median(a[abs(u) > 0.65, col])
            return (a[:, col] / norm - 1) * 1.0e6 / fac, a[
                :, col + 1
            ] / norm * 1.0e6 / fac

        y, dy = ratio(1, 1.0)
        sap, dsap = ratio(3, crowd)
        rows.append(
            np.column_stack(
                [u, y, dy, n[j], u * 0 + visit, u * 0 + step, sap, dsap, mid[j]]
            )
        )
    return np.concatenate(rows) if rows else np.empty((0, 9))


def silhouette(x, step, w, g, limb):
    # A symmetric, rounded trapezoid for empirical depth transfer. Not an atmosphere model.
    v = x[:, None] + step[:, None] * np.linspace(-0.45, 0.45, 10)
    u = 2 * np.abs(v) / w
    z = np.clip((1 - u) / (2 * g), 0, 1) * (1 - limb * np.minimum(u, 1) ** 2)
    return z.mean(1)


class Profile:
    def __init__(self, a, poly=1, sap=False):
        x = a[:, 0]
        self.x = x
        self.step = a[:, 5]
        y, e = a[:, [6, 7] if sap else [1, 2]].T
        self.h = 1 / e**2
        self.grp, ids, self.g = np.unique(
            a[:, 3:5], axis=0, return_index=True, return_inverse=True
        )
        self.epochs = a[ids, 8]
        self.g = self.g.ravel()
        self.X = np.array([x**i for i in range(poly + 1)]).T
        G = np.array(
            [[self.sum(self.h * u * v) for v in self.X.T] for u in self.X.T]
        ).transpose(2, 0, 1)
        self.L = np.linalg.inv(G)
        self.signal = self.detrend(-y)

    def sum(self, v):
        return np.bincount(self.g, weights=v)

    def detrend(self, v):
        b = np.array([self.sum(self.h * u * v) for u in self.X.T]).T
        coeff = np.einsum("ijk,ik->ij", self.L, b)
        return v - np.einsum("ij,ij->i", self.X, coeff[self.g])

    def projection(self, params, shift=0.0):
        z = self.detrend(silhouette(self.x - shift, self.step, *params))
        power = self.sum(self.h * z * z)
        dot = self.sum(self.h * z * self.signal)
        return dot, power

    def timing(self, params):
        def cost(t):
            dot, q = self.projection(params, t)
            return -max(0.0, dot.sum()) ** 2 / q.sum()

        return minimize_scalar(
            cost, bounds=(-0.16, 0.16), method="bounded", options=dict(xatol=0.0001)
        ).x

    def shape(self):
        # Fit the unbinned exposures and profile out both nuisance coefficients per eclipse.
        def residual(p):
            sh, w, g, limb = p
            z = self.detrend(silhouette(self.x - sh, self.step, w, g, limb))
            amp = np.dot(self.h * z, self.signal) / np.dot(self.h * z, z)
            return np.sqrt(self.h) * (self.signal - z * amp)

        fit = least_squares(
            residual,
            [0, 1, 0.15, 0.25],
            bounds=([-0.15, 0.60, 0.035, -0.12], [0.15, 1.42, 0.49, 0.8]),
            xtol=2.0e-6,
            ftol=1.0e-9,
        )
        if not fit.success:
            raise RuntimeError(fit.message)
        return fit.x

    def estimate(self, params, shift=0.0):
        dot, power = self.projection(params, shift)
        return np.column_stack([self.grp, self.epochs, dot / power, 1 / np.sqrt(power)])


def combine(events):
    # Fixed photon weights. Propagate correlated scatter by deleting whole quarters/sectors.
    visit = events[:, 1]
    h = 1 / events[:, 4] ** 2
    y = events[:, 3]
    w = h / h.sum()
    center = w @ y
    groups = np.unique(visit)

    def jack(leave):
        return np.std(leave) * np.sqrt(len(leave) - 1)

    a = (
        [w[visit != g] @ y[visit != g] / w[visit != g].sum() for g in groups]
        if len(groups) > 1
        else []
    )
    b = (center - y * w) / (1 - w)
    return np.r_[
        center,
        max(1 / np.sqrt(h.sum()), jack(a) if a else 0.0, jack(b)),
        1 / np.sqrt(h.sum()),
        jack(a) if a else 0.0,
        jack(b),
        len(y),
    ]


def refine(row, obs):
    # The composite catalog periods and epochs can come from different studies.
    # Fit drifts on Kepler data only, including TrES-2 and Kepler-4.
    row = dict(row)
    for _ in range(3):
        a = np.vstack([windows(row, d, h, b) for b, d, h in obs])
        r = Profile(a)
        shape = r.shape()
        p, t, d = ephem(row)

        def fun(z):
            q = z[0] + z[1] * (a[:, 8] - t) / 1400
            u = r.detrend(silhouette(r.x - q, r.step, *shape[1:]))
            return np.sqrt(r.h) * (r.signal - u * (r.h * u @ r.signal) / (r.h * u @ u))

        delta = least_squares(fun, [shape[0], 0.0]).x
        row["epoch"] = t + delta[0] * d / 24
        row["period"] = p * (1 + delta[1] * d / 24 / 1400)
    return row
