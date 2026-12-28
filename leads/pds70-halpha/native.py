"""Native pixel regressions. All angles east of north."""

import numpy as np
from scipy import sparse
from scipy.ndimage import map_coordinates
from scipy.sparse.linalg import splu


def locate(r, pa):
    a = np.deg2rad(pa)
    return np.array([r * np.sin(a), r * np.cos(a)])


def spline(x, y, n=20, step=0.5):
    # Cubic tensor product. Coefficients sampled twice per detector pixel.
    def side(x):
        u = x / step
        ix = np.floor(u).astype(int)
        f = u - ix
        return ix[:, None] + n + np.arange(-1, 3), np.c_[
            (1 - f) ** 3,
            4 - 6 * f * f + 3 * f**3,
            1 + 3 * f + 3 * f * f - 3 * f**3,
            f**3,
        ] / 6

    i, u = side(x)
    j, v = side(y)
    a = (v[:, :, None] * u[:, None, :]).reshape(-1)
    k = (j[:, :, None] * (2 * n + 1) + i[:, None, :]).reshape(-1)
    assert k.min() >= 0 and k.max() < (2 * n + 1) ** 2
    return sparse.csr_matrix(
        (a, k, np.arange(0, len(a) + 1, 16)), shape=(len(x), (2 * n + 1) ** 2)
    )


class Fit:
    def __init__(
        self,
        a,
        e,
        q,
        cd,
        xy,
        years,
        modes=2,
        step=0.5,
        inner=2.45,
        outer=8.0,
        mask=0,
        t=None,
        ridge=1.0,
        fixed=None,
    ):
        self.which = np.array(years)
        self.n = len(a)
        y, x = np.mgrid[-11:12, -11:12]
        x = x[None] - xy[:, 0, None, None]
        y = y[None] - xy[:, 1, None, None]
        r2 = x * x + y * y
        self.inv = np.linalg.inv(cd)

        def mom(s):
            return np.sum(np.exp(-r2 / (2 * s * s)) * a, (1, 2))

        f = mom(2.5)
        self.normal = [np.median(f)] if fixed is None else list(fixed[0])
        scale = f / self.normal[0]
        focus = (mom(1.25) / f - 0.67) / 0.012
        self.focus = focus
        self.scale = scale
        use = (
            (r2 < outer**2)
            & (r2 >= inner**2)
            & ((q.astype(int) & ~mask) == 0)
            & (e > 0)
            & np.isfinite(e + a)
        )
        L = use.nonzero()[0]
        self.L = L
        self.x = x[use]
        self.y = y[use]
        self.use = use
        self.X = spline(self.x, self.y, step=step)
        self.z = a[use]
        self.err = e[use]
        self.epoch = years[L]
        if t is None:
            t = np.where(years == 0, 20.0, 60.0)
        self.t = t[L]
        add = np.median((e * e * t[:, None, None] - a) * t[:, None, None], axis=(1, 2))
        self.rn = np.maximum(add, 15)[L]
        # Flux-normalized central moments to trace focus, asymmetric PSFs and guiding.
        I = a * np.exp(-r2 / (2 * 1.45**2))

        frozen = iter(self.normal[1:])

        def moment(v):
            z = (I * v).sum((1, 2)) / I.sum((1, 2))
            if fixed is None:
                self.normal.append([np.median(z), np.std(z)])
            center, spread = self.normal[-1] if fixed is None else next(frozen)
            return np.clip((z - center) / spread, -3, 3)

        feats = [
            np.ones_like(scale),
            focus,
            np.clip(focus, -4.5, 3) ** 2 * 0.5 - 0.7,
            years > 0,
            moment(x * x - y * y),
            moment(x * y),
            moment(x * r2),
            moment(y * r2),
        ]
        X = sparse.hstack(
            [self.X.multiply((scale * v)[L, None]) for v in feats[:modes]], format="csr"
        )
        self.A = X
        if fixed is not None:
            pred = self.A @ fixed[1]
            self.res = self.z - pred
            err2 = (
                self.rn / self.t**2
                + np.maximum(pred, 0.1) / self.t
                + (0.035 * pred) ** 2
            )
            ok = (
                (self.z < 100 * scale[L])
                & (self.z > -4)
                & (abs(self.res) < 6 * np.sqrt(err2))
            )
            self.w = ok / err2
            self.yw = self.res * self.w
            self.fac = None
            return
        good = (self.z < 100 * scale[L]) & (self.z > -4)
        err = np.hypot(self.err, 0.02 * self.z)
        for i in range(3):
            self.w = good / err**2
            self.T = self.A.T.multiply(self.w).tocsr()
            normal = (self.T @ self.A).tocsc()
            self.fac = splu(
                normal
                + sparse.diags(
                    np.repeat([0.02] + [ridge] * (modes - 1), self.X.shape[1]),
                    format="csc",
                )
            )
            self.coef = self.fac.solve(self.T @ self.z)
            pred = self.A @ self.coef
            self.res = self.z - pred
            if i < 2:
                err = np.sqrt(
                    self.rn / self.t**2
                    + np.maximum(pred, 0.1) / self.t
                    + (0.035 * pred) ** 2
                )
                good = good & (abs(self.res) < 6 * err)
        self.yw = self.res * self.w

    def template(self, offset, width=0.77, emp=None):
        p = self.inv @ np.array(offset, float)
        u = self.x - p[self.L, 0]
        v = self.y - p[self.L, 1]
        if emp is not None:
            return map_coordinates(
                emp, [v * 2 + 20, u * 2 + 20], order=3, prefilter=False
            )
        return 0.68 / (2 * np.pi * width**2) * np.exp(-0.5 * (u * u + v * v) / width**2)

    def residual(self, Z):
        return Z if self.fac is None else Z - self.A @ self.fac.solve(self.T @ Z)


def empirical(a, q, xy, scale, ap=0.8894):
    # Fit the stellar image at the detector sampling before shifting it to a test location.
    y, x = np.mgrid[-11:12, -11:12]
    x = x[None] - xy[:, 0, None, None]
    y = y[None] - xy[:, 1, None, None]
    use = (x * x + y * y < 8.5**2) & ((q.astype(int) & ~16) == 0)
    X = spline(x[use], y[use])
    z = a[use] / scale[use.nonzero()[0]]
    weight = np.ones_like(z)
    for i in range(3):
        T = X.T.multiply(weight[None, :]).tocsr()
        fac = splu((T @ X).tocsc() + sparse.eye(X.shape[1], format="csc") * 0.001)
        core = fac.solve(T @ z)
        res = z - X @ core
        weight = (
            np.abs(res)
            < np.sqrt(1.2**2 + 0.08**2 * (X @ core) ** 2 + 0.15 * abs(X @ core)) * 3
        )
    psf = core.reshape(41, 41)
    y, x = np.mgrid[-20:21, -20:21]
    psf[x * x + y * y > 16**2] = 0
    return psf / (psf.sum() / 4 / ap)
