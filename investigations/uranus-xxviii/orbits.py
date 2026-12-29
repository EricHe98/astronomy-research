"""Low-e and low-i kinematic fit. Distance unit km, angular frequencies in degrees/day."""

import numpy as np
from scipy.optimize import least_squares, brentq
from scipy.linalg import solve_triangular
from forecast import REF, PHASE, DIST
from geometry import plane, xyz, POLE, sky, position
from imaging import uv


def deg(x):
    return np.deg2rad(x)


def speed(r):
    q = (25559 / r) ** 2
    a = 1.5 * 0.003341 * q
    b = -1.875 * (-3.04e-5) * q**2
    v = 1 + a + b
    n = 86400 * np.rad2deg(np.sqrt(5793950.61 * v / r**3))
    # radial and vertical epicyclic frequencies for equatorial J2 and J4
    return (
        n,
        n * (1 - np.sqrt((1 - a - 3 * b) / v)),
        n * (1 - np.sqrt((1 + 3 * a + 5 * b) / v)),
    )


def pointing(k, t):
    u = position(k, 799, t)
    return np.linalg.solve(sky(u) @ plane(), (sky(u) @ (-xyz(*POLE)))[..., None])[
        ..., 0
    ]


def xy(data):
    return data[:, 3, None] * uv(deg(data[:, 2]))


def model(p, rate, data):
    # phase at first epoch and differential phase over the 247-day interval
    d, df, ec, es, ic, isn = p
    t = data[:, 1] - REF[0]
    n = rate + df / np.diff(REF)[0]
    a = brentq(lambda x: speed(x)[0] - n, 54000.0, 58000.0)
    _, aps, node = speed(a)
    L = deg(PHASE[0] + d + n * t)
    M = L - deg(aps * t)
    F = L - deg(node * t)
    dr = -(ec * np.cos(M) + es * np.sin(M))
    da = 2 * n / (n - aps) * (ec * np.sin(M) - es * np.cos(M))
    h = ic * np.sin(F) - isn * np.cos(F)
    return a * ((1 + dr[:, None]) * uv(L + da) + h[:, None] * data[:, 4:6])


def solve(data, stat, sys, n, params=6):
    cov = np.diag(stat**2) + (data[:, 0, None] == data[None, :, 0]) * np.outer(sys, sys)
    L = np.linalg.cholesky(cov)

    def res(p):
        m = model(np.pad(p, (0, 6 - len(p))), n, data)
        return solve_triangular(L, m - xy(data), lower=True).ravel()

    fit = least_squares(res, np.zeros(params))
    if not fit.success:
        raise RuntimeError(fit.message)
    covp = np.linalg.inv(fit.jac.T @ fit.jac)
    return fit.x, 2 * fit.cost, np.sqrt(np.diag(covp)), covp


def fit(z, span=22):
    ny, nx = np.array(z.shape) // 2
    y, x = np.mgrid[-ny : ny + 1, -nx : nx + 1]
    use = (abs(x) <= span) & (abs(y) <= span)
    x = x[use]
    y = y[use]
    u = z[use]

    def f(p):
        a, b, A, s, t, dc, bx, by = p
        return (
            dc
            + bx * x
            + by * y
            + A * np.exp(-0.5 * (((x - a) / s) ** 2 + ((y - b) / t) ** 2))
            - u
        )

    sol = least_squares(
        f,
        [0, 0, u.max(), 8, 6, np.median(u), 0, 0],
        bounds=(
            [-14, -14, 0, 3, 3, -np.inf, -np.inf, -np.inf],
            [14, 14, np.inf, 16, 14, np.inf, np.inf, np.inf],
        ),
    )
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.x


def fit26(z):
    y, x = np.mgrid[-16:17, -50:51]
    x = x * np.deg2rad(0.1) * DIST[2] / 100
    good = np.isfinite(z) & (abs(x) < 22) & (abs(y) <= 14)
    y = y[good]
    x = x[good]
    u = z[good]

    def f(p):
        a, b, A, s, t, dc, bx, by = p
        return (
            dc
            + bx * x
            + by * y
            + A * np.exp(-0.5 * (((x - a) / s) ** 2 + ((y - b) / t) ** 2))
            - u
        )

    if len(y) < 150:
        return np.full(8, np.nan)
    from scipy.optimize import least_squares

    sol = least_squares(
        f,
        [0, 0, max(u.max(), 0.1), 6, 5, np.median(u), 0, 0],
        bounds=(
            [-14, -12, 0, 2, 2, -np.inf, -np.inf, -np.inf],
            [14, 12, np.inf, 14, 12, np.inf, np.inf, np.inf],
        ),
    )
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.x


def alias(k, data):
    from scipy.optimize import least_squares
    from scipy.linalg import solve_triangular

    # measured longitude errors with a free discrete turn count and free e and i
    n = (360 * k + np.diff(PHASE)[0]) / np.diff(REF)[0]
    t = data[:, 1] - REF[0]
    target = xy(data)

    def fit(stat, sys):
        L = np.linalg.cholesky(
            np.eye(len(t)) * stat**2 + (data[:, 0, None] == data[None, :, 0]) * sys**2
        )

        def fun(p):
            test = model(p, n, data)
            return solve_triangular(L, test - target, lower=True).ravel()

        bounds = np.array([5.0, 8.0, 0.02, 0.02, 0.035, 0.035])
        opt = least_squares(fun, np.zeros(6), bounds=(-bounds, bounds), max_nfev=100)
        assert opt.success
        return 2 * opt.cost

    return [n, fit(110, 90), fit(500, 500)]
