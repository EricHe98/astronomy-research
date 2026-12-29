"""Retrospective physical scaling of the light in the resolved wings."""

import numpy as np
from scipy.optimize import minimize_scalar
from tests import runs, split


def variables(x, harm=1):
    a = np.radians(x.pa.to_numpy() * 2)
    C = np.column_stack(
        [np.ones(len(a))]
        + [f(a * j) for j in range(1, harm + 1) for f in (np.cos, np.sin)]
    )
    ref = np.percentile(x.mag[split(x)], 10)
    F = 10 ** (-0.4 * (x.mag.values - ref))
    y = 1 - np.exp(-x.res.to_numpy())
    return C, F, y, runs(x)


def exponent(x, harm=1, zero=0.0, uniform=False, add=None):
    C, F, y, g = variables(x, harm)
    y = y - zero
    # Fit in fractional contrast units. Equal-run and calibration-floor
    # sensitivity are reported separately.
    w = 1 / np.sqrt(np.bincount(g)[g]) if uniform else np.ones(len(F))
    w = w / w.mean()

    def loss(beta, mask, full=False):
        X = C * F[:, None] ** (beta - 1)
        if add is not None:
            X = np.c_[X, add]
        A = X * w[:, None]
        b = np.linalg.lstsq(A[mask], (y * w)[mask], rcond=None)[0]
        r = (y - X @ b) * w
        return (r, b) if full else r[mask] @ r[mask]

    def one(mask):
        return minimize_scalar(
            loss,
            bounds=(-0.6, 2),
            method="bounded",
            args=(mask,),
            options={"xatol": 1e-7},
        ).x

    beta = one(g >= 0)
    b = np.array([one(g != j) for j in range(g[-1] + 1)])
    se = b.std() * np.sqrt(len(b) - 1)
    rms = [np.sqrt(loss(v, g >= 0) / len(g)) for v in (0.0, beta, 1.0)]
    return np.array([beta, se, b.min(), b.max(), *rms])


def blend(x, variable=False):
    """One point at a fixed offset, total light measured by Gaia.
    Visibility modulus is exact for untruncated profiles with common PSF.
    """
    from scipy.optimize import least_squares

    C, F, y, g = variables(x)
    a = np.deg2rad(x.pa.values)
    k = 2 * np.pi * 2 / (18 * 58.934)

    def residual(p):
        r, phi, b = p[:3]
        h = b * (F.min() / F) ** (1 - p[3] if variable else 1)
        pred = 1 - abs(1 + h * (np.exp(1j * k * r * np.cos(a - phi)) - 1))
        return pred - y

    fits = [
        least_squares(
            residual,
            [r, p, 0.08] + ([0.5] if variable else []),
            bounds=(
                [0, -np.inf, 0] + ([0] if variable else []),
                [480, np.inf, 1] + ([1] if variable else []),
            ),
        )
        for r in [45, 125, 240, 400]
        for p in np.arange(0, np.pi, np.pi / 6)
    ]
    q = min((f for f in fits if f.success), key=lambda f: f.cost)
    r, phi, b = q.x[:3]
    return np.array(
        [
            r,
            np.degrees(phi) % 180,
            b,
            (q.x[3] if variable else 0),
            np.sqrt(np.mean(q.fun**2)),
        ]
    )


def local(x, h):
    dt = abs(x.mjd.values[:, None] - h.mjd.values)
    same = (dt < 0.008) & (x.fov.values[:, None] == h.fov.values)
    gate = x.cls.values[:, None] == h.cls.values
    dm = abs(x.mag.values[:, None] - h.mag.values)
    dc = abs(x.color.values[:, None] - h.color.values)
    for mask in (
        same,
        same & gate,
        same & gate & (dc < 0.6) & (dm < 0.9),
        same & (dc < 0.3) & (dm < 0.5),
    ):
        use = mask.any(1)
        w = x[use].copy()
        w["res"] = w.res - np.array([np.median(h.res.values[ok]) for ok in mask[use]])
        yield w


def mean_angle(x):
    from shape import broadening

    g = runs(x)
    az, A, m = broadening(x)
    samples = np.array([broadening(x[g != j]) for j in range(g[-1] + 1)])
    err = ((samples[:, 0] - az + 90) % 180 - 90).std() * np.sqrt(g[-1])
    return np.array([az, err, A, samples[:, 1].std() * np.sqrt(g[-1]), m])


def contrasts(x):
    from scipy.optimize import minimize_scalar

    C, F, y, g = variables(x)

    def solve_for(mask):
        def calc(beta):
            A = C * F[:, None] ** (beta - 1)
            return A @ np.linalg.lstsq(A[mask], y[mask], rcond=None)[0]

        beta = minimize_scalar(
            lambda b: np.sum((y[mask] - calc(b)[mask]) ** 2),
            bounds=(-0.6, 2),
            method="bounded",
        ).x
        both = np.c_[C, C / F[:, None]]
        alt = both @ np.linalg.lstsq(both[mask], y[mask], rcond=None)[0]
        return np.stack((calc(0.0), calc(1.0), calc(beta), alt), axis=1)

    held = np.copy(split(x))
    output = []
    for train in [True, False]:
        residuals = []
        for j in np.unique(g):
            if train and held[g == j][0]:
                continue
            pred = solve_for(held if train else g != j)
            residuals.append(((y[:, None] - pred)[g == j] ** 2).mean(0))
        errors = np.array(residuals)
        output.append(np.sqrt(errors.mean(0)) * 1000)
        output.append((errors[:, :2] > errors[:, [2]]).sum(axis=0))
        diff = errors[:, :2] - errors[:, [2]]
        output.append(diff.mean(0) / diff.std(0, ddof=1) * np.sqrt(len(diff)))
    return output


def point_prediction(x, fit, i):
    _, F, _, _ = variables(x)
    r, phi, m, beta, _ = fit
    light = m * (F.min() / F) ** (1 - beta)
    pro = r * np.cos(np.deg2rad(x.pa.values - phi))
    return 1 - np.abs(1 + light * (np.exp((2j * np.pi * i / (18 * 58.934)) * pro) - 1))


def screen_challenge(x, h, n=1024):
    """Replay limiting laws on simultaneous field residuals. Draw persistent
    star weights per trial so one reference can recur at many observations.
    """
    C, F, y, g = variables(x)
    rng = np.random.default_rng(7172)
    dist = abs(x.mjd.values[:, None] - h.mjd.values)
    same = (dist < 0.008) & (x.fov.values[:, None] == h.fov.values)
    dm = (x.mag.values[:, None] - h.mag.values) / 0.6
    dc = (x.color.values[:, None] - h.color.values) / 0.35
    different = x.cls.values[:, None] != h.cls.values
    # All stars meeting the time cut can be drawn. Color and gate overlap
    # are limited, so report the match errors as part of the check.
    cost = 0.5 * (dm**2 + dc**2) + 3 * different
    idx = np.unique(h.sid, return_inverse=True)[1].ravel()
    weights = rng.gumbel(size=(n, idx.max() + 1))
    take = np.array(
        [
            k[np.argmax(weights[:, idx[k]] - c[k], axis=1)]
            for ok, c in zip(same, cost)
            for k in [np.flatnonzero(ok)]
        ]
    )
    ref = 1 - np.exp(-h.res.values[take])
    rr = np.arange(len(x))[:, None]
    quality = [
        different[rr, take].mean(),
        np.median(abs(dm[rr, take])) * 0.6,
        np.median(abs(dc[rr, take])) * 0.35,
    ]
    estimate = exponent(x)[0]
    result = []
    for beta in (0.0, 1.0):
        A = C * F[:, None] ** (beta - 1)
        fake = ref + (A @ np.linalg.lstsq(A, y, rcond=None)[0])[:, None]
        beta_grid = np.arange(-60, 201) / 100
        costs = []
        for v in beta_grid:
            B = C * F[:, None] ** (v - 1)
            costs.append(np.sum((fake - B @ (np.linalg.pinv(B) @ fake)) ** 2, axis=0))
        solved = beta_grid[np.argmin(costs, axis=0)]
        result.append(
            [
                *np.percentile(solved, [2.5, 50, 97.5]),
                int(np.sum(solved >= estimate if not beta else solved <= estimate)),
            ]
        )
    return quality, np.array(result)


def repeated(x, sep=5, dm=0.5):
    """Select disjoint runs, closest angle first. Treat the 180-degree
    ambiguity consistently with the width diagnostic.
    """
    _, F, y, g = variables(x)
    a = x.pa.values
    diff = abs((a[:, None] - a + 90) % 180 - 90)
    ii, jj = np.where(
        (diff < sep) & (g[:, None] != g) & (x.mag.values - x.mag.values[:, None] >= dm)
    )
    used = set()
    rows = []
    for i, j in sorted(zip(ii, jj), key=lambda t: diff[t]):
        if g[i] in used or g[j] in used:
            continue
        used.update([g[i], g[j]])
        ratio = F[j] / F[i]
        rows.append((i, j, ratio, diff[i, j], y[i], y[j], ratio * y[j]))
    return np.array(rows)


def impostors(x):
    """Withhold entire observing runs. Can a constant, elongated background
    plus an isotropic color or magnitude error mimic the power law?
    """
    C, F, y, g = variables(x)
    mag = x.mag.to_numpy() - x.mag.median()
    color = x.color.to_numpy() - x.color.median()
    options = [
        C,
        C / F[:, None],
        np.c_[C, color],
        np.c_[C, mag, mag * mag],
        np.c_[C / F[:, None], color],
        np.c_[C / F[:, None], mag, mag * mag],
    ]
    rms = []
    for j in np.unique(g):
        a = g != j
        results = []
        for X in options:
            b = np.linalg.lstsq(X[a], y[a], rcond=None)[0]
            results.append(np.mean((y[~a] - X[~a] @ b) ** 2))
        rms.append(results)
    return 1000 * np.sqrt(np.mean(rms, axis=0))
