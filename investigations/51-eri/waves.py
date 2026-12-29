"""Is the short velocity oscillation related to the independent light wave?"""

import numpy as np
from scipy.linalg import block_diag
from scipy.optimize import minimize_scalar

from search import groups, partial

F = 1 / 1.8526598017444986
MODES = np.array(
    [0.5398, 3.7659, 1.7764, 1.3094, 1.6762, 0.7132, 1.5052, 3.8616, 3.1491]
)
SECTORS = [5, 32, 98, 110]
CENTERS = [850.036, 854.444, 866.452]


def terms(t, f=F):
    a = 2 * np.pi * np.asarray(t)[:, None] * np.atleast_1d(f)
    return np.c_[np.cos(a), np.sin(a)]


def prop(b):
    return np.array([np.hypot(*b), np.arctan2(b[1], b[0]) / (2 * np.pi)])


def dist(x):
    return (x + 0.5) % 1 - 0.5


def wave(t, v, f=F, x=None, blocks=None, err=None):
    if x is None:
        x = np.ones((len(t), 1))
    if err is None:
        err = np.ones(len(t))
    a = np.c_[x, terms(t, f)] / err[:, None]
    y = v / err
    c = a.T @ a
    d = a.T @ y
    b = np.linalg.solve(c, d)
    p = prop(b[-2:])
    r = y - a @ b
    gain = np.sum(partial(y, np.linalg.qr(a[:, :-2])[0]) ** 2) - r @ r
    if blocks is None:
        blocks = groups(t[:, None])
    loo = []
    for k in np.unique(blocks):
        i = blocks == k
        loo.append(prop(np.linalg.solve(c - a[i].T @ a[i], d - a[i].T @ y[i])[-2:]))
    z = np.asarray(loo)
    z[:, 1] = dist(z[:, 1] - p[1])
    return np.r_[p, z.std(0) * np.sqrt(len(z) - 1), gain, r @ r, b[-2:]]


def velocity(d):
    t, v, s, status = d["rv"].T[:4]
    good = status == 0
    print("pipeline fit including all rows", wave(t, v).round(5))
    t, v, s = t[good], v[good], s[good]
    p, _, e, w, t0, k, mean = d["nss_two_body_orbit"][:7]
    assert abs(F - 1 / p) < 1.0e-10
    m = 2 * np.pi * (t - 2739.375 - t0) / p
    E = m.copy()
    for _ in range(9):
        E -= (E - e * np.sin(E) - m) / (1 - e * np.cos(E))
    w = np.deg2rad(w)
    vel = mean + k * (
        (np.cos(w) * (np.cos(E) - e) - np.sin(w) * np.sqrt(1 - e * e) * np.sin(E))
        / (1 - e * np.cos(E))
        + e * np.cos(w)
    )
    print("catalog chi2 and rms km/s", np.sum(((v - vel) / s) ** 2), np.std(v - vel))
    primary = wave(t, v)
    print("sine, then quoted errors", primary.round(5), wave(t, v, err=s).round(5))
    for q in [t < 2739.375, t >= 2739.375]:
        print("split", sum(q), wave(t[q], v[q]).round(4))
    for p in [219.15, 887.35]:
        print(
            "long RV",
            p,
            wave(
                t, v, 1 / p, x=np.c_[np.ones(len(t)), terms(t), terms(t, 2 * F)]
            ).round(5),
        )
    for fi in [F, MODES[0]]:
        print("frequency", fi, "single reduction", wave(t, v, fi)[4].round(4))
    z = v - v.mean()
    null = np.ones((len(t), 1)) / np.sqrt(len(t))
    # ±1 quoted frequency error for each published mode. This tests
    # the prior TESS list, without centering on the Gaia period.
    errors = np.array(
        [0.0005, 0.0004, 0.0005, 0.0005, 0.0006, 0.0006, 0.0007, 0.0007, 0.0008]
    )
    grid = (MODES[:, None] + errors[:, None] * np.linspace(-1, 1, 31)).ravel()
    a = terms(t, grid).reshape(len(t), 2, -1).transpose(2, 0, 1)
    banks = np.linalg.qr(a - null @ (null.T @ a))[0].swapaxes(1, 2).reshape(-1, len(t))

    def scores(y):
        r = partial(y, null)
        return np.sum((banks @ r).reshape(len(grid), 2, -1) ** 2, axis=1) / np.sum(
            r * r, axis=0
        )

    raw = scores(z)[:, 0].reshape(-1, 31)
    g = groups(t[:, None])
    rng = np.random.default_rng(1474)
    flips = rng.choice([-1.0, 1.0], (g.max() + 1, 16384))[g]
    zz = scores(z[:, None] * flips).max(0)
    print(
        "9-mode max explained fraction by mode",
        raw.max(1).round(4),
        "exceed",
        sum(zz >= raw.max() - 1.0e-9),
    )
    return primary, raw.max(1), int(sum(zz >= raw.max() - 1.0e-9))


def tess(d, verbose=True):
    rows = []
    for sec in SECTORS:
        t, y, sap, n = d[f"s{sec}"].T
        x = np.c_[np.ones(len(t)), t - np.mean(t), terms(t, MODES[1:])]
        fit = wave(t, y, x=x, blocks=np.floor(t), err=1 / np.sqrt(n))
        raw = wave(t, sap, x=x, blocks=np.floor(t), err=1 / np.sqrt(n))
        if verbose:
            print(sec, int(n.sum()), len(t), fit[:4].round(5), raw[:4].round(5))
        rows.append((t, y, x, n, fit, raw))

    def stacks(batch):
        t = np.concatenate([r[0] for r in batch])
        n = np.sqrt(np.concatenate([r[3] for r in batch]))
        y = np.concatenate([r[1] for r in batch]) * n
        q = np.linalg.qr(block_diag(*[r[2] for r in batch]) * n[:, None])[0]
        return t, n, partial(y, q), q

    def fit_stack(data, f):
        t, n, y, q = data
        x = partial(n[:, None] * terms(t, f), q)
        b = np.linalg.lstsq(x, y, rcond=None)[0]
        return b, x, y

    b, _, _ = fit_stack(stacks(rows[:2]), F)
    held = []
    for row in rows[2:]:
        c, x, y = fit_stack(stacks([row]), F)
        held.append(
            [np.sum((y - x @ b) ** 2) / (y @ y), np.sum((y - x @ c) ** 2) / (y @ y)]
        )
    if verbose:
        print(
            "early ppt, phase, held-out residual fractions (locked/refitted)",
            prop(b),
            np.array(held).round(4),
        )
    data = stacks(rows)

    def cost(f):
        b, x, y = fit_stack(data, f)
        return np.sum((y - x @ b) ** 2) / np.sum(data[1] ** 2)

    dt = np.ptp(data[0])
    best = [
        minimize_scalar(
            cost,
            method="bounded",
            bounds=(F + (k - 0.5) / dt, F + (k + 0.5) / dt),
            options={"xatol": 1.0e-11},
        )
        for k in range(-4, 5)
    ]
    sols = np.array(sorted((s.fun, s.x) for s in best))
    if verbose:
        print("tess best local aliases, locked cost", sols[:3], cost(F))
    return rows, b, np.array(held), sols


def field(d):
    for i in range(3):
        t, m = d["phot"][:, 2 * i : 2 * i + 2].T
        sel = np.isfinite(m + t)
        for f in [sel, sel & (abs(m - np.nanmedian(m)) < 0.025)]:
            r = wave(t[f], -1000 * (m[f] - np.median(m[f])))
            print("G BR"[0 if i == 0 else i + 1], sum(f), r[:4].round(4))


def profiles(d, half=160, filtered=True, simulate=False):
    # All fluxes are on the barycentric wavelength grid. A common shift
    # has a negative derivative template. Remove that direction and local
    # continuum for each line at each epoch before testing residual shapes.
    keep = (d["rv"][:, 3] == 0) if filtered else np.ones(len(d["rv"]), bool)
    t = d["rv"][keep, 0]
    shifts = []
    residuals = []
    for line in CENTERS:
        u = (d["wave"] / line - 1) * 299792.458 - 20.376
        k = abs(u) < half
        v = u[k]
        y = d["flux"][keep][:, k].astype(float)
        temp = y.mean(0)
        a = np.c_[np.ones(len(v)), v / half, (v / half) ** 2, -np.gradient(temp, v)]
        if simulate:
            from scipy.interpolate import CubicSpline

            # Rigid translation of the mean, with the same scatter as real
            # spectra. Sign reversal by day scrambles existing stellar changes.
            g = groups(t[:, None])
            flips = np.random.default_rng(21547).choice([-1.0, 1.0], g.max() + 1)[g]
            shift = 0.9 * np.cos(2 * np.pi * (t * F - 0.14))
            y = (
                CubicSpline(v, temp)(v[None, :] - shift[:, None])
                + (y - temp) * flips[:, None]
            )
        b = (y - temp) @ np.linalg.pinv(a).T
        shifts.append(b[:, -1])
        r = (y - temp) - b @ a.T
        residuals.append(
            np.stack([np.interp(np.arange(-100, 101, 10), v, z) for z in r])
        )
    return t, np.array(shifts), np.array(residuals)


def distortion(d):
    for width, valid, sim in [
        (160, True, False),
        (110, True, False),
        (220, True, False),
        (160, False, False),
        (160, True, True),
    ]:
        t, sh, r = profiles(d, width, valid, sim)
        g = groups(t[:, None])
        x = terms(t)
        a = np.linalg.qr(x - x.mean(0))[0]
        rng = np.random.default_rng(5119)
        signs = rng.choice([-1.0, 1.0], (g.max() + 1, 8192))[g]

        # Cross-line covariance in the periodic component. Independent
        # wavelength noise does not contribute in expectation. Restore
        # day correlations by giving all wavelengths the same sign.
        def powers(eps, a=a, r=r):
            z = np.einsum(
                "tj,ltm,tb->lbjm", a, r - r.mean(1, keepdims=True), eps, optimize=True
            )
            return (
                np.sum(np.sum(z, 0) ** 2, axis=(1, 2)) - np.sum(z**2, axis=(0, 2, 3))
            ) / 6

        raw = powers(np.ones((len(t), 1)))[0]
        count = np.sum(powers(signs) >= raw)
        print(
            "width,valid,rigid injection,common-shape scrambles",
            width,
            valid,
            sim,
            count,
            np.array([wave(t, v)[:4] for v in sh]).round(3).tolist(),
        )
        if width == 160 and valid and not sim:
            result = count
    return result


def doppler(rv, p, e, ph, b, floor=0.43, include=True):
    # Orthographic completion of a two-axis projected Kepler ellipse.
    # The sky normal has two signs, so predict both RV curves.
    from search import PLX, partial, shape, size

    u = rv[rv[:, 3] == 0]
    t = u[:, 0]
    m = b.reshape(2, 2)
    eig, r = np.linalg.eigh(size(b) ** 2 * np.eye(2) - m @ m.T)
    assert abs(eig[0]) < 1.0e-8
    los = r[:, -1] * np.sqrt(max(eig[1], 0))
    xy = shape(t + 5197.5, p, e, ph)
    edot = 2 * np.pi / p / (1 - e * (xy[:, 0] + e))
    v = np.c_[-xy[:, 1] / np.sqrt(1 - e * e), np.sqrt(1 - e * e) * (xy[:, 0] + e)]
    k = (v @ los) * edot * 149597870.7 / 86400 / PLX
    a = np.c_[np.ones(len(t)), terms(t)]
    if include:
        a = np.c_[a, terms(t, 2 * F)]
    w = 1 / np.hypot(u[:, 2], floor)
    q = np.linalg.qr(a * w[:, None])[0]
    null = partial(u[:, 1] * w, q)
    pred = partial(k * w, q)
    return np.r_[
        np.linalg.norm(los)
        * 2
        * np.pi
        / p
        / np.sqrt(1 - e * e)
        * 149597870.7
        / 86400
        / PLX,
        null @ null,
        (null - pred) @ (null - pred),
        (null + pred) @ (null + pred),
    ]


def forecast_null(rows, b):
    """Held-out TESS check with full days and three-day groups.
    Score only the signed prediction fixed from the first two sectors.
    """
    results = []
    for t, v, x, n, *_ in rows[2:]:
        wt = np.sqrt(n)
        q = np.linalg.qr(x * wt[:, None])[0]
        signal = partial(wt * (terms(t) @ b), q)
        data = partial(wt * v, q)
        rng = np.random.default_rng(30050)
        counts = []
        for dt in (1, 3, 5):
            g = np.floor((t - t.min()) / dt).astype(int)
            basis = np.bincount(g, weights=data * signal)
            scores = rng.choice([-1, 1], (8192, len(basis))) @ basis
            counts.extend([len(basis), int(np.sum(scores >= basis.sum() - 1.0e-8))])
        results.append(counts)
    print("signed TESS projection, groups and ties or better /8192 (1,3,5 d)", results)
    return np.array(results)
