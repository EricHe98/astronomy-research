"""Retrospective speed test for *stellar motion alone*. This does not constrain
a moving light centroid caused by changing flux ratios or scattering.

Lambert’s theorem: for chord c, semiperimeter s >= c, gravitational
parameter mu, a short parabolic arc takes sqrt(2/mu)/3 times
[s^(3/2) - (s-c)^(3/2)] >= sqrt(2/mu)/3 c^(3/2). Ellipses are slower.
Projecting a chord of the primary onto any unit sky direction therefore
gives |delta| <= L |dt|^(2/3), with L^3 D^3 = 18 pi^2 M2^3/(M1+M2)^2
in mas, kpc, yr, solar masses. Eight axes only relax this necessary bound.
"""

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix, vstack

from halo import design


def reflex_bound(x, margin=2.0, keep=None, extra=None, n=8, kpc=1.4):
    H, sky, y = design(x)
    # Also let every gate have a distinct constant offset, including gate 0.
    H = np.c_[H, *[x[:, 16] == k for k in np.unique(x[:, 16])]]
    if extra is not None:
        H = np.c_[H, extra]
    if keep is not None:
        H, sky, y, x = (a[keep] for a in (H, sky, y, x))
    N, h = H.shape
    # Measured along-scan residuals permit arbitrary simultaneous excursions.
    m = h + 2 * N + 1
    A = np.zeros((N, m))
    A[:, :h] = H
    rows = np.arange(N)
    A[rows, h + 2 * rows] = sky[:, 0]
    A[rows, h + 2 * rows + 1] = sky[:, 1]
    err = np.maximum(margin, 3 * x[:, 4])
    # Each crossing has its own 2D displacement; impose no phase or orbit shape.
    i, j = np.triu_indices(N, 1)
    a = np.arange(2 * n) * np.pi / n
    u = np.tile(np.c_[np.cos(a), np.sin(a)], (len(i), 1))
    dt = np.abs((x[j, 0] - x[i, 0]) / 365.25) ** (2 / 3)
    r, s = h + 2 * np.repeat([i, j], 2 * n, axis=1)
    coeff = np.c_[u, -u, -np.repeat(dt, 2 * n)]
    cols = np.c_[r, r + 1, s, s + 1, np.full(len(r), m - 1)]
    C = coo_matrix(
        (coeff.ravel(), (np.repeat(np.arange(len(r)), 5), cols.ravel())),
        shape=(len(r), m),
    )
    # First position is arbitrary since the sky origins in H are free.
    bounds = [(None, None)] * h + [(0, 0)] * 2 + [(None, None)] * (2 * N - 2) + [(0, None)]
    f = np.zeros(m)
    f[-1] = 1.0
    lhs = vstack((A, -A, C)).tocsr()
    rhs = np.r_[y + err, -y + err, np.zeros(len(r))]
    result = linprog(f, A_ub=lhs, b_ub=rhs, bounds=bounds, method="highs")
    assert result.success, result.message
    # Verify primal feasibility and the signed dual lower-bound certificate.
    dual = result.ineqlin.marginals
    assert (lhs @ result.x - rhs).max() < 1e-5 and dual.max() < 1e-7
    sens = lhs.T @ dual - f
    sens[h : h + 2] = 0.0
    assert np.max(abs(sens[:-1])) < 1e-6 and sens[-1] < 1e-6
    assert abs(dual @ rhs - result.fun) < 1e-5
    if result.fun > 1e-6:
        # Second calculation. Retain only the indices of tight inequalities
        # supported by the LP dual and solve their balance equations directly.
        # Positive weights q with q^T lhs = -f^T give f^T x >= -q^T rhs for
        # every feasible x, without assuming any parametrization of the orbit.
        ii = np.flatnonzero(dual < -1e-10)
        rows = lhs[ii].toarray()
        q = np.linalg.lstsq(rows.T, -f, rcond=None)[0]
        assert min(q) >= -1e-9 and np.max(abs(q @ rows + f)) < 1e-7
        assert abs(-q @ rhs[ii] - result.fun) < 1e-6
    return (kpc * result.fun) ** 3 / (18 * np.pi**2)


def nuisance(db, x, rows=False):
    # As the free offsets in halo.detector_checks, but also allow nonlinear
    # brightness and class-dependent color residuals in the same fit.
    idx, cls, row = db["images"][:, :3].T.astype(int)
    c = np.zeros((len(x), 2))
    c[idx] = cls[:, None] == [1, 2]
    field = x[:, 17, None]
    gate = x[:, 16, None] == np.unique(x[:, 16])
    color = design(x)[0][:, 5, None]
    extra = np.c_[
        gate,
        gate * field,
        c,
        c * field,
        c * color,
        x[:, 11],
        10 ** (0.4 * (x[:, 11] - 12)),
    ]
    if rows:
        d = np.zeros((len(x), 7))
        d[idx] = row[:, None] == np.arange(1, 8)
        extra = np.c_[extra, d]
    return extra


# (DR3/DR4 source, distance in kpc, component masses in solar masses).
# Martinache+ 2009; Benedict+ 2001; El-Badry+ 2023.
SPEED_CONTROLS = {
    "gj164": ("274936731203012736", 1 / 72, 0.257, 0.086),
    "gj748": ("4268226078065241600", 1 / 98, 0.379, 0.192),
    "bh1": ("4373465352415301632", 0.480, 0.93, 9.62),
}


def control_data():
    from obtain import data
    from crossings import reduce

    return {
        key: reduce(data([sid]), data([sid], "EPOCH_PHOTOMETRY"))
        for key, (sid, *_) in SPEED_CONTROLS.items()
    }


def speed_checks(db, x):
    from crossings import combine
    from halo import photofit

    epoch = abs(x[:, 0] - 57332.60) < 1
    assert epoch.sum() == 4
    cases = [
        dict(),
        dict(margin=3.0),
        dict(keep=~epoch),
        dict(keep=np.arange(len(x)) != 26),
        dict(keep=x[:, 11] < 13.45),
    ]
    for add in (False, True):
        extra = nuisance(db, x, add)
        h0 = photofit(x, "zero", extra=extra)[1]
        (north, east), h1, *_ = photofit(x, extra=extra)
        print(
            "Detector terms with row",
            add,
            "chi zero, sky, east µas",
            h0,
            h1,
            east * 1e3,
        )
        if add:
            np.testing.assert_allclose([h0, h1, east * 1e3], [973.221, 100.783, 16.117], atol=0.001)
        cases.append(dict(extra=extra))
    floors = [reflex_bound(x, **kw) for kw in cases]
    print(
        "Effective mass, 1.4 kpc (nominal, 3 mas, lost Nov, omit #26, omit faintest, detector, +row)",
        floors,
    )
    np.testing.assert_allclose(
        floors, [15.0064, 5.2219, 0.7839, 14.8287, 4.3515, 6.3051, 3.0519], atol=0.001
    )
    from halo import RCB

    used = combine(db[RCB], accepted=True, floor=0.5)
    assert len(used) == 113
    assert x[epoch, 6].sum() == 35 and x[epoch, 10].sum() == 0
    assert not x[epoch, 18:20].any()
    np.testing.assert_allclose(used[:, 0], x[~epoch, 0], atol=1e-6, rtol=0)
    agis = reflex_bound(used)
    print(
        "Only Gaia solution readings, effective mass and east coefficient (µas)",
        agis,
        1000 * photofit(used)[0][1],
    )
    assert abs(agis - 0.77452) < 0.001
    for name, (sid, dist, m1, m2) in SPEED_CONTROLS.items():
        z = combine(db[name], floor=0.5)
        stable = (z[:, 18:20].sum(1) == 0).sum()
        floor = reflex_bound(z, kpc=dist)
        print(name, len(z), stable, floor, m2**3 / (m1 + m2) ** 2)
        assert floor <= m2**3 / (m1 + m2) ** 2


def critical_date(db, x):
    """Columns target row, control star, match, raw and corrected mas.
    All match gate and FoV. Levels 1 and 2 also match window class and then CCD row.
    """
    # Temporarily remove this date from ordinary five-parameter field fits.
    a, stamps, main = db["ref_ast"], db["ref"], db["images"]
    out = []
    for j in range(len(db["ref_ids"])):
        t, theta, pf, raw, e, y, gate, field = a[a[:, 0] == j, 1:].T
        off = abs(t - 57332.6) > 1.0
        ang = np.radians(theta)
        dirs = np.c_[np.cos(ang), np.sin(ang)]
        H = np.c_[dirs, dirs * ((t[:, None] - 57936.875) / 365.25), pf]
        beta = np.linalg.lstsq(
            H[off] / e[off, None], np.c_[raw, y][off] / e[off, None], rcond=None
        )[0]
        delta = np.c_[raw, y] - H @ beta
        for k in range(24, 28):
            same = (abs(t - x[k, 0]) < 0.002) & (field == x[k, 17]) & (gate == x[k, 16])
            cls, row = main[main[:, 0] == k, 1:3][0]
            for m in np.where(same)[0]:
                z = stamps[
                    (stamps[:, 0] == j)
                    & (abs(stamps[:, 1] - t[m]) < 0.0005)
                    & (stamps[:, 3] == field[m])
                ]
                assert len(z) <= 1
                c = (
                    0
                    if not len(z)
                    else (2 if np.all(z[0, [2, 4]] == [cls, row]) else int(z[0, 2] == cls))
                )
                out.append([k, j, c, *delta[m]])
    return np.array(out)


# 2009 WFPC2 check on one steady point source (mas and CCD counts).


# 0-based PC1 pixel centres used in hubble.observations. The paired images
# 1/2 (F555W), 3/4 (F814W) have the same nominal WCS in each passband.
CENTRES = [
    (269, 276),
    (249, 351),
    (270, 276),
    (249, 351),
    (254, 353),
    (254, 353),
    (256, 358),
    (256, 358),
    (251, 356),
]
Y, X = np.mgrid[-16:17, -16:17]


def tiles(folder):
    """Use the same nine public calibrated c0m/c1m files as hubble.py."""
    from astropy.io import fits

    out = []
    for i, (x, y) in enumerate(CENTRES, 1):
        s = np.s_[y - 16 : y + 17, x - 16 : x + 17]

        def read(tag):
            return fits.getdata(folder / f"ubc8010{i}m_{tag}.fits", 1)[s]

        a, q = read("c0m").astype(float), read("c1m")
        assert a.shape == (33, 33) and not (q[13:20, 13:20] & 8).any()
        a -= np.median(a[(X**2 + Y**2 > 121) & (q == 0)])
        for j, k in zip(*np.where((q != 0) & (X**2 + Y**2 < 100))):
            a[j, k] = np.median(a[[j - 1, j + 1, j, j], [k, k, k - 1, k + 1]])
        out.append(a)
    return np.array(out, dtype="f4")


def center(a, radius):
    u = v = 0.0
    for _ in range(10):
        w = a * np.clip(radius + 0.5 - np.hypot(X - u, Y - v), 0, 1)
        u, v = np.sum(w * X) / w.sum(), np.sum(w * Y) / w.sum()
    return np.array([u, v])


# F555W / F814W Jacobians differ by <0.1%. At R CrB 1 px ≈ 45.45 mas.
AXES = np.array([[11.725, -43.916], [-43.922, -11.708]])


def surface(p, radius, pitch=2.0):
    # N/E offsets from measured 10-pixel centroid. Sum all light in aperture.
    n, e = np.mgrid[-420:421:pitch, -120:421:pitch].reshape(2, -1)
    dx, dy = (np.c_[e, n] @ np.linalg.inv(AXES)).T
    u, v = center(p, 10)
    use = np.hypot(X - u, Y - v) <= 14
    f = np.empty(len(dx))
    # Upper envelope also covers aperture positions between grid points.
    # Inflate the radius for positive pixels and ignore negative pixels.
    reach = radius + pitch / (np.sqrt(2) * 45.3)
    for start in range(0, len(dx), 500):
        sl = slice(start, start + 500)
        d = np.hypot(X[use] - u - dx[sl, None], Y[use] - v - dy[sl, None])
        f[sl] = np.clip(reach + 0.5 - d, 0, 1) @ np.maximum(0, p[use].astype(float))
    # A counting allowance only, not a joint confidence bound. Gain 7
    # electrons/DN, observed short-frame sky scatter about 1 DN per pixel.
    f += 3 * np.sqrt(np.maximum(0, f) / 7 + np.pi * reach**2)
    a = np.maximum(0.0, np.abs(np.arctan2(n, e)) - np.deg2rad(20))
    r = np.hypot(e, n)

    def brightest(rho, margin):
        # Distance from a ±20° circular arc. Grant each band its own maximum,
        # plus the full 7.5 y Lambert chord for 2 solar masses at 1.4 kpc.
        motion = (18 * np.pi**2 * 2 * 7.5**2) ** (1 / 3) / 1.4
        d = np.sqrt((r - rho) ** 2 + 2 * r * rho * (1 - np.cos(a)))
        return f[d <= margin + motion + pitch / np.sqrt(2)].max()

    return brightest


def aperture_limits(p, hst, band, g0, pitch=2.0):
    """Per-radius caps on b in microarcseconds at each listed separation."""
    h = hst[(hst[:, 2] == 10) & (hst[:, 3] == 1)]
    np.testing.assert_array_equal(h[:, 0], np.arange(1, 10))
    refs = [[1, 5, 7, 8], [3, 4, 6]]
    results = []
    for aperture in [1.5, 2.5]:

        def fraction(k):
            u, v = center(p[k], 3)
            return (p[k] * np.clip(aperture + 0.5 - np.hypot(X - u, Y - v), 0, 1)).sum() / h[k, 8]

        ee = np.array([min(map(fraction, ids)) for ids in refs])
        print("Minimum PSF fractions relative to 10 pixels", aperture, ee)
        apertures = [surface(p[k], aperture, pitch) for k in (0, 2)]
        scale = h[[0, 2], 5] / h[[0, 2], 4] / ee
        for rho in (61.5, 71.0, 100.0, 120.0, 191.0):
            line = []
            for margin in (25, 45, 65, 85):
                flux = scale * np.array([a(rho, margin) for a in apertures])
                # Both bands must accommodate the same T, as in halo.hubble.
                frac = np.max(np.min(flux * band[:, 1:], axis=1)) / 10 ** (-0.4 * g0)
                line.append(1000 * rho * frac)
            results.append([aperture, rho, *line])
    return np.array(results)


# Nominal LP support only. The weights are solved independently below.
EDGES = [
    (2, 4, 9),
    (2, 26, 12),
    (4, 26, 12),
    (4, 26, 13),
    (4, 28, 13),
    (8, 9, 9),
    (8, 26, 12),
    (9, 26, 12),
    (9, 26, 13),
    (10, 26, 12),
    (10, 26, 13),
    (28, 30, 7),
    (28, 32, 7),
    (28, 33, 7),
    (28, 46, 5),
    (28, 48, 4),
    (28, 55, 5),
    (30, 48, 4),
    (32, 48, 3),
    (32, 48, 4),
    (33, 48, 3),
    (46, 48, 2),
    (48, 55, 8),
    (55, 60, 14),
    (55, 60, 15),
]


def certificate(x, kpc=1.4, margin=2.0):
    H, sky, y = design(x)
    H = np.c_[H, x[:, 16, None] == np.unique(x[:, 16])]
    i, j, a = np.array(EDGES).T
    ids, m = np.unique(np.r_[i, j]), len(i)
    k = len(ids)
    D = np.zeros((2 * len(x), m))
    u = np.c_[np.cos(a * np.pi / 8), np.sin(a * np.pi / 8)]
    for idx, sign in [(i, 1), (j, -1)]:
        D[2 * idx, np.arange(m)] = sign * u[:, 0]
        D[2 * idx + 1, np.arange(m)] = sign * u[:, 1]
    B = np.zeros((len(x), 2 * len(x)))
    B[np.arange(len(x))[:, None], 2 * np.arange(len(x))[:, None] + [0, 1]] = sky
    t = (np.abs(x[i, 0] - x[j, 0]) / 365.25) ** (2 / 3)
    # w annihilates nuisance columns. Its sky projection is a normalized,
    # non-negative linear combination v of the selected chord inequalities.
    A = np.block(
        [[H[ids].T, np.zeros((H.shape[1], m))], [B[ids].T, -D], [np.zeros((1, k)), t[None, :]]]
    )
    sol = np.linalg.lstsq(A, np.eye(len(A))[:, -1], rcond=None)[0]
    w, v = sol[:k], sol[k:]
    assert np.min(v) > 0 and abs(v @ t - 1) < 1e-10
    assert np.max(abs(w @ H[ids])) < 1e-10 and np.max(abs(w @ B[ids] - D @ v)) < 1e-10
    err = np.maximum(margin, 3 * x[ids, 4])
    slope = max(0.0, w @ y[ids] - np.abs(w) @ err)
    return (slope * kpc) ** 3 / (18 * np.pi**2)
