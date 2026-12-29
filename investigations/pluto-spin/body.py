from spin import *
from scipy.optimize import least_squares


def direction(ra, dec):
    a, b = np.deg2rad([ra, dec])
    return np.r_[np.cos(b) * np.cos(a), np.cos(b) * np.sin(a), np.sin(b)]


POLE = direction(132.993, -6.163)
NORM = np.array([direction(350, 42), direction(257, -24)])
BETA = np.arccos(NORM @ POLE)


def frame(m):
    p = unit(NORM[m] - np.cos(BETA[m]) * POLE)
    return np.stack([p, np.cross(POLE, p), POLE], axis=1)


AXES = np.array([[48 / 32, 30 / 32], [51 / 37, 21 / 37]])


def sight(d, m):
    return unit(d[:, 8:11] + d[:, 11:14]) @ frame(m)


def coord(v, t, tilt, angle, pre):
    th = angle + 2 * np.pi * pre * t / 365.25
    a = np.cos(th)
    b = np.sin(th)
    x = v[:, 0] * a + v[:, 1] * b
    y = v[:, 1] * a - v[:, 0] * b
    return (
        x * np.cos(tilt) - v[:, 2] * np.sin(tilt),
        y,
        x * np.sin(tilt) + v[:, 2] * np.cos(tilt),
    )


def project(v, t, p):
    # Parameters are spin period in the frame of the pole, initial orientation
    # in half-turns, cone tilt and azimuth (radians), cone cycles/year, a/b and c/b.
    period, phase, beta, angle, pre, a, c = p
    x, y, z = coord(v, t, beta, angle, pre)
    phi = np.pi * (2 * t / period + phase)
    u = np.cos(phi) * x + np.sin(phi) * y
    A = 1 + z * z * (1 / c**2 - 1) - u * u * (1 - 1 / a**2)
    return -1.25 * np.log10(np.maximum(A, 1e-8))


def prepare(m, d, season=False, minimum=0.05):
    t = d[:, 0] - T0
    X = X0(d, season)
    w = 1 / np.maximum(minimum, d[:, 5])
    Q = X * w[:, None]
    Z = np.eye(len(t)) - Q @ np.linalg.pinv(Q)
    v = sight(d, m)
    r = Z @ (w * d[:, 1])
    return t, w, X, Z, v, r


def coarse(m, d, free=True, season=False):
    t, w, X, Z, v, r = prepare(m, d, season)
    a, c = AXES[m]
    freq = np.arange(2 / REF[m] / 1.03, 2 / REF[m] / 0.97, 1.0 / (6 * np.ptp(t)))
    wave = np.exp(2j * np.pi * t[:, None] * freq)
    # Approximate logarithmic area by the first Fourier term for seeding.
    # Rank each frequency and pole by residual power at four phase quadratures.
    grid = np.array(
        [
            [beta, lon, pre]
            for beta in (BETA[m] + np.deg2rad([-15, 0, 15]))
            for lon in np.deg2rad([-18, 0, 18])
            for pre in (np.arange(-0.6, 0.601, 0.01) if free else [0.0])
        ]
    )
    x, y, z = coord(v, t, *grid.T[:, :, None])
    base = 1 + z * z * (1 / c**2 - 1) - 0.5 * (1 - z * z) * (1 - 1 / a**2)
    mag = -1.25 * np.log10(base)
    amp = 0.625 / np.log(10) * (1 - 1 / a**2) * (x - 1j * y) ** 2 / base
    e = r - (mag * w) @ Z
    corr = (amp * w * e) @ wave
    score = (e * e + 0.5 * abs(amp * w) ** 2).sum(1)[:, None] - 2 * np.abs(corr)
    # Consider many nonidentical time aliases, not just the absolute minimum.
    idx = score.argmin(axis=0)
    best = score.min(0)
    loc = find_peaks(-best, distance=3)[0]
    ks = loc[np.argsort(best[loc])[:32]]
    pairs = [(idx[k], k) for k in ks]
    for ip in np.unique(grid[:, 2]):
        z = np.where(grid[:, 2] == ip)[0]
        ij = np.unravel_index(np.argmin(score[z]), score[z].shape)
        pairs.append((z[ij[0]], ij[1]))
    return [
        np.r_[2 / freq[k], -np.angle(corr[i, k]) / (2 * np.pi), grid[i], a, c]
        for i, k in sorted(set(pairs), key=lambda ik: score[ik])
    ]


def local(m, d, seeds, free=True, season=False, minimum=0.05):
    t, w, X, Z, v, r = prepare(m, d, season, minimum)

    def cost(p):
        return r - Z @ (project(v, t, p) * w)

    lo = np.r_[REF[m] * 0.97, -5, BETA[m] - 0.40, -0.55, -0.65, 1.15, 0.5]
    hi = np.r_[REF[m] * 1.03, 5, BETA[m] + 0.40, 0.55, 0.65, 1.9, 1.0]
    ix = np.array([0, 1, 2, 3, 4, 5, 6] if free else [0, 1, 2, 3, 5, 6])

    def unpack(x):
        p = np.zeros(7)
        p[ix] = x
        return p

    results = []
    for seed in seeds:
        fit = least_squares(
            lambda u: cost(unpack(u)),
            np.clip(seed[ix], lo[ix], hi[ix]),
            bounds=(lo[ix], hi[ix]),
            x_scale="jac",
            max_nfev=150,
            ftol=1.0e-8,
        )
        p = unpack(fit.x)
        a = project(v, t, p)
        cf = np.linalg.lstsq(X * w[:, None], (d[:, 1] - a) * w, rcond=None)[0]
        if fit.success:
            results.append(np.r_[2 * fit.cost, p, cf])
    a = np.array(sorted(results, key=lambda x: x[0]))
    return a


def calculate(m, d, free, season=False):
    a = local(m, d, coarse(m, d, free, season), free, season)
    ix = np.unique(np.round(a[:, 0], 2), return_index=True)[1]
    return a[np.sort(ix)]
