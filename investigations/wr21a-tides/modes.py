"""Orbit harmonic fits in parts per thousand with one vote per TESS sector."""

import numpy as np
from scipy.ndimage import median_filter
from scipy.optimize import least_squares

P = 31.67855
T = 2322.989
N = np.array([5, 7, 9, 14, 17, 18, 25, 27, 33, 54])
FREE = np.array(
    [
        0.15687,
        0.22069,
        0.28837,
        0.43909,
        0.52829,
        0.56828,
        0.79052,
        0.85512,
        1.04199,
        1.71025,
        0.27991,
    ]
)
DATES = np.array([1562.7056, 1594.3801, 2291.3130, 2322.9868])


def basis(t, f):
    a = 2 * np.pi * np.asarray(t)[:, None] * np.atleast_1d(f)
    return np.stack((np.cos(a), np.sin(a)), axis=-1)


def project(t, y, f, x):
    h = basis(t, f)
    q = np.linalg.qr(x, mode="reduced")[0]
    u = h.reshape(len(t), -1)
    v = (u - q @ (q.T @ u)).reshape(h.shape)
    r = y - q @ (q.T @ y)
    g = np.einsum("kij,kil->ijl", v, v) / len(t)
    b = np.einsum("kij,k->ij", v, r) / len(t)
    return g, b, r, v


def solve(g, b):
    return np.linalg.solve(g, b[..., None])[..., 0]


def benchmark(m):
    gs = []
    bs = []
    for q in range(8, 12):
        t, y = m[f"K{q}"]
        p = 87.4549
        ok = abs((t / p + 0.5) % 1 - 0.5) > 0.06
        t, y = t[ok], y[ok]
        g, b, _, _ = project(
            t,
            y,
            np.arange(4, 301) / p,
            np.polynomial.legendre.legvander((t - t.mean()) / 45, 2),
        )
        gs.append(g)
        bs.append(b)
    a = solve(np.mean(gs, 0), np.mean(bs, 0))
    return np.linalg.norm(a, axis=-1)


def eclipse(t, y, seed=None, half=0.65):
    if seed is None:
        seed = t[np.argmin(median_filter(y, 7))]
    use = abs(t - seed) < half
    x, z = t[use] - seed, y[use]
    if len(z) < 25 or x.min() > -0.37 or x.max() < 0.37:
        return np.full(6, np.nan)

    def residual(par):
        base, slope, d, mid, sig = par
        return z - base - slope * x + d * np.exp(-0.5 * ((x - mid) / sig) ** 2)

    res = least_squares(
        residual,
        [np.median(z), 0, 50, 0, 0.15],
        bounds=([-150, -100, 0, -0.2, 0.05], [150, 100, 200, 0.2, 0.35]),
        loss="soft_l1",
        f_scale=2,
    )
    assert res.success
    base, slope, d, mid, sig = res.x
    return np.array([mid + seed, d, sig * 2.35482, base, slope, np.std(res.fun)])


def design(t, series, degree, sky):
    x = np.polynomial.legendre.legvander((t - t.mean()) / 14, degree)
    if sky:
        x = np.column_stack((x, series[5 : 5 + sky].T))
    return x


def one(data, f=N / P, ap=1, mask=0.06, degree=2, sky=0):
    dt = data[0] - T
    ok = abs((dt / P + 0.5) % 1 - 0.5) > mask
    x = design(dt, data, degree, sky)
    return project(dt[ok], data[ap, ok], f, x[ok])


def stack(series, f=N / P, **options):
    out = [one(a, f=f, **options) for a in series]
    return np.stack([r[0] for r in out]), np.stack([r[1] for r in out])


def train(series, f=N / P, **options):
    g, b = stack(series, f, **options)
    return solve(g.mean(0), b.mean(0))


def dot(a, b):
    return np.sum(a * b, axis=-1)


def metric(g, x):
    return np.einsum("...ij,...j->...i", g, x)


def polar(z):
    # Phase of maximum cosine, relative to eclipse, modulo 1.
    return np.hypot(z[..., 0], z[..., 1]), np.arctan2(z[..., 1], z[..., 0]) / (
        2 * np.pi
    )


def gain(g, b, w):
    return dot(w, 2 * b - metric(g, w))


def score(w, g, b):
    strength = dot(w, metric(g, w))
    projection = dot(w, b)
    return (
        projection.sum(0) / strength.sum(0),
        gain(g, b, w).mean(0),
        (projection > 0).sum(0),
    )


def turns(x, phi):
    c, s = np.cos(2 * np.pi * phi), np.sin(2 * np.pi * phi)
    return np.stack(
        [x[..., 0] * c - x[..., 1] * s, x[..., 0] * s + x[..., 1] * c], axis=-1
    )


def scramble(w, b, groups=(0, 1, 2, 3), count=32768, full=False):
    # Rotate the measured correlations together across all harmonics of each block.
    # Variance includes the actual coherent and incoherent power in the reserve.
    group = np.asarray(groups)
    u = dot(b, w)
    v = dot(b, turns(w, 0.25))
    ui = np.array([u[group == z].sum(0) for z in np.unique(group)])
    vi = np.array([v[group == z].sum(0) for z in np.unique(group)])
    sigma = np.sqrt(0.5 * np.sum(ui**2 + vi**2, axis=0))
    phase = np.random.default_rng(7199).random((count, len(ui), 1)) * N
    null = (
        np.sum(np.cos(2 * np.pi * phase) * ui + np.sin(2 * np.pi * phase) * vi, axis=1)
        / sigma
    )
    obs = u.sum(0) / sigma
    out = obs, (null >= obs).sum(0), (null.max(1)[:, None] >= obs).sum(0)
    return (*out, null) if full else out


def forecasts(early, late, **opts):
    w = train(early, **opts)
    g, b = stack(late, **opts)
    ng, nb = stack(late, f=FREE, **opts)
    numer = gain(ng, nb, train(early, f=FREE, **opts)).mean(0)
    # Two printed peaks compete with n=9. Keep the stronger forecast.
    numer[2] = max(numer[2], numer[-1])
    scale, improvement, pos = score(w, g, b)
    z, local, family = scramble(w, b)
    _, block, adjusted = scramble(w, b, (0, 0, 1, 2))
    return np.array(
        [
            N,
            *polar(w),
            *polar(solve(g.mean(0), b.mean(0))),
            scale,
            improvement,
            numer[:-1],
            pos,
            z,
            local,
            family,
            block,
            adjusted,
        ]
    ).T


def bump(a, phase=0.33, ap=1):
    t = (a[0] - T) / P
    u = (t - phase + 0.5) % 1 - 0.5
    bins = (abs(u) < 0.01, (u < -0.02) & (u > -0.04), (u > 0.02) & (u < 0.04))
    if min(v.sum() for v in bins) < 12:
        return np.nan
    peak, l, r = (np.mean(a[ap, v]) for v in bins)
    return peak - 0.5 * (l + r)


def compound(w, b, groups=(0, 1, 2, 3)):
    z, _, _, null = scramble(w, b, groups, full=True)
    return [
        (float(z[ix].sum()), int((null[:, ix].sum(1) >= z[ix].sum()).sum()))
        for ix in [list(range(len(N))), [7, 9]]
    ]


def completeness(early, late, ntrial=256, transients=False):
    """Screen fixed predictions on shifted reserve residuals and injected signals."""
    rng = np.random.default_rng(1771)
    w = train(early)
    alt = train(early, f=FREE)
    # Use one rival for each clock except 9, which must also beat the second peak.
    f = np.r_[N / P, FREE]
    g = []
    noise = []
    transfer = []
    flare_rng = np.random.default_rng(863)
    for a in late:
        gram, b, r, v = one(a, f)
        g.append(gram)
        # Roll whole ordered out-of-eclipse residual sequences before adding a
        # sinusoid in the true windows. This preserves most short-lag variability,
        # including any ringing, but stitches across gaps.
        R = np.stack([np.roll(r, j) for j in rng.integers(len(r), size=ntrial)])
        if transients:
            t = a[0] - T
            t = t[abs((t / P + 0.5) % 1 - 0.5) > 0.06]
            centers = flare_rng.choice(t, (ntrial, 1))
            R += 20 * np.exp(-0.5 * ((t - centers) / 0.17) ** 2)
        noise.append((R @ v.reshape(len(r), -1) / len(r)).reshape(ntrial, len(f), 2))
        transfer.append(
            (v.reshape(len(r), -1).T @ v.reshape(len(r), -1) / len(r)).reshape(
                len(f), 2, len(f), 2
            )
        )
    noise = np.stack(noise, axis=1)
    transfer = np.stack(transfer)
    g = np.stack(g)
    theta = 2 * np.pi * rng.random((4096, 4, 1)) * N
    phasors = np.concatenate([np.cos(theta), np.sin(theta)], axis=1)
    output = []
    for j, n in enumerate(N):
        for src in [j] if transients else [j, j + 10]:
            unit = (w[j] if j == src else alt[j]) / np.linalg.norm(
                w[j] if j == src else alt[j]
            )
            response = transfer[:, :, :, src, :] @ unit
            for amp in [0] if transients else ([0, 1, 2, 4] if src == j else [1, 2, 4]):
                b = noise + amp * response[None, :, :, :]
                u = dot(w, b[:, :, :10])
                v = dot(turns(w, 0.25), b[:, :, :10])
                sd = np.sqrt(np.sum(u**2 + v**2, axis=1) / 2)
                observed = u.sum(1)[:, j] / sd[:, j]
                coeff = np.concatenate([u, v], axis=1) / sd[:, None, :]
                if n == 7:
                    sims = coeff[:, :, j] @ phasors[:, :, j].T
                else:
                    sims = np.maximum.reduce(
                        [coeff[:, :, k] @ phasors[:, :, k].T for k in range(10)]
                    )
                gain1 = gain(g[:, j], b[:, :, j], w[j]).mean(1)
                gain2 = gain(g[:, j + 10], b[:, :, j + 10], alt[j]).mean(1)
                if n == 9:
                    gain2 = np.maximum(
                        gain2, gain(g[:, -1], b[:, :, -1], alt[-1]).mean(1)
                    )
                p = np.mean(sims >= observed[:, None], axis=1)
                ok = (
                    (gain1 > 0)
                    & (gain1 > gain2)
                    & ((u[:, :, j] > 0).sum(1) >= 3)
                    & (p <= (0.01 if n == 7 else 0.05))
                )
                output.append([int(n), int(src != j), amp, int(ok.sum())])
    return np.array(output)
