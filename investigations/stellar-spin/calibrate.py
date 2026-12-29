"""Calibration, including null trials in the real two early sampling windows."""

import numpy as np

from clockfit import BROAD, MIN, SHARP, P, align, correction, fit, harm, jack, search

FUTURE = 4360.0
FLOOR = np.array([0.6, 2.4])


def curvature(t, **params):
    t = np.asarray(t)
    s = (t[2] - t[0]) / (t[1] - t[0])
    return np.array([s - 1, -s, 1.0]) @ correction(t, **params) * MIN


def shifted_trial(f, phases, depth, width, shift, rng, change):
    # Twelve independent absorption features, not shifted copies of the fitted harmonics.
    # Each column is a different injected sky. Use the real observing times.
    t = f.phase[f.ok]
    m = len(shift)
    phi = (t[:, None] + shift / MIN) % 1
    y = 8400 * np.cos(2 * np.pi * phi) + 2200 * np.sin(4 * np.pi * phi + 0.5)
    for a, b, c in zip(phases, depth, width):
        center = a + change * rng.normal(0, 1.5 / MIN, m)
        amp = b * (1 + change * rng.normal(0, 0.05, m))
        v = ((phi - center + 0.5) % 1 - 0.5) / c
        y -= amp * np.exp(-0.5 * v**2)
    # Wild residual blocks, plus the original fitted smooth background.
    mark = np.floor(t - t.min()).astype(int)
    y += f.resid[f.ok, None] * rng.choice([-1.0, 1.0], (mark.max() + 1, m))[mark]
    x = f.x[f.ok]
    y += (x[:, 60:] @ f.beta[60:])[:, None]
    beta = np.linalg.solve(x.T @ x, x.T @ y)
    return harm(beta).T


def inject(f, g, N=128):
    rng = np.random.default_rng(37776)
    # The template varies across trials but is common across dates before perturbation.
    dt = [f.time.mean(), g.time.mean(), FUTURE]
    r = (dt[2] - dt[0]) / (dt[1] - dt[0])
    pred = curvature(dt)
    out = []
    for change in (0, 1):
        rows = []
        for _ in range(N // 16):
            start = rng.uniform(-0.5, 0.5, 16)
            peaks = (
                np.arange(12)[:, None] / 12
                + start
                + rng.uniform(-0.022, 0.022, (12, 16))
            )
            depth = rng.uniform(1300, 3700, (12, 16))
            width = rng.uniform(0.011, 0.025, (12, 16))
            offset = rng.uniform(-85, 85, 16)

            def trial(v, s, peaks=peaks, depth=depth, width=width, change=change):
                return shifted_trial(v, peaks, depth, width, s, rng, change)

            # Simulated third visit uses 6's window and independent block signs.
            a = trial(f, offset * 0)
            b = trial(g, offset)
            c = trial(f, offset * r)
            d = trial(f, offset * r + pred)
            for i, x in enumerate(a):
                y = align(x, b[i])
                rows.append(
                    [y - offset[i], align(x, c[i]) - r * y, align(x, d[i]) - r * y]
                )
        v = np.array(rows)
        out.append(v)
    return np.array(out)


def summary_sim(a, err):
    for v in a:
        print(
            "injected offset error, null, acceleration 5/50/95 percentiles",
            np.percentile(v, [5, 50, 95], axis=0).round(4),
        )
        print(
            "RMS errors", np.sqrt(np.mean((v - [0, 0, err[0]]) ** 2, axis=0)).round(4)
        )
        for j in (1, 2):
            passed = (v[:, j] > 3 * err[1]) & (abs(v[:, j] - err[0]) < 2 * err[2])
            print("clock gate", j, int(passed.sum()), "/", len(v))


def random_patterns(a, b, n=16384):
    # Look over all lags and preserve the exact amplitude spectrum.
    k = np.arange(5, 26)
    rng = np.random.default_rng(616)
    norm = np.linalg.norm(a[k - 1]) * np.linalg.norm(b[k - 1])
    assert n % 128 == 0
    # Apply the same lag grid to measured and randomized harmonic phases.
    ref = (
        np.fft.fft(np.pad(a[k - 1].conj() * b[k - 1], (5, 0)), n=2048).real.max() / norm
    )
    maxima = []
    for i in range(n // 128):
        z = (a[k - 1].conj() * b[k - 1]) * np.exp(
            2j * np.pi * rng.random((128, len(k)))
        )
        val = np.fft.fft(np.pad(z, [(0, 0), (5, 0)]), n=2048).real.max(1) / norm
        maxima.extend(val)
    return np.array([ref, max(maxima), sum(np.asarray(maxima) >= ref), n])


def shifts(a, b):
    return np.array([align(a, b, band) for band in (SHARP, BROAD, (5, 10), (11, 25))])


def calibration(data):
    for k in ["B6", "B32", "H6", "H98"]:
        p = search(data[k])
        print(k, "period, power", p.round(5))
        period = P if k.startswith("H") else 1.19084
        assert abs(p[0, 0] / period - 1) < 0.005
    f, g = [fit(data[k]) for k in ("H6", "H98")]
    for k, v in zip(["H6", "H98"], [f, g]):
        a, b = [fit(d) for d in np.array_split(data[k], 2)]
        print(k, "half", align(a.z, b.z, full=True))
        assert align(a.z, b.z, full=True)[1] > 0.98
        print("intervals")
        for d in np.split(data[k], np.flatnonzero(np.diff(data[k][:, 0]) > 0.3) + 1):
            print(round(d[:, 0].mean(), 3), len(d), shifts(v.z, fit(d).z).round(3))
        for band in [SHARP, BROAD]:
            print(k, band, jack(v, f.z, band).round(4))
    print("patterns", random_patterns(f.z, g.z))
    print("alignment", shifts(f.z, g.z))
    a = inject(f, g)
    t = np.array([f.time.mean(), g.time.mean(), FUTURE])
    s = (t[2] - t[0]) / (t[1] - t[0])
    w = np.array([s - 1, -s, 1])
    predicted = curvature(t)
    print(
        "weights",
        w,
        "predicted gain",
        predicted,
        "linear",
        s * shifts(f.z, g.z),
        "curved",
        s * shifts(f.z, g.z) + predicted,
    )
    print("raw differences", np.diff(correction(t)) * MIN)
    er = np.linalg.norm(w) * FLOOR[0]
    summary_sim(a, [predicted, er, np.hypot(er, 0.32)])
    return a
