"""Retrospective physical stress tests, kept separate from the reserve scores."""

from itertools import combinations
import numpy as np
from scipy.optimize import minimize_scalar
from model import PAB, F, TAU, ls, wave, forward, away, amp, part, design, chunks, table


def mean_pair(d, col=7):
    return np.array([d[d[:, 2] == i, col].mean() for i in (0, 1)])


def labels(d):
    y = d[:, 7]
    names = list(combinations(range(len(d)), int((d[:, 2] == 0).sum())))
    return sum(y[list(a)].sum() >= y[d[:, 2] == 0].sum() - 1e-10 for a in names), len(
        names
    )


def overlap(r, b, d):
    # Fraction of the disk of radius r behind an opaque disk of radius b.
    d = np.maximum(np.asarray(d), 1e-9)
    a = np.arccos(np.clip((r * r + d * d - b * b) / (2 * r * d), -1, 1))
    c = np.arccos(np.clip((b * b + d * d - r * r) / (2 * b * d), -1, 1))
    return (
        a - np.sin(a) * np.cos(a) + (b / r) ** 2 * (c - np.sin(c) * np.cos(c))
    ) / np.pi


def track(dt):
    # Project the relative 2014 orbit. Use a*sin(i), radii and d in solar units.
    t = dt + 2443158.705 + 919 * PAB
    m = (t - 2451424.97) / PAB * TAU
    E = m.copy()
    for _ in range(7):
        E -= (E - 0.27 * np.sin(E) - m) / (1 - 0.27 * np.cos(E))
    i = np.deg2rad(86)
    w = np.deg2rad(134)
    X = np.cos(E) - 0.27
    Y = np.sqrt(1 - 0.27**2) * np.sin(E)
    return (
        151
        / np.sin(i)
        * np.hypot(
            X * np.cos(w) - Y * np.sin(w), (X * np.sin(w) + Y * np.cos(w)) * np.cos(i)
        )
    )


def geometry():
    curves = []
    for l in (0, 1):
        t0 = 0.36 * l * PAB
        center = minimize_scalar(track, bounds=(t0 - 1, t0 + 1), method="bounded").x
        t = np.linspace(-0.375, 0.375, 121)
        d = track(center + t)
        blocked = overlap(*((24, 16) if l else (16, 24)), d)
        curves.append([center, track(center), 1 - blocked.mean(), blocked.max()])
    return np.array(curves)


def constant(x, d, n=8192, seed=19):
    # Carry real wave, noise and slow changes through a superposed disk eclipse.
    # Select disjoint pieces away from both eclipses, matching counts by sector.
    rng = np.random.default_rng(seed)
    sims = np.zeros((n, len(d), 3))
    geom = geometry()
    counts = []
    for s in np.unique(d[:, 0]):
        t, y = x[x[:, 1] == s][:, [0, 2]].T
        visits = np.where(d[:, 0] == s)[0]
        samples = []
        for j in chunks(t, 0.75):
            T = t[j][0] + 0.375
            if len(j) < 22 or np.ptp(t[j]) < 0.68 or not away(t[j]).all():
                continue
            h = t[j] - T
            M = design(t[j], F, 3, 4)
            # Same two coefficient rows as for the real observation.
            a, b = np.linalg.pinv(M)[[5, 8]]
            weights = a + 1j * b
            if np.linalg.norm(weights) > 1:
                continue
            shapes = []
            for l in (0, 1):
                rho = track(geom[l, 0] + h - (0.06 if l == 0 else 0))
                occ = overlap(*((24, 16) if l else (16, 24)), rho)
                shapes.append(
                    [
                        weights @ (occ / geom[l, 3]),
                        weights @ ((y[j] - np.median(y[j])) * occ),
                    ]
                )
            samples.append([weights @ y[j], *np.ravel(shapes)])
        counts.append(len(samples))
        pick = np.argsort(rng.random((n, len(samples))), axis=1)[:, : len(visits)]
        for a_idx, idx in enumerate(visits):
            row = d[idx]
            l = int(row[2])
            s0 = np.array(samples)[pick[:, a_idx]]
            plain = s0[:, 0]
            added = plain - row[4] * s0[:, 1 + 2 * l]
            # An A-like sensitivity, attenuating all local residuals including noise.
            shadow = added - l * s0[:, 2 + 2 * l]
            sims[:, idx] = np.abs(np.c_[plain, added, shadow]) / row[6]
    diff = sims[:, d[:, 2] == 0].mean(axis=1) - sims[:, d[:, 2] == 1].mean(axis=1)
    sec = sims[:, d[:, 2] == 1].mean(axis=1)
    obs = np.subtract(*mean_pair(d))
    return (
        counts,
        np.quantile(diff, [0.025, 0.5, 0.975], axis=0),
        np.sum(diff >= obs, axis=0),
        np.mean((diff > 0.2) & (sec < 0.85), axis=0),
    )


def leakage(d):
    # Eclipse-locked residuals rotate in the clock frame as the wave phase changes.
    out = []
    for l in (0, 1):
        a = d[d[:, 2] == l]
        z = a[:, 8] + 1j * a[:, 9]
        v = np.exp(1j * TAU * a[:, 10]) * a[:, 4] / a[:, 6]
        beta = ls(np.c_[np.ones(len(z)), v], z)
        out.append([abs(beta[0]), np.mean(abs(v * beta[1]))])
    return np.array(out)


def variants(x):
    out = []
    for ap in (2, 3, 4):
        for w, k in ((0.375, 4), (0.5, 4), (0.5, 3), (0.5, 5), (0.7, 6)):
            for center in (0.1, 0.25, 0.3):
                d = table(x, ap, w, k, center)
                if len(d) > 0:
                    out.append(
                        [ap, w, k, center, *mean_pair(d), *mean_pair(d[d[:, 0] > 90])]
                    )
    return np.array(out)


def direct(x, source, mask=1):
    # Fit each sector's harmonics and piecewise backgrounds in flux using the
    # published carrier. Normalize by duration and fractional amplitude.
    cost = 0
    for s in np.unique(x[:, 1]):
        t, y = x[x[:, 1] == s][:, [0, 2]].T
        dt = np.median(np.diff(t))
        k = away(t, mask)
        t = t[k]
        y = y[k]
        E = forward(t) @ source
        shape = wave(t - E / 86400, F, 3)
        parts = []
        for j in chunks(t, 2):
            if len(j) < 18 or np.ptp(t[j]) < 0.9:
                continue
            Y = np.c_[y[j], shape[j]]
            B = np.vander(t[j] - t[j].mean(), 4)
            parts.append(Y - B @ ls(B, Y))
        V = np.vstack(parts)
        b = ls(V[:, 1:], V[:, 0])
        r = V[:, 0] - V[:, 1:] @ b
        cost += dt * (r @ r) / (np.median(y) * 0.006) ** 2
    return cost


def alternation(x):
    out = []
    for s in np.unique(x[:, 1]):
        t, y = x[x[:, 1] == s][:, [0, 2]].T
        pieces = []
        for j in chunks(t, 1.5):
            j = j[away(t[j])]
            if len(j) < 24 or np.ptp(t[j]) < 1:
                continue
            X = np.c_[y[j], wave(t[j], F / 2, 6)]
            B = np.vander(t[j] - t[j].mean(), 4)
            pieces.append(X - B @ ls(B, X))
        Y = np.vstack(pieces)
        b = ls(Y[:, 1:], Y[:, 0])
        out.append(np.hypot(b[:6], b[6:]))
    return np.array(out)


def rivals(x, d):
    # Restrict the sidebands to +/- one orbital frequency. Train a smooth
    # envelope outside both eclipses, separately for each sector.
    predictions = []
    for sector in np.unique(d[:, 0]):
        t, y = x[x[:, 1] == sector][:, [0, 2]].T
        k = away(t)
        a = part(t[k], y[k], F)
        z = a[:, 1] + 1j * a[:, 2]
        good = a[:, 3] < 0.15 * np.median(abs(z))
        coef = ls(np.c_[np.ones(len(a)), wave(a[:, 0], 1 / PAB)][good], z[good])
        sel = d[d[:, 0] == sector]
        prediction = (
            abs(np.c_[np.ones(len(sel)), wave(sel[:, 3], 1 / PAB)] @ coef) / sel[:, 6]
        )
        predictions.extend(prediction)
    h = geometry()[:, 2]
    # A uniformly bright disk or B, and two unrelated variability prescriptions
    return np.array(
        [
            np.ones(len(d)),
            1 - d[:, 4] / d[:, 5],
            predictions,
            np.where(d[:, 2] == 1, h[1], 1),
            np.where(d[:, 2] == 0, h[0], 1),
        ]
    )


def edge(x):
    # Deliberately loosen the coverage rules for these two post-hoc estimates.
    ratios = []
    for s, n in ((1, 788), (96, 922)):
        t, y = x[x[:, 1] == s][:, [0, 2]].T
        t0 = 2443158.705 + n * PAB + 0.25 - 2457000
        m = abs(t - t0) < 0.375
        a = ls(design(t[m], F, 3, 4), y[m])
        outside = table(x[x[:, 1] == s])[0, 6]
        ratios.append(
            [
                s,
                m.sum(),
                np.ptp(t[m]),
                np.ptp(t[abs(t - t0 + 0.25) < 0.9]),
                np.hypot(a[5], a[8]) / outside,
            ]
        )
    return np.array(ratios)


def shifttest(x, d, max_gap=1):
    # Shift both windows the same amount around the orbit. Hold the reference
    # fixed and require at least 2/3 of the nominal sample in each orientation.
    stats = []
    for step in range(-50, 50):
        a = []
        for row in d:
            t, y = x[x[:, 1] == row[0]][:, [0, 2]].T
            h = amp(t, y, row[3] + step * 0.01 * PAB)
            k = abs(t - row[3] - step * 0.01 * PAB) < 0.375
            if h is not None and np.max(np.diff(t[k])) < max_gap:
                a.append([row[2], abs(h[0]) / row[6]])
        z = np.array(a)
        if len(a) and (z[:, 0] == 0).sum() >= 5 and (z[:, 0] == 1).sum() >= 7:
            stats.append(
                [step, np.mean(z[z[:, 0] == 0, 1]) - np.mean(z[z[:, 0] == 1, 1])]
            )
    return np.array(stats)


def shoulders(x, d):
    """Post-forecast check with adjacent non-overlapping 18 h windows."""
    from model import amp

    rows = []
    for row in d:
        t, y = x[x[:, 1] == row[0]][:, [0, 2]].T
        samples = []
        for T in row[3] + np.array([-0.75, 0, 0.75]):
            j = abs(t - T) < 0.375
            z = amp(t, y, T)
            samples.append(
                abs(z[0]) / row[6]
                if z is not None and np.diff(t[j]).max() <= 0.1
                else np.nan
            )
        rows.append(samples)
    return np.array(rows)


def jackknife(d):
    """Remove whole sectors, campaigns or binary orbits, never single readings."""
    from model import campaign

    out = []
    for group in (d[:, 0], campaign(d[:, 0]), d[:, 1]):
        j = np.array([mean_pair(d[group != k]) for k in np.unique(group)])
        out.append(np.std(np.c_[j, j[:, 0] - j[:, 1]], axis=0) * np.sqrt(len(j) - 1))
    return np.array(out)
