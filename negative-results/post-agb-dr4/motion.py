"""Models independent of catalogue flags. Time in TCB days since J2010.0."""

import numpy as np
from scipy.signal import find_peaks


def basis(t, f, w):
    # Orthonormal sine/cosine against a floating intercept, weighted by precision.
    x = 2 * np.pi * f[:, None] * (t - t.mean())
    z = np.sqrt(w / w.sum())
    u = np.sin(x) * z
    v = np.cos(x) * z
    u -= (u @ z)[:, None] * z
    u /= np.maximum(np.linalg.norm(u, axis=1), 1e-12)[:, None]
    v -= (v @ z)[:, None] * z + (v * u).sum(axis=1)[:, None] * u
    v /= np.maximum(np.linalg.norm(v, axis=1), 1e-12)[:, None]
    return np.stack([u, v]) * z


def scan(t, y, e, pmin=60.0, pmax=3000.0):
    t, y, e = map(np.asarray, (t, y, e))
    if len(t) < 10 or np.ptp(t) < pmin:
        return {}
    f = np.linspace(
        1 / pmax, 1 / pmin, 1 + int(np.ceil(10 * np.ptp(t) * (1 / pmin - 1 / pmax)))
    )
    w = 1 / e**2
    ref = y - np.average(y, weights=w)
    b = basis(t, f, w)
    power = ((b @ ref) ** 2).sum(axis=0) / max(1e-14, np.average(ref**2, weights=w))
    j = np.argmax(power)
    peaks = find_peaks(power)[0]
    rivals = [i for i in peaks if abs(f[j] - f[i]) > 1 / np.ptp(t)]
    return dict(
        period=1 / f[j],
        power=power[j],
        alias=1 / f[max(rivals, key=lambda i: power[i])] if rivals else None,
    )


def near(a, b, aliases=False):
    if not a or not b or not np.isfinite(a * b):
        return False
    return any(
        abs(a / (b * ratio) - 1) <= 0.1 for ratio in ([0.5, 1, 2] if aliases else [1])
    )


def velocities(rv):
    # One robust velocity per UTC-size TCB day. No rejection by fitted residual.
    t, y, e = np.asarray(rv, float).reshape((-1, 3)).T
    rows = []
    for day in np.unique(np.floor(t)):
        m = np.floor(t) == day
        rows.append([np.mean(t[m]), np.median(y[m]), np.hypot(0.3, np.median(e[m]))])
    return np.asarray(rows).reshape(-1, 3).T


def rv_calibration(rv, seed, draws=128):
    t, y, e = velocities(rv)
    if len(t) < 10 or np.ptp(t) < 60:
        return {}
    rng = np.random.default_rng(seed)
    w = 1 / e**2
    f = np.linspace(
        1 / 3000.0, 1 / 60.0, 1 + int(np.ceil(10 * np.ptp(t) * (1 / 60 - 1 / 3000)))
    )
    b = basis(t, f, w)

    def trials(amp=0, period=1):
        fake = rng.permuted(np.tile(y - y.mean(), (draws, 1)), axis=1)
        if amp:
            fake += amp * np.sin(
                2 * np.pi * t / period + rng.uniform(0, 2 * np.pi, (draws, 1))
            )
        fake -= np.average(fake, weights=w, axis=1)[:, None]
        power = ((b @ fake.T) ** 2).sum(axis=0) / np.maximum(
            np.average(fake**2, weights=w, axis=1), 1e-14
        )
        return 1 / f[power.argmax(axis=0)], power.max(axis=0)

    _, train = trials()
    threshold = np.quantile(train, 0.95, method="higher")
    _, test = trials()
    out = {
        "threshold": threshold,
        "null_hits": int((test > threshold).sum()),
        "trials": draws,
    }
    for k in (3, 10):
        for p in (120, 400, 1200):
            clock, z = trials(k, p)
            out[f"K{k}_{p}"] = int(
                ((abs(clock / p - 1) <= 0.1) & (z > threshold)).sum()
            )
    # Retrospective family of 46 searches. Recompute the peak for every
    # shuffled data set. This null is deliberately weaker than pulsation.
    y0 = y - np.average(y, weights=w)
    obs = ((b @ y0) ** 2).sum(axis=0).max() / max(np.average(y0**2, weights=w), 1e-14)
    out["permuted_ge"] = sum(int((trials()[1] >= obs).sum()) for _ in range(32))
    out["permutation_p"] = (1 + out["permuted_ge"]) / (32 * draws + 1)
    return out


def astrometry(rows, period=None):
    """Five-parameter fit to transit medians and conditional orbital diagnostic."""
    t, theta, pf, y, err = np.asarray(rows, float).reshape(-1, 5).T
    if len(t) < 12:
        return {}
    c, s = np.cos(np.radians(theta)), np.sin(np.radians(theta))
    x = (t - t.mean()) / 365.25
    X = np.column_stack([s, c, x * s, x * c, pf])

    def fit(a):
        b = np.linalg.lstsq(a / err[:, None], y / err, rcond=None)[0]
        res = y - a @ b
        return b[4], np.median(np.abs(res - np.median(res))) * 1.4826

    plx, scatter = fit(X)
    result = dict(five_plx=plx, al_mad=scatter)
    if period:
        f = 2 * np.pi * t / period
        result["orb_mad"] = fit(
            np.column_stack(
                [X, s * np.sin(f), c * np.sin(f), s * np.cos(f), c * np.cos(f)]
            )
        )[1]
    return result


def indicators(record):
    # Only accepted finite epochs enter. RV and G use disjoint instruments.
    t, y = np.asarray(record["g"], float).reshape(-1, 2).T
    output = dict(
        N_G=len(t), amp=np.ptp(np.percentile(y, [5, 95])) if len(t) >= 10 else np.nan
    )
    if len(t) >= 10:
        for k, v in scan(t, y, np.ones(len(y)), pmin=2.0).items():
            output["G_" + k] = v
    t, y, e = velocities(record["vel"])
    output.update(N_RV=len(t), N_AL=len(record["al"]))
    for k, v in scan(t, y, e).items():
        output["RV_" + k] = v
    return output


def mass_function(period, k, ecc):
    # Solar masses for days and km/s. This is a single-lined constraint only.
    return 1.036149e-7 * period * k**3 * (1 - ecc**2) ** 1.5
