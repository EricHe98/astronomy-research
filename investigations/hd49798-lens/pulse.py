"""Local projections in BTJD, days, parts per million. Positive means brighter."""

import numpy as np

P = 1.547666
T0 = 59186.406 - 56999.5 + 0.25 * P
W = 4311 / 86400
SPIN = 1.4038
MIN = 1440


def box(t, d, dt):
    """Symmetric pulse averaged over the nominal cadence."""
    return np.clip((0.5 * d - abs(t)) / dt + 0.5, 0, 1)


def events(t, dt, t0=T0, p=P, d=W, span=1.5):
    for n in range(int(np.ceil((t[0] - t0) / p)), int(np.floor((t[-1] - t0) / p)) + 1):
        c = t0 + p * n
        i, j = np.searchsorted(t, c + d * np.array([-span, span]))
        h = (t[i:j] - c) / d
        counts = np.array([(h < -0.5).sum(), (abs(h) <= 0.5).sum(), (h > 0.5).sum()])
        ok = (
            counts >= np.array([0.5 * (span - 0.5), 0.6, 0.5 * (span - 0.5)]) * d / dt
        ).all()
        yield n, c, slice(i, j), h, counts, ok


def harmonics(t, period=SPIN, n=11):
    phase = (2 * np.pi / period * (t - 2000))[:, None] * np.arange(1, n + 1)
    return np.column_stack([np.sin(phase), np.cos(phase)])


def detrend(h, mat, order=3):
    q = np.linalg.qr(np.vander(h, order + 1))[0]
    return mat - q @ (q.T @ mat)


def fit(curve, t0=T0, p=P, d=W, rot=11, order=3, span=1.5, drop=(), full=False):
    t, y, dt = curve
    records = []
    pieces = []
    for n, c, idx, h, counts, ok in events(t, dt, t0, p, d, span):
        records.append((n, c, *counts, ok))
        if not ok or n in drop:
            continue
        u = box(h * d, d, dt)
        m = np.column_stack((u, y[idx]))
        if rot:
            m = np.column_stack((m, harmonics(t[idx], n=rot)))
        if not np.isfinite(m).all():
            raise ValueError("missing flux in usable window")
        pieces.append((n, h, detrend(h, m, order)))
    if not pieces:
        return (0.0, 0) if not full else (np.nan, records, [])
    allm = np.vstack([r[2] for r in pieces])
    # Partial both the forecast and measured flux against the same nuisance space.
    v = allm[:, :2]
    if rot:
        q = allm[:, 2:]
        coef = np.linalg.lstsq(q, v, rcond=1e-8)[0]
        v = v - q @ coef
    amp = (v[:, 0] @ v[:, 1]) / (v[:, 0] @ v[:, 0])
    if not full:
        return amp, len(pieces)
    out = []
    pos = 0
    for n, h, m in pieces:
        u, w = v[pos : pos + len(h)].T
        out.append((n, h, u, w))
        pos += len(h)
    return amp, records, out


def combine(arr, axis=-2):
    a, b = np.moveaxis(np.array(arr, float), -1, 0)
    return (a * b).sum(axis=axis + 1) / np.maximum(1, b.sum(axis=axis + 1))


def calibrate(curves, p, d, sign, split):
    # Known period, no reference epoch or expected pulse amplitude supplied.
    grid = np.linspace(0, p, int(np.ceil(p / d * 10)), endpoint=False)
    order = sorted(curves)
    trial = np.array(
        [[fit(curves[s], t0=epoch, p=p, d=d, rot=0) for s in order] for epoch in grid]
    )
    indices = np.arange(len(order))
    out = []
    for choice in [indices[:split], indices[split:], indices]:
        w = trial[:, choice]
        vals = combine(w)
        good = w[:, :, 1].sum(1) >= 0.6 * np.median(w[:, :, 1].sum(1))
        i = np.argmax(np.where(good, sign * vals, -np.inf))
        off = good & (abs((grid - grid[i] + 0.5 * p) % p - 0.5 * p) > 2 * d)
        out.append([grid[i], vals[i], np.std(vals[off]), w[i, :, 1].sum()])
    return np.array(out)


if __name__ == "__main__":
    from obtain import C, curves

    for key, p, d, sign, split in [
        ("planet", 0.926118, 0.0525, -1, 1),
        ("lens", 21.705295, 0.25, 1, 6),
    ]:
        with np.load(C / (key + ".npz")) as z:
            res = calibrate(curves(z, key), p, d, sign, split)
        print(key, "BTJD mod P, amplitude, off-phase std, count", res)
        c, a, b, n = res[-1]
        print(
            "split separation in widths",
            abs((res[0, 0] - res[1, 0] + p / 2) % p - p / 2) / d,
            "strength",
            a * sign / b,
        )
