"""Fast clock in fractional loss, measured independently in each 25 h block."""

import numpy as np
from astropy.timeseries import BoxLeastSquares

LONG = 25.0213147 / 24
F = 65 / LONG
DF = F * 0.0000051 / 25.0213147
REF = 2000.0  # BTJD
GROUND = 1440 / 23.0947
TAU = 2 * np.pi


def unit(cycles):
    return np.column_stack([np.cos(TAU * cycles), np.sin(TAU * cycles)])


def phase(z):
    return np.arctan2(z[..., 1], z[..., 0]) / TAU


def wrap(x):
    return (x + 0.5) % 1 - 0.5


def clean(a):
    t, f, err = a[:, :3].T
    med = np.median(f)
    y = 1 - f / med
    rms = 1.4826 * np.median(abs(y))
    keep = (abs(y) < 6 * rms) & (err < 3 * np.median(err))
    return t[keep] - REF, y[keep], err[keep] / med


def block(t):
    return np.floor(t / LONG).astype(int)


def project(t, err, f=F, dt=120 / 86400, cycles=None):
    # WLS Frisch-Waugh residualization of both harmonic columns.
    b = block(t)
    indices = []
    rows = []
    for k in np.unique(b):
        ix = np.flatnonzero(b == k)
        if len(ix) < 180 or (cycles is not None and k not in cycles):
            continue
        x = t[ix]
        h = unit(x * f) * np.sinc(f * dt)
        for j in np.unique(np.floor(4 * x / LONG)):
            sel = np.floor(4 * x / LONG) == j
            w = 1 / err[ix[sel], None]
            v = np.column_stack([np.ones(sel.sum()), x[sel] - x[sel].mean()])
            h[sel] -= v @ np.linalg.lstsq(v * w, h[sel] * w, rcond=None)[0]
        wt = h.T / err[ix] ** 2
        rows.append(np.linalg.solve(wt @ h, wt))
        indices.append(ix)
    return indices, rows


def coefficients(y, design):
    ix, rows = design
    return np.array([r @ y[i] for i, r in zip(ix, rows, strict=True)])


def aggregate(t, err, design):
    ix, rows = design
    var = np.array(
        [np.sum((r * err[i]) ** 2) / 2 for i, r in zip(ix, rows, strict=True)]
    )
    weight = np.minimum(1 / var, 2 * np.median(1 / var))
    return np.array([np.mean(t[i]) for i in ix]), weight / weight.sum(), np.sqrt(var)


def groups(t, contrib, n=2):
    _, ix = np.unique(block(t) // n, return_inverse=True)
    v = np.zeros((ix.max() + 1, 2))
    np.add.at(v, ix, contrib)
    return v


def errors(t, c, w, s):
    z = w @ c
    scales = [np.sqrt(np.sum((s * w) ** 2))]
    for n in [1, 2, 3]:
        d = groups(t, w[:, None] * (c - z), n)
        scales.append(np.linalg.norm(d, ord=2) * np.sqrt(len(d) / (len(d) - 1)))
    return np.array(scales)


def rotations(v, rng, n):
    # Exchange the zero of fast phase inside each group, preserving both quadratures.
    a = rng.uniform(0, TAU, (n, len(v)))
    return np.exp(1j * a) @ (v[:, 0] + 1j * v[:, 1])


def measure(a, f=F, dt=120 / 86400, cycles=None):
    t, y, e = clean(a)
    b = project(t, e, f, dt, cycles)
    c = coefficients(y, b)
    dates, w, s = aggregate(t, e, b)
    return dates, c, w, s


def harmonic_check(a, n=130, curve=None):
    """Fit the 65th wave alone and alongside the other long-period harmonics."""
    t, y, e = clean(a)
    keep = np.concatenate(project(t, e)[0])
    t, y, e = t[keep], y[keep], e[keep]
    freq = np.arange(1, n+1) / LONG
    arg = TAU * np.outer(t, freq)
    h = np.column_stack([np.cos(arg), np.sin(arg)])
    h *= np.tile(np.sinc(freq * 120 / 86400), 2)
    mat = np.column_stack([h, y]) / e[:, None]
    quarter = np.floor(4 * t / LONG)
    for j in np.unique(quarter):
        use = quarter == j
        b = np.column_stack([np.ones(use.sum()), t[use] - t[use].mean()]) / e[use, None]
        mat[use] -= b @ np.linalg.lstsq(b, mat[use], rcond=None)[0]
    target = [64, n+64]
    h, y = mat[:, :-1], mat[:, -1]
    alone = np.linalg.lstsq(h[:, target], y, rcond=None)[0]
    full, _, rank, _ = np.linalg.lstsq(h, y, rcond=None)
    assert rank == 2 * n
    phases = phase(alone), phase(full[target])
    if curve is None:
        return phases
    # Transfer a measured non-65th waveform through real partial ground visits.
    from ground import fit
    full[target] = 0
    offsets = []
    for k in range(4):
        local = curve[curve[:, 5] == k].copy()
        before = fit(local)["ph"]
        a = TAU * np.outer(local[:, 0], freq)
        H = np.column_stack([np.cos(a), np.sin(a)])
        H *= np.tile(np.sinc(np.outer(local[:, 3]/86400, freq)), 2)
        local[:, 1] -= H @ full
        offsets.append(wrap(fit(local)["ph"] - before))
    return phases, offsets


def blind(a):
    t, y, s = a.T
    d = np.array([6.0, 9.0, 12.0]) / 1440
    b = BoxLeastSquares(t, y - np.median(y), s)
    per = 1 / np.arange(1 / 2.2, 1 / 0.7, d[0] / np.ptp(t) / 2.2 / 2)
    r = b.power(per, d, objective="snr", oversample=4)
    j = np.argmax(r.power)
    return (
        r.period[j],
        r.transit_time[j],
        r.duration[j],
        r.power[j],
        np.quantile(r.power, 0.999),
    )


def calibration(a, seed=1856, n=512):
    """Use transits only to identify and exclude the known clock from the background."""
    p, t0, d, snr, tail = blind(a)
    t, y, e = clean(a[abs(wrap((a[:, 0] - t0) / p)) * p > 2 * d])
    noise = y / (1.4826 * np.median(abs(y))) * 0.08
    e = e / np.median(e) * 0.08
    b = project(t, e)
    dates, w, s = aggregate(t, e, b)
    rng = np.random.default_rng(seed)
    ix, rows = b
    c = coefficients(noise, b)
    count = np.zeros((5, 3), int)
    for k in range(n):
        # Circularly shift actual residuals at fixed sampling by an independent
        # number of cadences for each orbit. Fresh phase and depth jitter each orbit.
        origin = rng.random()
        wave = []
        for i, r in zip(ix, rows, strict=True):
            x = t[i]
            z = np.roll(noise[i], rng.integers(len(i))) + 0.012 * np.cos(
                TAU * x / LONG + origin
            )
            shifts = rng.normal(0, 0.055)
            phase0 = (F * x - origin - shifts)[:, None] + F * np.linspace(
                -50, 50, 6
            ) / 86400
            dip = np.exp(-0.5 * (wrap(phase0) / 0.13) ** 2).mean(axis=1)
            scale = rng.uniform(0.5, 1.5)
            wave.append([r @ z, r @ (scale * dip)])
        z, g = np.array(wave).transpose(1, 0, 2)
        for j, depth in enumerate([0, 0.006, 0.012, 0.022]):
            v = z + depth * g
            a0 = w @ v
            u = unit(origin)[0]
            rms = errors(dates, v, w, s).max()
            count[j] += [
                np.linalg.norm(a0) >= 3 * rms,
                a0 @ u >= 3 * rms,
                abs(wrap(phase(a0) - origin)) < 0.125,
            ]
        # Same depth, but displace the last half by half a cycle. Give
        # the phase-aligned alternative the original, independently known sign.
        flipped = z + 0.012 * g * np.where(dates[:, None] < np.median(dates), 1, -1)
        score = w @ flipped
        err = errors(dates, flipped, w, s).max()
        half = dates < np.median(dates)
        changes = (w[half] @ flipped[half]) @ u > 0 and (
            w[~half] @ flipped[~half]
        ) @ u < 0
        count[4] += [np.linalg.norm(score) >= 3 * err, score @ u >= 3 * err, changes]
    return [len(a), p, snr, tail, len(c)], count


if __name__ == "__main__":
    with np.load("bench.npz") as data:
        for k in [14, 15, 19]:
            print(k, *calibration(data[str(k)], 1856 + k), flush=True)
