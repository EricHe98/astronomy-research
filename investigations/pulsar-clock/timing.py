"""White dwarf pulse predictions. All times in barycentric MJD (TDB)."""

import numpy as np

DAY = 86400.0
T1 = 59771.642522
T0 = 60432.170317
P1 = 0.0036961693
Q = 7.63e-15
N = round((T0 - T1) / P1)
ORB = 0.16811989
P = (T0 - T1) / N + Q * N
STAR = "6712706405280342784"
BENCH = "6050296829033196032"


def clocks():
    return {
        "bridge": (T0, P, Q),
        "straight": (T0, (T0 - T1) / N, 0.0),
        "discovery": (T1, P1, 0.0),
        "printed": (T0, 0.00369680055, Q),
        **{f"count{dn:+}": (T0, (T0 - T1) / (N + dn) + Q * (N + dn), Q) for dn in [-1, 1]},
    }


def phase(t, c):
    t0, p, q = c
    return 2 * (t - t0) / (p + np.sqrt(p * p + 4 * q * (t - t0)))


def orbit(t):
    return (t - 59784.48308) / ORB


def observations(z, i):
    ix = (z["id"] == i) & (np.isfinite(z["t"]).sum(1) >= 5)
    t, f = z["t"][ix], z["f"][ix]
    idx = np.argsort(np.nanmean(t, 1))
    return t[idx], f[idx] / np.nanmedian(f) - 1


def trig(x):
    return np.stack([np.cos(2 * np.pi * x), np.sin(2 * np.pi * x)], -1)


def regress(x, y):
    b = np.linalg.lstsq(x, y, rcond=None)[0]
    r = y - x @ b
    return b, np.sum(r * r, axis=0)


def slow(o):
    return np.column_stack(
        [np.ones(len(o)), np.nanmean(trig(o), axis=1), np.nanmean(trig(2 * o), axis=1)]
    )


def fast(t, c, side=True):
    a = phase(t, c)
    return np.hstack(
        [
            np.nanmean(trig(a - h * orbit(t)), axis=1) * np.sinc(4.42 * (1 / c[1] - h / ORB) / DAY)
            for h in range(1 + side)
        ]
    )


def fit(t, y, c, side=True):
    a = slow(orbit(t))
    _, r = regress(a, y)
    b, r1 = regress(np.column_stack([a, fast(t, c, side)]), y)
    return 1 - r1 / r, b[5:]


def blind(t, f, relative=False):
    """Scan AF readings for a sinusoid without any numerical pulse prediction."""
    from astropy.timeseries import LombScargle

    ok = np.isfinite(t)
    a = t[ok]
    y = f[ok]
    # Remove slow binary light with a separate low frequency search.
    k = LombScargle(a, y)
    f0, p = k.autopower(minimum_frequency=3, maximum_frequency=12, samples_per_peak=8)
    fo = f0[np.argmax(p)]
    x = slow(((a - a.min()) * fo)[:, None])
    r = y - x @ regress(x, y)[0]
    if relative:
        r = ((1 + f) / (1 + np.nanmean(f, axis=1, keepdims=True)) - 1)[ok]
    df = 1 / (5 * np.ptp(a))
    best = []
    for start in range(100, 1600, 50):
        freq = start + np.arange(0, 50, df)
        power = LombScargle(a - a.min(), r).power(
            freq, method="fast", assume_regular_frequency=True
        )
        best.append((power.max(), freq[np.argmax(power)]))
    return fo, sorted(best, reverse=True)[:6]


def projector(x):
    return np.linalg.qr(x, mode="reduced")[0]


def score(t, y):
    return np.array([fit(t, y, c)[0] for c in clocks().values()])


def groups(t):
    day = np.nanmean(t, 1)
    return np.cumsum(np.r_[True, np.diff(day) > 1]) - 1


def null(t, y, n=4096, block=False, seed=74027):
    # Rotate the spin phase inside the design. A beat gets the same shift.
    rng = np.random.default_rng(seed)
    u = projector(slow(orbit(t)))
    r = y - u @ (u.T @ y)
    ix = groups(t) if block else np.arange(len(y))
    h = np.array([fast(t, c) for c in clocks().values()])
    peaks = []
    for i in range(0, n, 256):
        ph = rng.uniform(0, 2 * np.pi, (min(n - i, 256), ix.max() + 1))[:, ix, None]
        v = np.cos(ph)
        w = np.sin(ph)
        trials = []
        for m in h:
            a = v * m[:, ::2] - w * m[:, 1::2]
            b = w * m[:, ::2] + v * m[:, 1::2]
            x = np.concatenate([a, b], axis=-1)
            x -= u @ (u.T @ x)
            d = r @ x
            h2 = np.linalg.solve(x.transpose(0, 2, 1) @ x, d[:, :, None])[:, :, 0]
            trials.append(np.sum(d * h2, axis=1) / (r @ r))
        peaks.append(np.stack(trials, 1))
    return np.vstack(peaks)


def inject(z):
    rng = np.random.default_rng(41226)
    out = []
    for i in np.setdiff1d(z["id"], [BENCH, STAR]):
        t, f = observations(z, i)
        y = np.nanmean(f, 1)
        trials = 128
        a = phase(t, (T0, P, Q))
        g = groups(t)
        # Add common flicker per visit and state-dependent changes at campaign level.
        u = rng.random((2, trials))
        rate = rng.lognormal(-0.08, 0.40, (g.max() + 1, trials))[g, None, :]
        wave = rate * (
            np.cos(2 * np.pi * (a[:, :, None] - u[0]))
            + 0.65 * np.cos(2 * np.pi * ((a - orbit(t))[:, :, None] - u[1]))
        )
        wave += 0.3 * np.cos(4 * np.pi * (a[:, :, None] - u[0] - 0.04))
        base = y[:, None] + rng.normal(0, 0.10, (len(t), trials))
        # Different pulse shape and phase from the fitted model.
        prof = np.nanmean(wave, 1)
        noise = score(t, base)
        sims = [score(t, base + a * prof) for a in [0.05, 0.1, 0.2]]
        out.append((score(t, y), noise, np.array(sims)))
    ctl, noise, sims = map(np.array, zip(*out))
    cut = np.quantile(noise.max(axis=1), 0.99)
    det = sims[:, :, 0, :] > cut
    good = det & (sims.argmax(axis=2) == 0)
    return dict(
        nstar=len(ctl),
        ntrial=noise[:, 0].size,
        cut=cut,
        real_max=ctl.max(),
        real_count=np.sum(ctl.max(axis=1) > cut),
        above=det.sum(axis=(0, 2)),
        correct=good.sum(axis=(0, 2)),
    )
