"""Conditional power for the frozen early test, phase nulls, and timing controls."""

import numpy as np
from clocks import P0, phase
from early import arrays, assess, center
from forecast import draws
from scipy.special import logsumexp


def shifts(d, f, n=32768):
    # The second harmonic alone, fixed timing. Preserve intra-night spacings.
    xy = np.asarray(f["quadratic"]["mu"])
    t = d.t.to_numpy()
    ph = phase(t, xy)
    s = d.s.to_numpy()
    g = d.filterID.to_numpy()
    y = center(d.y, s, g) / s
    night = np.unique(d.night, return_inverse=True)[1]
    rng = np.random.default_rng(524993)
    smear = np.sinc(2 * d.expTime.to_numpy() / P0)

    def z(a):
        h = center(-np.cos(4 * np.pi * (ph + a)) * smear, s, g) / s
        return (h @ y) / np.linalg.norm(h, axis=-1)

    obs = z(0)
    null = z(rng.random((n, night.max() + 1))[:, night])
    return dict(z=obs, n=n, exceed=int((null >= obs).sum()))


def batch(Y, X):
    # Profile forward amplitudes on the same [0,3] interval as the scalar
    # code. Newton steps at the peak of a coarse grid. Validate independently.
    dot = Y @ X.T
    pw = (X * X).sum(axis=-1)

    def logl(a):
        return a * dot - 0.5 * a * a * pw

    grid = np.linspace(0, 3, 13)
    vals = np.stack([logsumexp(logl(a), axis=1) for a in grid])
    a = grid[np.argmax(vals, axis=0)][:, None]
    for _ in range(6):
        h = logl(a)
        w = np.exp(h - logsumexp(h, axis=1)[:, None])
        g = dot - a * pw
        slope = (g * w).sum(axis=1, keepdims=True)
        curv = (w * (pw - (g - slope) ** 2)).sum(axis=1, keepdims=True)
        a = np.clip(a + np.clip(slope / np.maximum(curv, 0.01), -0.12, 0.12), 0, 3)
    return 2 * (np.maximum(vals.max(axis=0), logsumexp(logl(a), axis=1)) - np.log(len(pw)))


def mocks(d, f, key, nexp, rng):
    n = 2**nexp
    # Independent numerical averaging in time, non-sinusoidal flux waveform
    # with small extra harmonics, varying color, and correlated night errors.
    mu = draws(f[key], nexp, seed=int(rng.integers(100000)))
    band = np.unique(d.filterID, return_inverse=True)[1]
    night = np.unique(d.night, return_inverse=True)[1]
    amp = rng.normal(1, 0.06, (n, band.max() + 1))[:, band]
    lag = rng.normal(0, 3, (n, band.max() + 1))[:, band]
    u = rng.uniform(-0.003, 0.003, (n, 1))
    y = 0
    for j in np.arange(-4, 5):
        t = d.t.to_numpy() + (d.expTime.to_numpy() * j / 9 + lag) / 86400
        h = phase(t, mu[:, None, :], f[key]["years"]) * 2 * np.pi
        y = (
            y
            + (
                -0.921034
                * amp
                * (
                    mu[:, 6, None] * np.cos(h)
                    + mu[:, 7, None] * np.sin(h)
                    + mu[:, 8, None] * np.cos(2 * h)
                )
                + u * np.cos(3 * h)
                + 0.0015 * np.cos(4 * h)
            )
            / 9
        )
    return y + d.s.to_numpy() * (
        np.sqrt(0.75) * rng.normal(size=y.shape)
        + 0.5 * rng.normal(size=(n, night.max() + 1))[:, night]
    )


def power(d, f, nexp=10):
    rng = np.random.default_rng(6446)
    t = arrays(d, f, m=10, seed=725)
    s = d.s.to_numpy()
    g = d.filterID.to_numpy()
    models = ["quadratic", "steady", "wobble"]
    X = {k: center(t[k], s, g) / s for k in models}
    expected = assess(d, t)
    out = {}
    for k in models:
        actual = batch((center(d.y, s, g) / s)[None, :], X[k])[0]
        assert abs(actual - expected[k]["gain"]) < 1.0e-4
    for key in models + ["elm", "massive"]:
        y = center(mocks(d, f, key, nexp, rng), s, g) / s
        gains = np.array([batch(y, X[k]) for k in models])
        margins = gains[0] - gains[1:]
        out[key] = dict(
            n=2**nexp,
            beat9=(margins >= 9).sum(axis=1),
            median=np.median(margins, axis=1),
            both9=int((margins >= 9).all(axis=0).sum()),
            win=np.bincount(gains.argmax(axis=0), minlength=3),
        )
    return out


if __name__ == "__main__":
    import json

    from calibrate import early
    from early import F
    from forecast import encode
    from obtain import ps

    a = early(ps("J0526"))
    f = json.loads(F.read_text())
    print(shifts(a, f), flush=True)
    print(encode(power(a, f)))
