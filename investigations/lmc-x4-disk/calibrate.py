"""Calibration with real field residuals and off-target apertures."""

from wavefit import (
    np,
    TWOPI,
    prep,
    block,
    slow,
    orbit,
    subtract,
    sides,
    column,
    phase,
    dial,
    wrap,
    ordinary,
)


def calibrate(data, x, n=256, seed=407):
    rng = np.random.default_rng(seed)
    # One draw per whole sector of local background. Blank identities rotate
    # on the sky. Their scores are a check for scattered light, not a FAP.
    acc = np.zeros((8, 8))
    blank = np.zeros((8, 13))
    rhs = np.zeros((8, n * 3))
    # independent slow offsets and orientations in every simulated campaign
    trial = rng.uniform(-0.5, 0.5, n)
    for s, (t, y, c) in data.items():
        b, noise, u = prep(t, y, c)
        a = abs(b[1, 0])
        q = slow(t) - x[block(s)]
        z = subtract(u, sides(t, q))
        acc += z.T @ z
        blank += z.T @ noise[:, [0] + list(range(3, 15))]
        k = rng.integers(3, 15, n)
        # Sector noise drawn at target scale, plus intrinsic red structure from
        # central data after removal of the four fitted frequencies.
        r = noise[:, 0] - z @ np.linalg.lstsq(z, noise[:, 0], rcond=None)[0]
        w = noise[:, k] / np.maximum(np.std(noise, axis=0)[k], 0.01) * np.std(r)
        w = (w + r[:, None] * rng.choice([-1.0, 1.0], n)) / np.sqrt(2.0)
        # Inject a curved shadow envelope and distinct advected waves,
        # deliberately including terms missing in the fitted model.
        O = TWOPI * orbit(t)[:, None]
        S = TWOPI * (q[:, None] - trial)
        model = ordinary(t) @ np.stack((b[:, 0].real, b[:, 0].imag), axis=1).ravel()
        amp = model[:, None] * (0.36 * np.cos(S) + 0.1 * np.cos(2 * S + 0.3))
        moving = a * (
            0.25 * np.cos(O + S)
            - 0.17 * np.cos(2 * O + S)
            + 0.06 * np.cos(2 * O - S + 0.4)
            + 0.045 * np.cos(3 * O + S)
        )
        rhs += z.T @ np.column_stack([w, w + amp, w + moving])
    Z = column(np.linalg.solve(acc, rhs)).T
    passed = (
        (np.abs(Z[:, 0]) > 2 * np.abs(Z[:, 2]))
        & (np.abs(Z[:, 1]) > 1.5 * np.abs(Z[:, 3]))
        & (np.abs(wrap(np.diff(dial(Z), axis=1)[:, 0])) < 0.05)
    )
    err = np.abs(wrap(dial(Z[2 * n :]) - trial[:, None]))
    control = column(np.linalg.solve(acc, blank)).T
    return (
        passed.reshape(3, n).sum(1),
        np.sum(passed[2 * n :] & (err.max(1) < 0.05)),
        np.quantile(err, [0.5, 0.95], axis=0),
        control,
    )
