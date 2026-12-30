"""Compare both independent images with fixed, differential kinematic forecasts."""

from profiles import *
from beam import shift


def statistic(delta, pred, err, valid, common=1.0, floor=2.0):
    # Use a whole-image translation allowance as well as strip-by-strip uncertainty.
    z = delta[..., None, valid] - pred[:, valid]
    cov = np.diag((err[valid] ** 2 + floor**2)) + common**2
    return np.einsum("...i,ij,...j->...", z, np.linalg.inv(cov), z)


def inject(n, e, models, years, seed=1006, N=256):
    # Draw a separate early profile and late profile from the noisy early template.
    # The encoded morphology comes from photons, not a Gaussian or precession fit.
    rng = np.random.default_rng(seed)
    pred = np.stack([np.zeros(7)] + [shift(m, years) for m in models])
    valid = ridge(n, e)[1] < 3
    z = brightness(n, e)
    floor = (n[:, abs(Y) > 60].sum(axis=1) / e[:, abs(Y) > 60].sum(axis=1))[:, None]
    template = np.maximum(smooth(z, 1.5, axis=1), 0)
    template[:, abs(Y) > 50] = 0
    left = rng.poisson((template + floor) * e, size=(N, *z.shape))
    early = brightness(left, e)
    # Late visit has changed background, throughput, gap and up to 1" frame error.
    error = rng.uniform(-1, 1, N)
    late_exp = np.ones_like(e)
    late_exp[:, 59:72] = 0.65
    out = []
    for idx in [0, 1 + np.argmin(models[:, -1]), 5]:
        m = pred[idx]
        shiftx = m[None, :, None] + error[:, None, None]
        pure = np.empty_like(early)
        yy = Y[None, None, :] - shiftx
        for j in range(len(m)):
            pure[:, j] = np.interp(yy[:, j], Y, template[j], left=0, right=0)
        b = rng.poisson(
            late_exp
            * (
                smooth(pure, 1, axis=2) * rng.uniform(0.55, 1.1, (N, 7, 1))
                + 1.15 * floor
            )
        )
        delta = offset(early, brightness(b, late_exp))
        tests = statistic(delta, pred, np.zeros(7), valid)
        advantage = tests[:, 1:].min(axis=1) - tests[:, 0]
        out.append(
            [
                idx,
                (advantage >= 9).sum(),
                (advantage <= -9).sum(),
                np.median(np.abs(delta - m)),
                np.sqrt(np.mean((delta - m) ** 2)),
            ]
        )
    return np.array(out)


def assess(old, new, pars, energy=None, rad=1.0, width=2.5, extent=45, N=512):
    def time(t):
        w = np.array([r["meta"] for r in t])
        return np.average(w[:, 1], weights=w[:, 2])

    dt = (time(new) - time(old)) / 365.25
    n, e = map(
        np.array, zip(*[strip(*stack(g), rad=rad, energy=energy) for g in (old, new)])
    )
    early, error = ridge(n[0], e[0])
    valid = (error < 3) & (e[:, :, abs(Y) < 60].mean(axis=2).min(axis=0) > 0.6)
    m, err = measure(n, e, N=N, width=width, extent=extent)
    pred = np.stack([np.zeros(7)] + [shift(p, dt) for p in pars])
    return dict(
        dt=dt,
        n=n,
        e=e,
        d=m,
        err=err,
        pred=pred,
        valid=valid,
        scores=statistic(m, pred, err, valid),
    )
