"""Foreground eclipses of the large star, including overlap of both silhouettes."""

from occult import H, np, DEG, AI, RA, R1, R2, hidden, arc, W, R, binphot, least_squares

# Coarse centers selected from the light curves. Each tuple contains a
# time window, initial barycenter passage and nearby inner eclipse.
WINDOWS = {
    "K1": (2089.39, 2090.75, 2090.07, 2089.74),
    "K2": (2123.29, 2124.65, 2123.97, 2123.93),
    "C3": (5240.63, 5242.40, 5240.98, 5241.19),
    "C5": (5274.21, 5275.16, 5274.86, 5274.55),
}


def front(
    t, tc, speed, b, ref, node=-1, q=0.959, inc=88.9, ld=0.37, light=0.06, size=1.0
):
    f = (t - ref) * np.pi / H
    xx = AI * np.sin(f)
    yy = -AI * np.cos(f) * np.cos(inc * DEG)
    x = xx * np.cos(node * DEG) - yy * np.sin(node * DEG)
    y = xx * np.sin(node * DEG) + yy * np.cos(node * DEG)
    ax = -speed * (t - tc)
    ay = b
    ra, r1, r2 = np.array([RA, R1, R2]) * size
    h = hidden(
        ax - x * q / (1 + q),
        ay - y * q / (1 + q),
        ra,
        r2,
        ax + x / (1 + q),
        ay + y / (1 + q),
        np.ones(len(t), bool),
        ld,
        r1,
    )
    w = W * (0.22 + 0.78 * np.sqrt(1 - R**2))
    loss1 = arc(x, y, r1 * R, r2) @ w / (np.pi * w.sum())
    loss2 = arc(x, y, r2 * R, r1) @ w / (np.pi * w.sum())
    mutual = np.where(np.cos(f) < 0, loss1, 0.97 * loss2) / 1.97
    return (h + light * mutual) / (1 + light)


def primary(d, key, speed=None, degree=2, step=6 / 1440, **kw):
    lo, hi, t0, tr = WINDOWS[key]
    t, y = binphot(d[(d[:, 0] > lo) & (d[:, 0] < hi)], step).T
    x = np.vander((t - t.mean()) / (0.5 * np.ptp(t)), degree + 1)
    # Slowly varying continuum; prevent a polynomial from manufacturing
    # unobserved flux in a partial transit.
    reg = np.diag([0.01 / 0.018] * degree + [0, 0.01 / 0.04])

    def calc(p):
        dt, v, b, phase = p
        l = front(t, t0 + dt, speed if speed is not None else v, b, tr + phase, **kw)
        m = np.c_[x, -l]
        coeff = np.linalg.lstsq(np.vstack([m, reg]), np.r_[y, reg[:, -1]], rcond=None)[
            0
        ]
        return np.r_[m @ coeff - y, reg @ coeff - reg[:, -1]], coeff

    def cost(p):
        return calc(p)[0]

    def jac(p):
        return np.stack(
            [
                (cost(p + j) - cost(p - j)) / (2 * np.sum(j))
                for j in np.diag([1e-4, 1e-4, 2e-5, 1e-4])
            ],
            axis=1,
        )

    trials = []
    for rev in (0, H):
        for v0 in ([0.16, 0.23] if speed is None else [speed]):
            start = np.array([0.0, v0, 0.012, rev])
            bounds = (
                [-0.28, 0.10, -0.035, rev - 0.16],
                [0.28, 0.31, 0.035, rev + 0.16],
            )
            if speed is not None:
                from occult import fixed_profile

                a = fixed_profile(cost, start, *bounds, [0.05, 0.004, 0.05])
            else:
                a = least_squares(
                    cost,
                    start,
                    jac=jac,
                    bounds=bounds,
                    max_nfev=130,
                    ftol=1e-7,
                    xtol=1e-7,
                )
            r, bet = calc(a.x)
            p = a.x.copy() + [t0, 0, 0, tr]
            if speed is not None:
                p[1] = speed
            trials.append(
                (
                    p,
                    np.sqrt(np.mean(r[: len(y)] ** 2)),
                    bet,
                    np.c_[t, y, y + r[: len(y)]],
                    a.cost,
                    a.success,
                )
            )
    best = min(trials, key=lambda a: a[4])
    if not best[-1]:
        raise ArithmeticError(f"Best fit did not converge for {key}")
    return best, trials
