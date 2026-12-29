"""Local occultation of both small stars by A, including mutual eclipses."""

from eclipses import H, DEG, np, timings, etv, centers, residuals, linear, least_squares

AI = 0.03371 / 0.3075
RA = 0.0364
R1 = 0.1834 * AI
R2 = 1.008 * R1


# Gaussian integration over radius in angle coordinates (smooth at the limb).
def rings(n):
    r, w = np.polynomial.legendre.leggauss(n)
    a = (r + 1) * np.pi / 4
    return np.sin(a), w * np.cos(a) * np.sin(a)


R, W = rings(32)


def arc(x, y, r, R):
    d = np.hypot(x, y)[:, None]
    return np.arccos(
        np.clip((d * d + r * r - R * R) / (2 * r * np.maximum(d, 1e-14)), -1, 1)
    )


def hidden(ax, ay, r, other, dx, dy, back, ld, r1=RA):
    # Union in azimuth of A and the other dwarf for each annulus.
    a = arc(ax, ay, r * R, r1)
    if np.any(back):
        x, y = dx[back], dy[back]
        b = arc(x, y, r * R, other)
        gap = np.abs(
            np.arctan2(x * ay[back] - y * ax[back], x * ax[back] + y * ay[back])
        )[:, None]
        c = a[back]

        def overlap(g):
            return np.maximum(0, np.minimum(2 * np.minimum(c, b), c + b - g))

        a[back] = c + b - (overlap(gap) + overlap(2 * np.pi - gap)) / 2
    w = W * (1 - ld + ld * np.sqrt(1 - R**2))
    return (a @ w) / (np.pi * w.sum())


def loss(
    t, tc, speed, impact, ref, q=0.959, node=-1, inc=88.9, ld=0.78, ratio=0.97, size=1
):
    # At superior conjunction B is behind A, moving in positive x.
    f = (t - ref) * np.pi / H
    xx = AI * np.sin(f)
    yy = -AI * np.cos(f) * np.cos(inc * DEG)
    x = xx * np.cos(node * DEG) - yy * np.sin(node * DEG)
    y = xx * np.sin(node * DEG) + yy * np.cos(node * DEG)
    ax = -speed * (t - tc)
    ay = impact + 0 * t
    r1, r2 = R1 * size, R2 * size
    u = hidden(
        ax + x * q / (1 + q),
        ay + y * q / (1 + q),
        r1,
        r2,
        x,
        y,
        np.cos(f) < 0,
        ld,
        RA * size,
    )
    v = hidden(
        ax - x / (1 + q),
        ay - y / (1 + q),
        r2,
        r1,
        -x,
        -y,
        np.cos(f) >= 0,
        ld,
        RA * size,
    )
    return (u + ratio * v) / (1 + ratio)


def binphot(d, step=6 / 1440):
    t = d[:, 0]
    _, idx, n = np.unique(
        np.floor((t - t[0]) / step), return_inverse=True, return_counts=True
    )
    return np.array([np.bincount(idx, v) / n for v in d.T]).T


def event(d, center, ref, span=0.77, step=6 / 1440):
    x = d[np.abs(d[:, 0] - center) < span]
    t, y = binphot(x, step).T
    return t, y, t[np.argmin(y)]


def arrival(tc, ref):
    return ref + 2 * H * np.rint((tc - ref) / (2 * H))


def occultation(
    d,
    center,
    ref,
    speed=0.15,
    impact=0.014,
    node=-1,
    free=True,
    span=0.72,
    degree=5,
    step=6 / 1440,
    flex=True,
    **kw
):
    t, y, _ = event(d, center, ref, span, step)
    x = np.vander((t - center) / span, degree + 1)

    def calc(p):
        tc, v, b, dt = p
        f = loss(t, tc, v, b, ref + dt, node=node, **kw)
        r, bet = linear(np.c_[x, -f], y, np.ones(len(t)))
        return r, bet

    def cost(a):
        p = expand(a)
        r, b = calc(p)
        return np.r_[r / 0.0015, p[3] / 0.004, (p[2] - impact) / 0.004]

    def expand(a):
        tc, v, b, dt = a
        return np.array([tc, v if free else speed, b if flex else impact, dt])

    # Let the two possible assignments of the nearly equal stars compete outside this fit.
    grid = center + np.arange(-0.14, 0.141, 0.02)
    pp = np.array([[c, speed, impact, 0.0] for c in grid])
    init = pp[np.argmin([np.sum(cost(p) ** 2) for p in pp])]
    fit = least_squares(
        cost,
        init,
        bounds=([center - 0.25, 0.1, -0.01, -0.04], [center + 0.25, 0.30, 0.04, 0.04]),
        x_scale="jac",
        ftol=1e-9,
        xtol=1e-11,
        max_nfev=130,
    )
    if not fit.success:
        raise ArithmeticError(fit.message)
    p = expand(fit.x)
    r, bet = calc(p)
    return p, np.sqrt(np.mean(r * r)), bet, np.c_[t, y, y + r]
