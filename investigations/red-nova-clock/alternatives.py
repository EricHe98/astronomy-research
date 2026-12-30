"""Stress tests for angular models, preserving parallax, sampling, and season leverage."""

from orbit import fitted, orbit
from sky import (
    np,
    P,
    C,
    B25,
    YEAR,
    M12,
    basis,
    bconfig,
    plate,
    remove,
    vectors,
    factor,
    score,
    rss,
    m3,
    eccentric,
)
from checks import curve

from scipy.optimize import least_squares


def nuisance(d):
    fit = fitted(d, details=True)
    # Allow the short eccentric orbit to adjust locally, except for parallax.
    return fit.jac[:, :-1]


def resampled(d, r, n=4096, days=30):
    # The measured small-orbit residuals, including their dates and directions.
    # Place the most easily hidden physical waveform in the data then refit.
    # Fitting the injected node gives an upper bound on the cost of the
    # best orbit in the same linearized nuisance model.
    t = d.mjd.to_numpy()
    x = nuisance(d)
    z = r["design"][:, 0]
    y = r["design"] @ r["f"]
    a = y / np.linalg.norm(y)
    b = z / np.linalg.norm(z)
    h = score(d, extra=x)["free"]
    assert abs(b @ h) < 1e-7
    rng = np.random.default_rng(616)
    _, j = np.unique(np.floor((t - t.min()) / days), return_inverse=True)
    flips = rng.choice([-1.0, 1.0], size=(n, j.max() + 1))[:, j]
    # Inflate the fitted residuals to allow for fitted degrees of freedom.
    trial = flips * h * np.sqrt(len(d) / (len(d) - 12)) + r["p0"] * y
    gap = (trial @ b) ** 2 - (trial @ a) ** 2
    return [
        j.max() + 1,
        np.median(gap),
        np.std(gap, ddof=1),
        np.max(gap),
        int(sum(gap >= r["gap"])),
    ]


def alternative(d, p=P, co=C, el=None, light=0.05):
    # Nonlinear simultaneous refit with unknown outer node and inclination.
    if el is not None:
        p, co = bconfig(el)
    x = plate(d)[:, :4]
    a, b = basis(d, p, co) if el is None else eccentric(d, el)
    par = d.par.to_numpy()
    t = d.mjd.to_numpy()
    u = vectors(d)
    y = d.al.to_numpy()
    b0, y0 = fitted(d)

    def fun(v):
        ang, c = v[-2:]
        m = np.array([np.sin(ang), np.cos(ang)])
        term = factor(c, light, p, co) * (a @ m + c * b @ np.r_[m[1], -m[0]])
        yfit = (u * orbit(t, v[:8])[:, :2]).sum(axis=1) + (par + term) * v[7]
        return remove(x, y - yfit)

    # Multi-start the long orbit, keep the short clock in a wide basin.
    fits = []
    for ang in np.arange(0, 360, 60):
        start = np.r_[b0, np.deg2rad(ang), 0.0]
        rr = least_squares(
            fun,
            start,
            x_scale="jac",
            bounds=(
                [500, 0, 57500, 0, 0, -np.inf, -np.inf, 0.5, -np.inf, -0.995],
                [750, 0.85, 58900, 2, 180, np.inf, np.inf, 3, np.inf, 0.995],
            ),
            max_nfev=400,
        )
        if rr.success:
            fits.append(rr)
    z = min(fits, key=lambda f: rss(f.fun))
    return y0, rss(z.fun), z.x


def clock_stress(d, draws):
    x = nuisance(d)
    # Thinner angular search for the timing profile, checked at the worst draws.
    z = []
    for q in draws:
        k = score(d, p=q[0], co=q[1:], extra=x, n=31, na=48)
        z.append(k["gap"])
    j = np.argmin(z)
    q = draws[j]
    return (
        np.percentile(z, [0, 2.5, 50, 97.5, 100]),
        score(d, p=q[0], co=q[1:], extra=x)["gap"],
        q,
    )


def outer_corners(d):
    import itertools

    x = nuisance(d)
    out = []
    for delta in itertools.product([-1, 0, 1], repeat=5):
        el = B25 + np.array(delta) * [1077, 87, 0.04, 3, 146]
        r = score(d, el=el, extra=x, n=41, na=60)
        out.append([r["gap"], *el])
    return np.array(out)


def angular_checks(d):
    vals = []
    x = nuisance(d)
    for j in [None, B25]:
        vals.append([score(d, el=j, light=l, extra=x) for l in (0, 0.05)])
    return vals


def profile_years(d):
    seasons = np.floor((d.mjd.to_numpy() - 51544) / YEAR)
    out = []
    for g in np.unique(seasons):
        s = d[seasons != g]
        x = nuisance(s)
        out.append([score(s, el=el, extra=x)["gap"] for el in (None, B25)])
    return np.array(out)


def short_profile(d, duration=1.6, extra=None):
    """Lower bound on circular cost for any phase and either sign.

    A free 2x2 projected orbit B must have maximum singular value at
    least k times parallax. The distance to feasibility is bounded below
    by the spectral-norm shortfall divided by sqrt(1+k^2). Map back to
    residual space using the smallest singular value of the design.
    """
    rows = []
    for p in np.arange(566.0, 614.01, 0.25):
        b = np.r_[0.0, 0.0, 0.0, duration, 0.0]
        c = np.linspace(0, 0.999, 501)
        m = m3(np.sqrt(1 - c * c), p, b)
        light = np.where(
            m <= 0.5,
            0.0008 * (m / 0.11) ** (np.log(1.9 / 0.04) / np.log(0.5 / 0.11)),
            0.0,
        )
        k = factor(c, light, p, b).min()
        x = plate(d)
        Z = x[:, :4] if extra is None else np.column_stack([x[:, :4], extra])
        y = remove(Z, d.al.to_numpy())
        u = remove(Z, np.column_stack([x[:, 4], *basis(d, p)]))
        beta = np.linalg.lstsq(u, y, rcond=None)[0]
        deficient = max(
            0, k * beta[0] - np.linalg.svd(beta[1:].reshape(2, 2), compute_uv=False)[0]
        )
        cost = rss(y - u @ beta)
        lower = (
            cost
            + deficient**2 / (1 + k * k) * np.linalg.svd(u, compute_uv=False)[-1] ** 2
        )
        rows.append([p, cost, lower, k])
    return np.asarray(rows)


def hide_fractions(d):
    # Scale the signal before the sky projection. When the orbit is exactly
    # edge-on, what light fraction would be needed to keep the cost within
    # twice the short orbit residual sum? This threshold is descriptive.
    out = []
    x = nuisance(d)
    for el in (None, B25):
        p, b = bconfig(el) if el is not None else (P, C)
        mass = m3(1, p, b)
        cancel = mass / (M12 + mass)
        a, r = 0.0, cancel
        for _ in range(19):
            mid = (a + r) / 2
            s = score(d, el=el, light=mid, extra=x, n=3, na=360)
            if s["gap"] > s["null"]:
                a = mid
            else:
                r = mid
        out.append([mass, cancel, r])
    return np.array(out)


def period_blocks(d):
    # Group flip calibration for the period search over 100–3000 d.
    # Keep the actual dates, residuals and scan lines together within 90 d.
    t = d.mjd.to_numpy()
    x = plate(d)
    y = remove(x, d.al.to_numpy())
    out = []
    periods = 1 / np.linspace(1 / 3000, 1 / 100, 1200)
    for p in periods:
        z = remove(x, np.column_stack(basis(d, p)))
        out.append(np.linalg.qr(z, mode="reduced")[0].T)
    u = np.stack(out)
    rng = np.random.default_rng(4925)
    results = []
    for span in (30, 90, 180):
        _, k = np.unique(np.floor((t - t.min()) / span), return_inverse=True)
        n = k.max() + 1
        dsg = np.eye(n)[k] * y[:, None]
        z = u @ dsg
        true = np.max(np.sum(z.sum(axis=2) ** 2, axis=1))
        sims = []
        for j in range(16):
            b = rng.choice([-1.0, 1.0], (n, 128))
            sims.extend(np.max(np.sum((z @ b) ** 2, axis=1), axis=0))
        results.append([n, true, sum(np.asarray(sims) >= true - 1e-10), len(sims)])
    return np.array(results)


def old_short(d):
    # Obtain the 590 d phase from Kepler after projection of a quadratic.
    g = curve()
    t = g.t.to_numpy()
    a = 2 * np.pi * t / 590.0
    b = np.linalg.lstsq(
        np.c_[np.vander(t / 700, 3), np.sin(a), np.cos(a)], g.s2.to_numpy(), rcond=None
    )[0]
    u = b[3:] / np.linalg.norm(b[3:])
    values = []
    for amp in [1.69, 0.845, np.linalg.norm(b[3:])]:
        co = np.r_[0, 0, 0, amp * u]
        values.append(
            [amp, m3(1.0, 590.0, co), score(d, p=590.0, co=co, light=0)["orbit"]]
        )
    return np.array(values)
