"""Offline pulse, timing and forecast checks."""

import numpy as np
import pandas as pd

B = 64
F = 0.003110224895
P = 1 / F
DAY = 86400
YEAR = 365.25 * DAY


def optical(x, cubic=True):
    return 0.611 + x * (
        (F if cubic else 0.003110224829)
        + x * (3.538e-16 / 2 + x * (-5.38e-27 / 6 if cubic else 0))
    )


def benchmark():
    b = np.loadtxt("benchmark.csv", delimiter=",")
    x = (b[:, 0, None] + np.arange(10) * 5 + 2.5).ravel()
    x -= x.min()
    y = b[:, 1:11]
    ctr = b[:, 11:21]
    freqs = np.arange(1 / 700, 1 / 150, 1 / (5 * x.max()))
    rng = np.random.default_rng(321441)
    shuffled = np.stack([rng.permutation(y, axis=0) for _ in range(512)])
    obs = np.vstack([y.ravel(), ctr.ravel(), shuffled.reshape(len(shuffled), -1)])
    # Independent sloped triangle with a fast rise and a broad dark phase.
    phi = (x[None, :] / 321.53 + rng.random((256, 1))) % 1
    triangle = np.maximum(0, np.minimum((phi - 0.1) / 0.17, (0.61 - phi) / 0.34))
    synth = [ctr.ravel() + rng.poisson(r * triangle) for r in (2.0, 16.0)]
    obs = np.vstack([obs, *synth])
    obs = obs - obs.mean(1, keepdims=True)
    best = np.zeros(len(obs))
    periods = best.copy()
    for f in np.array_split(freqs, 8):
        theta = 2 * np.pi * f[:, None] * x
        score = (obs @ np.cos(theta).T) ** 2 + (obs @ np.sin(theta).T) ** 2
        score /= np.sum(obs**2, axis=1)[:, None] * len(x)
        take = score.max(1) > best
        best[take] = score.max(1)[take]
        periods[take] = 1 / f[score.argmax(1)[take]]
    null = best[2:514]
    eff = (
        ((best[514:] > null.max()) & (np.abs(periods[514:] / 321.53 - 1) < 0.01))
        .reshape(2, -1)
        .sum(1)
    )
    print(
        "blind",
        len(y),
        periods[:2],
        best[:2],
        null.max(),
        (null >= best[0]).sum(),
        "injected",
        eff,
    )
    assert (
        abs(periods[0] / 321.53 - 1) < 0.01
        and (null >= best[0]).sum() < 5
        and eff[1] > 235
    )


def phasor(n, d, h=1):
    if np.any(d <= 0):
        return np.nan, np.nan, np.nan
    z = np.exp(2j * np.pi * h * (np.arange(B) + 0.5) / B)
    wave = z @ (n / d)
    amp = abs(wave)
    sigma = np.sqrt(n @ (np.imag(z * np.conj(wave) / amp) / d) ** 2)
    return (
        np.angle(wave) * P / (2 * np.pi * h),
        sigma / amp * P / (2 * np.pi * h),
        amp / sigma,
    )


def campaigns(nice_only=False, quiet=False, pn=False, split=False):
    v = pd.read_csv("visits.csv", dtype={"obs": str})
    v = v[(v.instrument == "pn") == pn]
    v = v[v.counts > 0].sort_values("bmjd")
    if nice_only:
        v = v[v.instrument == "NICER"]
    out = []
    with np.load("folds.npz") as f:
        for _, g in v.groupby((v.bmjd.diff() > (10 if split else 30)).cumsum()):
            assert g.instrument.nunique() == 1
            data = np.stack([f[str(o)] for o in g.obs])
            d, n, b, s, h = data.sum(0)[:5]
            if quiet:
                d, n, b = data.sum(0)[5:]
            mid = np.average(g.bmjd, weights=data[:, 0].sum(1))
            t, e, snr = phasor(n, d)
            a = {
                "mjd": mid,
                "inst": g.instrument.iloc[0],
                "n": int(n.sum()),
                "live": d.sum(),
                "coverage": d.min() / d.mean(),
                "oc": t,
                "err": e,
                "snr": snr,
            }
            for k, y in (
                {"control": b}
                if quiet
                else {
                    "soft": s,
                    "hard": n - s,
                    "left": h,
                    "right": n - h,
                    "control": b,
                    "h2": n,
                }
            ).items():
                delay, unc, z = phasor(y, d, 2 if k == "h2" else 1)
                a[k] = delay
                a[k + "_err"] = unc
                a[k + "_snr"] = z
            out.append(a)
    return pd.DataFrame(out)


# Cumulative model in seconds of delay measured against optical cubic phase.
# Fixed optical fddot / folding period. The fitted cubic coefficient removes this reference.
DD = -5.38
TO_DD = -6 * F / YEAR**3 * 1e27
EPOCH = 55849
FUTURE = np.array([59686.0, 59864.0, 60053.0, 60639.0, 60664.0])


def basis(mjd, degree=3):
    return np.vander((np.asarray(mjd) - EPOCH) / 365.25, degree + 1, increasing=True)


def known(mjd, degree):
    return basis(mjd)[:, 3] * (DD / -TO_DD) if degree == 2 else np.zeros(len(mjd))


def solve(A, y, err):
    W = A.T / err**2
    C = np.linalg.inv(W @ A)
    coeff = C @ W @ y
    res = y - A @ coeff
    return coeff, C, np.sum((res / err) ** 2), res


def measure(g, degree=3, offset=False, floor=1.0):
    A = basis(g.mjd, degree)
    if offset:
        A = np.column_stack(
            [
                A,
                *[
                    (g.inst == k).to_numpy(float)
                    for k in sorted(set(g.inst) - {"NICER"})
                ],
            ]
        )
    return solve(
        A, g.oc.to_numpy() - known(g.mjd, degree), np.hypot(g.err.to_numpy(), floor)
    )


def uncertainty(train):
    # Common error for both clocks. Training-only residual scatter per residual degree of freedom.
    resid = measure(train)[-1]
    return max(1.0, np.sqrt(resid @ resid / (len(train) - 4)))


def optical_fit(degree):
    g = pd.read_csv("optical.csv")
    assert g.rows.sum() == 143
    return solve(
        basis(g.bmjd, degree),
        g.delay.to_numpy() - known(g.bmjd, degree),
        np.hypot(g.stat.to_numpy(), 0.014 * P),
    )


def printed(mjd, degree, source):
    t = (np.asarray(mjd) - EPOCH) * DAY
    if source == "opt":
        return (optical(t) - optical(t, degree == 3)) * P
    u = (np.asarray(mjd) - 53009.889943753) * DAY
    f, d, dd = (
        (0.00311013797, 3.557e-16, -8.95e-27)
        if degree == 3
        else (0.00311013820, 3.533e-16, 0.0)
    )
    return (optical(t) - u * (f + u * (d / 2 + u * dd / 6))) * P


def predict(train, future=FUTURE):
    floor = uncertainty(train)
    nic = train[train.inst == "NICER"]
    w = 1 / (nic.err.to_numpy() ** 2 + floor**2)
    mean = w / w.sum()
    models = {}
    for degree in (2, 3):
        A = basis(future, degree)
        b, C, *_ = measure(train, degree, floor=floor)
        models["X" + str(degree)] = (A @ b + known(future, degree), A @ C @ A.T)
        for label in ("opt", "S"):
            # Different constant lag for each fixed clock estimated using the same early NICER data.
            center = mean @ (nic.oc.to_numpy() - printed(nic.mjd, degree, label))
            value = center + printed(future, degree, label)
            # The paper does not give a covariance. Use the relative shape precision
            # estimated on optical nights or the X-ray training campaigns, respectively.
            D = A - mean @ basis(nic.mjd, degree)
            model_cov = (
                optical_fit(degree)[1]
                if label == "opt"
                else C[: degree + 1, : degree + 1]
            )
            models[label + str(degree)] = value, D @ model_cov @ D.T + 1 / w.sum()
    return models


def forecast(g):
    train = g[g.mjd < 59200]
    print("training", len(train), "floor", uncertainty(train))
    for k, (p, cov) in predict(train).items():
        print(k, p.round(3), np.sqrt(np.diag(cov)).round(2))
    for label, fn in [
        ("opt", optical_fit),
        ("X", lambda d: measure(train, d, floor=uncertainty(train))),
    ]:
        b, c, h, _ = fn(3)
        print(
            label,
            "fddot",
            DD + b[3] * TO_DD,
            "+/-",
            np.sqrt(c[3, 3]) * abs(TO_DD),
            "chi",
            h,
            "vs",
            fn(2)[2],
        )


def results(g, log=True):
    train = g[g.mjd < 59200]
    new = g[g.mjd >= 59200]
    noise = new.err.to_numpy() ** 2 + uncertainty(train) ** 2
    fit = predict(train, new.mjd)
    scores = {}
    for k, (p, cov) in fit.items():
        r = new.oc.to_numpy() - p
        W = cov + np.diag(noise)
        raw = r**2 / noise
        pred = r @ np.linalg.solve(W, r)
        scores[k] = (raw, pred, pred + np.linalg.slogdet(W)[1])
        if log:
            print(
                k,
                "res",
                r.round(2),
                "score",
                np.round([raw.sum(), pred, scores[k][-1]], 2),
            )
    for k in ["X", "opt", "S"]:
        d = scores[k + "2"][0] - scores[k + "3"][0]
        if log:
            print("gain", k, d.round(2), d.sum())
    return scores


def combined(g, pn=None, opt=True, drop=None):
    floor = uncertainty(g[g.mjd < 59200])
    X = pd.concat([g, pn], ignore_index=True) if pn is not None else g.copy()
    X = X[["mjd", "oc", "err", "inst"]].copy()
    X.err = np.hypot(X.err, floor)
    if opt:
        t = pd.read_csv("optical.csv")
        o = pd.DataFrame(
            {
                "mjd": t.bmjd,
                "oc": t.delay,
                "err": np.hypot(t.stat, 0.014 * P),
                "inst": "optical",
            }
        )
        X = pd.concat([X, o], ignore_index=True)
    if drop is not None:
        X = X[X.inst != drop]
    return X


def detail(a, deg=3, more=None):
    A = np.column_stack([basis(a.mjd, deg)[:, 1:], pd.get_dummies(a.inst, dtype=float)])
    if more is not None:
        A = np.column_stack([A, more])
    b, c, h, r = solve(A, a.oc.to_numpy() - known(a.mjd, deg), a.err.to_numpy())
    return np.array(
        [
            DD + b[2] * TO_DD if deg == 3 else 0,
            abs(TO_DD) * np.sqrt(c[2, 2]) if deg == 3 else 0,
            h,
        ]
    ), (b, c, r)


def sensitivity(a):
    t = []
    for i in np.unique(np.floor((a.mjd - 55849) / 365.25)):
        x = a[np.floor((a.mjd - 55849) / 365.25) != i]
        t.append(detail(x)[0][0])
    return np.min(t), np.max(t), np.std(t) * np.sqrt(len(t) - 1)


def wobble(a, period=100.0):
    # A circular light-travel time with maximum jerk near the middle.
    s = (a.mjd.to_numpy() - EPOCH) / 365.25
    phase = 2 * np.pi * s / period
    # Fit delay in light seconds independently of the linear tangent.
    u, (b, _c, _r) = detail(a, 2, np.sin(phase) - phase)
    amp = abs(b[-1])
    from scipy.optimize import brentq

    m = brentq(
        lambda z: 499.005 * period ** (2 / 3) * z / (1 + z) ** (2 / 3) - amp, 0, 100
    )
    return u[2], amp, m


def check_pn(g, p):
    floor = uncertainty(g[g.mjd < 59200])
    vals = []
    for deg in (2, 3):
        b, _c, _, _ = measure(g, deg, False, floor)
        y = p.oc - known(p.mjd, deg) - basis(p.mjd, deg) @ b
        z, _, cost, _r = solve(
            np.ones((len(p), 1)), y.to_numpy(), np.hypot(p.err.to_numpy(), floor)
        )
        vals.append([float(z[0]), cost])
    return np.array(vals)


def stats(g, p):
    a = combined(g, p)
    for x in [
        a,
        combined(g, p, False),
        combined(g),
        combined(g, p, drop="NICER"),
        combined(g, p, drop="ACIS"),
        combined(g, p, drop="HRC"),
        combined(campaigns(quiet=True), p),
    ]:
        print(
            "shape",
            detail(x)[0].round(3),
            detail(x, 2)[0].round(3),
            np.round(sensitivity(x), 3),
        )
    b, _, _ = detail(a)[1]
    f = F - b[0] * F / YEAR
    fd = 3.538e-16 - b[1] * 2 * F / YEAR**2
    period = 1 / f
    deriv = -fd / f**2
    print(
        "physical",
        f,
        fd,
        period,
        deriv,
        deriv * YEAR,
        (11 / 3) * fd**2 / f,
        -fd / (detail(a)[0][0] * 1e-27) / YEAR,
    )
    for T in (100, 250):
        print("wobble", T, wobble(a, T))
    print("pn", check_pn(g, p))
    for m in [
        (a.mjd > 60500).astype(float),
        ((a.mjd - 55849) / 365.25) * (a.inst == "NICER"),
    ]:
        res, (coef, cov, _r) = detail(a, 3, m)
        print("systematic", res, coef[-1], np.sqrt(cov[-1, -1]))


def zsample():
    l = pd.read_csv("ztf.csv")
    return l[l.status == "ok"].copy()


def zfit(g, channel="flux", lag=0, rotation=0, injection=0):
    # Scale to a common fractional wave with g,r intercepts per field and calendar year.
    # Apply exactly the same target scales to blank/control apertures.
    scale = g.groupby("fid").flux.transform("median").to_numpy()
    y = g[channel].to_numpy() / scale + injection
    sig = g.err.to_numpy() / scale
    # A 3% floor accommodates calibration variation and seeing mismatch.
    e = np.hypot(sig, 0.03)
    w = 1 / e**2
    theta = (
        2 * np.pi * (optical((g.bmjd.to_numpy() - 55849) * DAY) - lag / P + rotation)
    )
    H = np.array([np.cos(theta), np.sin(theta)]).T
    N = pd.get_dummies(g.fid + 10 * g.field + 100000 * g.year, dtype=float).to_numpy()

    # Partial out the field-band baselines from both wave and observations.
    def clean(mat):
        return mat - N @ ((N.T * w) @ mat / (N.T @ w)[:, None])

    r = clean(y[:, None])[:, 0]
    Q = clean(H)
    cov = np.linalg.inv((Q.T * w) @ Q)
    b = cov @ (Q.T @ (w * r))
    amp = np.linalg.norm(b)
    delay = np.arctan2(b[1], b[0]) * P / (2 * np.pi)
    residual = r - Q @ b
    night = np.unique(g.filefracday // 1000000, return_inverse=True)[1]
    score = np.zeros((night.max() + 1, 2))
    np.add.at(score, night, Q * (w * residual)[:, None])
    jack = cov @ (score.T @ score) @ cov * len(score) / (len(score) - 1)

    def error(d):
        return np.sqrt(max(d @ jack @ d, d @ cov @ d))

    unit = b / amp
    da = error(unit)
    dt = error(np.array([-unit[1], unit[0]])) * P / (2 * np.pi * amp)
    return np.array([amp, da, delay, dt, np.sum(w * (r * r - residual**2))])


def zbench(g):
    g = g[g.year < 2022]
    rng = np.random.default_rng(80491)
    science = zfit(g)
    i = np.unique(g.filefracday // 1000000, return_inverse=True)[1]
    null = np.array(
        [zfit(g, rotation=rng.random(i.max() + 1)[i])[-1] for _ in range(512)]
    )
    phase = optical((g.bmjd.to_numpy() - 55849) * DAY)

    def test(delta):
        a = (phase - delta / P) * 2 * np.pi
        pulse = 0.14 * np.cos(a) + 0.032 * np.sin(2 * a + 0.55)
        return zfit(g, "blank", injection=pulse)

    offsets = rng.uniform(-80, 80, 256)
    recovered = np.array([test(dt) for dt in offsets])
    print(
        "early",
        len(g),
        len(np.unique(i)),
        science.round(4),
        "exceed",
        sum(null >= science[-1]),
        "injections",
        sum(
            (np.abs(recovered[:, 2] - offsets) < 0.1 * P)
            & (recovered[:, -1] > np.quantile(null, 0.99))
        ),
        np.percentile(abs(recovered[:, 2] - offsets), [50, 90]).round(2),
    )
    return (
        abs(science[2]) < 0.1 * P
        and science[0] > 3 * science[1]
        and sum(null >= science[-1]) <= 5
    )


def profile(lo, hi):
    v = pd.read_csv("visits.csv", dtype={"obs": str})
    with np.load("folds.npz") as f:
        z = np.stack([f[k] for k in v.obs[(v.bmjd >= lo) & (v.bmjd < hi)]])
    e, n = z.sum(0)[:2]
    return n / e, np.sqrt(n + 1) / e


def shift(lo=59600, hi=59700):
    # Relative pulse translation, allowing band-integrated amplitude and baseline changes.
    from scipy.optimize import least_squares

    a, e = profile(lo, hi)
    b, r = profile(60630, 60670)

    def residual(x):
        shift, scale, bg = x
        model = np.fft.irfft(
            np.fft.rfft(a) * np.exp(-2j * np.pi * np.arange(B // 2 + 1) * shift / P),
            n=B,
        )
        return (b - bg - scale * model) / np.hypot(
            r, scale * np.roll(e, round(shift * B / P))
        )

    fit = least_squares(residual, [-10, 0.9, 0])
    assert fit.success
    base = least_squares(lambda u: residual([0, *u]), [0.9, 0])
    return (
        fit.x[0],
        float(np.linalg.inv(fit.jac.T @ fit.jac)[0, 0] ** 0.5),
        2 * fit.cost,
        2 * base.cost,
    )


def shifts(g):
    a, b = g.iloc[-4], g.iloc[-1]
    delta = []
    for key in ("oc", "soft", "hard", "left", "right", "h2"):
        err = "err" if key == "oc" else key + "_err"
        size = P / 2 if key == "h2" else P
        delta.append(
            ((b[key] - a[key] + size / 2) % size - size / 2, np.hypot(a[err], b[err]))
        )
    return np.array(delta)


def forecast_sensitivity(g):
    """Retrospective checks. No new fit to any held-out clock coefficients."""
    train, late = g.iloc[:-4], g.tail(4)
    nic = train[train.inst == "NICER"]
    floor = uncertainty(train)
    w = 1 / (nic.err.to_numpy()**2 + floor**2)
    t = late.mjd.to_numpy()[-1]
    # Preserve early-fit correlations but scale the shape error to the
    # published marginal f-double-dot error. Do not shrink our alignment noise.
    cov = measure(train, 3, floor=floor)[1]
    proxy = abs(TO_DD) * np.sqrt(cov[3, 3])
    v = predict(train, [t])["S3"][1][0, 0]
    common = 1 / w.sum()
    narrow = np.sqrt((v - common) * (1.4 / proxy)**2 + common)
    print("X-ray fddot uncertainty, proxy vs rescaled forecast s", proxy, np.sqrt(v), narrow)
    np.testing.assert_allclose([proxy, np.sqrt(v), narrow], [3.119, 9.779, 4.479], atol=.001)
    for epoch, df in [(53009.889943753, 5e-12), (EPOCH, 5e-13)]:
        u = (nic.mjd.to_numpy() - epoch) * DAY
        z = (t - epoch) * DAY
        # Half the last printed unit per coefficient, one at a time.
        shifts = [P * delta * (z**j - np.average(u**j, weights=w))
                  for j, delta in enumerate([df, 5e-20/2, 5e-30/6], start=1)]
        print("rounding, epoch and maximum shifts (s)", epoch, np.round(shifts, 3))

    # Use the same late blocks, fixed phase window opposite the bright pulse.
    obs = pd.read_csv("visits.csv", dtype={"obs": str})
    obs = obs[(obs.instrument == "NICER") & (obs.counts > 0) & (obs.bmjd > 59200)]
    phase = (np.arange(B) + .5) / B
    off = (phase > .68) & (phase < .95)
    rows = []
    obs = obs.sort_values("bmjd")
    with np.load("folds.npz") as f:
        for _, group in obs.groupby((obs.bmjd.diff() > 30).cumsum()):
            d, n, _, _, _, dq, nq, _ = sum(f[o] for o in group.obs)
            peak = [(np.argmax(np.fft.irfft(np.fft.rfft(n / d)[:k+1], n=4096))
                     / 4096 + .5/B) * P for k in (1, 2, 7)]
            rows.append([n[off].sum()/d[off].sum(), nq[off].sum()/dq[off].sum(), *peak])
    rows = np.array(rows)
    print("off pulse counts/s raw, screened; peak seconds H=1/2/7", rows.round(3))
    np.testing.assert_allclose(rows[:, 0], [.357, 2.089, .617, .227], atol=.001)
    np.testing.assert_allclose(rows[:, 2], late.oc, atol=P/8192)
    subset = g.drop(late.index[1])
    gain = results(subset, log=False)
    dg = [np.sum(gain[k+"2"][0] - gain[k+"3"][0]) for k in ("X", "opt", "S")]
    dd = detail(combined(subset, campaigns(pn=True)))[0][0]
    print("omit Oct 2022, gains X opt S and joint fddot", np.round([*dg, dd], 3))
    np.testing.assert_allclose([*dg, dd], [1.84, 16.08, -50.19, -4.07], atol=.006)
    q = campaigns(quiet=True)
    for early, end in ((train, g.iloc[-1]), (train, q.iloc[-1]), (q.iloc[:-4], q.iloc[-1])):
        predictions = predict(early, [end.mjd])
        print("published X-ray, optical residuals s",
              [round(float(end.oc - predictions[k][0][0]), 3) for k in ("S3", "opt3")])


def phase_budget(g):
    """Contrast two campaigns. Their common early alignment cancels."""
    late = g.tail(4)
    train = g.iloc[:-4]
    measure_var = late.err.to_numpy() ** 2 + uncertainty(train) ** 2
    d = np.array([-1.0, 0.0, 0.0, 1.0])
    forecasts = predict(train, late.mjd)
    lag, cov = forecasts["opt3"]
    base = np.sqrt((d*d) @ measure_var)
    shape = np.sqrt(d @ cov @ d)

    # Estimate shape uncertainty a second way, removing whole optical years.
    a = pd.read_csv("optical.csv")
    block = np.floor((a.bmjd - EPOCH) / 365.25)
    changes = []
    for k in np.unique(block):
        keep = a[block != k]
        b = solve(basis(keep.bmjd), keep.delay.to_numpy(),
                  np.hypot(keep.stat.to_numpy(), 0.014 * P))[0]
        changes.append(d @ basis(late.mjd) @ b)
    jack = np.std(changes) * np.sqrt(len(changes) - 1)

    # Test all four dates against constant lag, allowing a free common zero.
    w = np.linalg.inv(cov + np.diag(measure_var))
    y = late.oc.to_numpy() - lag
    r = y - (w @ y).sum() / w.sum()
    return [d @ y, base, shape, jack, np.hypot(base, max(shape, jack)), r @ w @ r]


def relative(g, days):
    """Optical minus local X-ray phase, assigning each image only once."""
    c = g[g.inst == "NICER"].reset_index(drop=True)
    z = zsample()
    dr = np.abs(c.mjd.to_numpy()[None, :] - z.bmjd.to_numpy()[:, None])
    near = dr.argmin(axis=1)
    rows = []
    floor = uncertainty(g[g.mjd < 59200])
    for start, end in [(len(c) - 4, len(c) - 1), (len(c) - 1, len(c))]:
        ok = (dr.min(axis=1) <= days) & (near >= start) & (near < end)
        a, j = z[ok], near[ok]
        lag = c.oc.to_numpy()[j]
        err = np.hypot(floor, c.err.to_numpy()[j])
        dt, se = zfit(a, lag=lag)[2:4]
        # Correlate all frames sharing a NICER phase. Fold differences on the circle.
        changes = []
        for k in np.unique(j):
            step = err * (j == k)
            diff = zfit(a, lag=lag + step)[2] - zfit(a, lag=lag - step)[2]
            changes.append(((diff + P/2) % P - P/2) / 2)
        rows.append([len(a), dt, np.hypot(se, np.linalg.norm(changes))])
    return np.array(rows)


def drift_checks(g):
    budget = phase_budget(g)
    print("2024 minus 2022, measurement / optical shape / year JK / total, four-date chi²", budget)
    np.testing.assert_allclose(budget, [-10.802, 3.935, 3.526, 3.408, 5.284, 4.577], atol=.002)
    with np.load("folds.npz") as f:
        dates, n, x, y = f["nicer_long"].T
    assert len(n) == 12 and np.all(np.diff(dates) > 0)
    np.testing.assert_equal(n[-4:], [27944, 39388, 28739, 32982])
    dt = np.arctan2(y, x) * P / (2 * np.pi)
    np.testing.assert_allclose(dt[-4:], [98.866, 96.804, 96.153, 88.612], atol=.001)
    print("unbinned long-GTI lags, endpoint change", dt, dt[-1] - dt[-4])
    for days, expected in [(30, [-7.53, 25.14]), (60, [-2.05, 21.85]), (90, [-5.57, 18.04])]:
        rows = relative(g, days)
        delta = [rows[1, 1] - rows[0, 1], np.hypot(*rows[:, 2])]
        np.testing.assert_allclose(delta, expected, atol=.006)
        print("optical−X-ray within", days, "days, N, lag, error, change", rows, delta)


def zcompare(g, channel="flux", verbose=True):
    t = (g.bmjd.to_numpy() - EPOCH) * DAY
    scales = g[g.year <= 2021].groupby("fid").flux.median()
    weights = g.fid.map(scales).to_numpy()
    e = np.hypot(g.err.to_numpy() / weights, 0.03)
    y = g[channel].to_numpy() / weights
    old = (g.year <= 2021).to_numpy()
    stage = np.select([old, g.year <= 2023], [0, 1], default=2)
    # One shared resampling unit per observing night, including early
    # calibration nights. Fractional scales are held fixed.
    group = np.unique(g.fid + 10 * g.field + 100000 * g.year, return_inverse=True)[1]
    nights, nid = np.unique(g.filefracday // 1000000, return_inverse=True)
    weights = 1 / e**2
    rng = np.random.default_rng(958)
    nblock = 512
    multi = np.ones((1 + nblock, len(nights)))
    for era in np.unique(stage):
        j = np.unique(nid[stage == era])
        multi[1:, j] = rng.multinomial(len(j), np.full(len(j), 1 / len(j)), nblock)
    scores = {}
    for k, (p, _) in predict(campaigns().query("mjd<59200"), g.bmjd.to_numpy()).items():
        phase = 2 * np.pi * (optical(t) - p / P)
        raw = np.column_stack([y, np.cos(phase), np.sin(phase)])
        # Each bootstrap refits every intercept and transfers the early
        # sine and cosine to the two later eras without refitting them.
        totals = np.empty((len(multi), 3))
        for i, counts in enumerate(multi):
            w = counts[nid] * weights
            mass = np.bincount(group, weights=w)
            offsets = np.array([np.bincount(group, weights=w * z) for z in raw.T]).T
            centered = raw - offsets[group] / np.maximum(mass[group, None], 1e-25)
            Y = centered[:, 0]
            H = centered[:, 1:]
            A = H[old].T * w[old]
            b = np.linalg.solve(A @ H[old], A @ Y[old])
            totals[i] = np.bincount(stage, weights=w * (Y - H @ b) ** 2, minlength=3)
        scores[k] = totals
        if verbose:
            print("optical score", k, totals[0].round(2))
    for family in ("X", "opt", "S"):
        gain = scores[family + "2"] - scores[family + "3"]
        if verbose:
            print(
                "gain",
                family,
                gain[0, 1:].sum().round(2),
                np.percentile(gain[1:, 1:].sum(1), [16, 84]).round(2),
            )
    return scores


def zsummary(x):
    for label, d in [
        ("early", x[x.year < 2022]),
        ("mid", x[x.year.between(2022, 2023)]),
        ("late", x[x.year >= 2024]),
        ("all", x),
    ]:
        print(
            label,
            len(d),
            d.fid.value_counts().to_dict(),
            (d.filefracday // 1000000).nunique(),
        )
        print(
            "fit rows target, aperture, star, blank",
            np.array([zfit(d, k) for k in ("flux", "ap", "star", "blank")]).round(4),
        )
        print("g/r", np.array([zfit(d[d.fid == i]) for i in (1, 2)]).round(3))
    return zcompare(x)


def aliases(g):
    floor = uncertainty(g[g.mjd < 59200])
    cost = []
    for i in np.flatnonzero(g.mjd.diff() > 365):
        for s in (-1, 1):
            h = g.copy()
            h.iloc[i:, h.columns.get_loc("oc")] += s * P
            cost.append(measure(h, 3, False, floor)[2])
    return np.array(cost)


def harmonic(late=False, quiet=False, remove=None):
    from scipy.optimize import minimize

    v = pd.read_csv("visits.csv", dtype={"obs": str})
    v = v[
        (v.instrument.isin(["ACIS", "NICER"]))
        & (v.counts > 0)
        & (v.bmjd < (62000 if late else 59200))
    ].sort_values("bmjd")
    v["campaign"] = (v.bmjd.diff() > 30).cumsum()
    v = v[v.campaign != remove] if remove is not None else v
    with np.load("folds.npz") as f:
        h = np.array([f[k][6 if quiet else 1] for k in v.obs])
    k = 2j * np.pi * np.arange(1, 8)
    waves = h @ np.exp(np.outer((np.arange(B) + 0.5) / B, k))
    u = (v.bmjd.to_numpy() - EPOCH) / 3652.5
    A = np.array([u, u * u, u**3]).T

    def obj(b):
        rot = np.exp(-np.outer(A @ b / P, k)) * waves
        z = rot.sum(0)
        grad = rot.T @ A * (-k[:, None] / P)
        return -2 * np.sum(abs(z) ** 2) / h.sum(), -4 * (z.conj() @ grad).real / h.sum()

    fit = minimize(obj, np.zeros(3), jac=True, method="BFGS", tol=1e-6)
    assert np.linalg.norm(fit.jac) < 1e-3
    return DD + TO_DD * fit.x[2] / 1000, -fit.fun, fit.x


def stress(g, p):
    for late in [False, True]:
        old = harmonic(late)[0]
        delete = np.array(
            [harmonic(late, remove=i)[0] for i in range(17 if late else 13)]
        )
        print(
            "coherence sensitivity",
            late,
            round(old, 3),
            np.round(
                [delete.min(), delete.max(), np.std(delete) * np.sqrt(len(delete) - 1)],
                2,
            ),
            "quiet",
            round(harmonic(late, True)[0], 3),
        )
        assert abs(old - (0.918 if late else -8.272)) < 0.005
    a = combined(g, p)
    for off in [False, True]:
        for data in (g, campaigns(quiet=True)):
            floor = uncertainty(data.iloc[:16])
            b, c, stat, _ = measure(data, 3, off, floor)
            print(
                "ACIS + HRC + NICER",
                off,
                "cubic vs quadratic",
                round(stat, 2),
                round(measure(data, 2, off, floor)[2], 2),
                "fddot",
                round(DD + b[3] * TO_DD, 3),
                round(abs(TO_DD) * np.sqrt(c[3, 3]), 3),
            )
    for x in [a, combined(g, p, False)]:
        slopes = (
            pd.get_dummies(x.inst, drop_first=True, dtype=float).to_numpy()
            * ((x.mjd.to_numpy() - EPOCH) / 365.25)[:, None]
        )
        print("per-series slopes", detail(x, 3, slopes)[0].round(3))
    print("single-cycle slips", aliases(g).round(1))
    print(
        "drop a campaign",
        np.percentile(
            [detail(a.drop(i))[0][0] for i in a.index[a.inst != "optical"]], [0, 100]
        ),
    )
    print(
        "two 2024 groups", campaigns(split=True).tail(2)[["mjd", "oc", "err"]].round(4)
    )
    print("pn", p[["mjd", "oc", "err", "control_snr"]].round(3))
    high = 0.0144 * P
    a.loc[a.inst != "optical", "err"] = np.hypot(
        pd.concat([g, p], ignore_index=True).err.to_numpy(), high
    )
    print("historical RMS as floor", detail(a)[0], detail(a, 2)[0])
    late = g.tail(4)
    for k, (pr, cov) in predict(g.iloc[:16], late.mjd).items():
        delta = late.oc.to_numpy() - pr
        print(
            k,
            "last / forecast error",
            round(
                delta[-1]
                / np.sqrt(
                    cov[-1, -1] + late.err.iloc[-1] ** 2 + uncertainty(g.iloc[:16]) ** 2
                ),
                2,
            ),
            "score at historical floor",
            round(np.sum(delta**2 / (late.err.to_numpy() ** 2 + high**2)), 2),
        )
    with np.load("folds.npz") as f:
        v = pd.read_csv("visits.csv", dtype={"obs": str})
        for lo, hi in [(59600, 59700), (60630, 60670)]:
            d, n, b = np.stack([f[k] for k in v.obs[v.bmjd.between(lo, hi)]]).sum(0)[:3]
            angle = 2 * np.pi * (np.arange(B) + 0.5) / B
            print(
                lo,
                "extreme hard subtraction",
                np.angle(((n - b) / d) @ np.exp(1j * angle)) * P / (2 * np.pi),
            )
    print(
        "GR-only scale",
        (3.53737e-16 / ((96 / 5) * (2 * np.pi) ** (8 / 3) * F ** (11 / 3))) ** 0.6
        / 4.92549e-6,
        "separation (km, 1 solar mass)",
        (1.3271244e20 / (2 * np.pi * F) ** 2) ** (1 / 3) / 1000,
    )


def audit():
    import json

    v = pd.read_csv("visits.csv", dtype={"obs": str})
    assert v.obs.nunique() == len(v) == 52 and (v.counts == 0).sum() == 4
    assert v.counts.sum() == 491195
    with np.load("folds.npz") as archive:
        assert set(archive.files) == set(v.loc[v.counts > 0, "obs"]) | {"nicer_long"}
        for r in v[v.counts > 0].itertuples():
            arr = archive[r.obs]
            assert arr.shape == (8, B) and np.isfinite(arr).all() and arr.min() >= 0
            assert arr[1].sum() == r.counts and np.all(arr[3:5] <= arr[1])
            assert np.all(arr[6] <= arr[1]) and np.all(arr[5] <= arr[0] + 1e-6)
            assert r.instrument != "NICER" or r.timezero == -1
            assert len(json.loads(r.files)) >= 2
            for digest in json.loads(r.files).values():
                assert len(bytes.fromhex(digest)) == 32
    # Guard the sign of the model transformation, including the optical cubic.
    times = np.array([52225.0, 59686.0, 60655.0])
    np.testing.assert_allclose(
        known(times, 2) + (times - EPOCH) * DAY * (F - 0.003110224829) * P,
        printed(times, 2, "opt"),
        atol=1e-6,
    )
    # Check the full trial rather than just the duration of the published clock.
    z = np.loadtxt("benchmark.csv", delimiter=",")
    assert z.shape == (351, 21) and np.min(np.diff(z[:, 0])) >= 49.999
    benchmark()
    # A translated wave must produce a positive shift in the phase convention.
    phases = (np.arange(B) + 0.5) / B
    y = 500 * (1 + 0.5 * np.cos(2 * np.pi * (phases - 0.20)))
    assert abs(phasor(y, np.ones(B))[0] - 0.20 * P) < 1e-9
    # The target positions were selected independently of their fluxes.
    d = pd.read_csv("ztf.csv")
    assert len(d) == d.expid.nunique() == 891
    assert np.all(
        d.groupby(pd.cut(d.year, [2017, 2021, 2023, 2026])).size().to_numpy()
        == [356, 207, 328]
    )
    assert d.loc[d.status == "edge", "expid"].tolist() == [
        100947461,
        188519731,
        212949894,
    ]
    valid = zsample()
    assert len(valid) == 888 and valid.pixels.str.fullmatch("[0-9a-f]{64}").all()
    assert valid.pixels.nunique() == len(valid)
    assert zbench(valid[valid.expid != 76818079])  # as available at the initial gate
    assert zbench(valid)
    print("Offline archive and signal checks passed.")


def month_check(x):
    month = x.filefracday // 10**8
    dropped = np.array([zfit(x[month != m])[2] for m in month.unique()])
    sigma = dropped.std() * np.sqrt(len(dropped) - 1)
    return dropped, sigma


def optical_checks():
    g = zsample()
    eras = [g[g.year < 2022], g[g.year.between(2022, 2023)], g[g.year >= 2024]]
    assert [len(x) for x in eras] == [355, 205, 328]
    color = np.array([zfit(x[x.fid == 1])[2] - zfit(x[x.fid == 2])[2] for x in eras])
    print("ZTF g minus r phase seconds", color)
    np.testing.assert_allclose(color, [-12.10, 20.50, -6.02], atol=.01)
    fits = np.array([zfit(x) for x in eras])
    np.testing.assert_allclose(
        fits[:, :4],
        [
            [0.1488, 0.0140, -8.4306, 4.7353],
            [0.1289, 0.0239, 13.0337, 10.9546],
            [0.1321, 0.0181, -11.8148, 7.1807],
        ],
        atol=0.00015,
    )
    for band in ("star", "blank"):
        assert zfit(g, band)[-1] < 1
    err = fits[:, 3].copy()
    for i, x in enumerate(eras):
        dropped, sigma = month_check(x)
        print(
            "Leave-month-out delays (range and jackknife error)",
            np.round([dropped.min(), dropped.max(), sigma], 3),
        )
        err[i] = max(err[i], sigma)
    print("Late minus middle (s)", fits[2, 2] - fits[1, 2], np.hypot(*err[1:]))
    print(
        "Annual sensitivity (year, amplitude, amplitude error, delay, delay error, gain)"
    )
    for year, x in g.groupby("year"):
        print(year, zfit(x).round(3))
    s = zsummary(g)
    print("Aperture sensitivity, same score weights")
    t = zcompare(g, "ap")
    for key, val, alt in (
        ("X", 4.41, -4.40),
        ("opt", 5.08, -0.41),
        ("S", -3.03, -15.27),
    ):
        for scores, ref in ((s, val), (t, alt)):
            gain = scores[key + "2"] - scores[key + "3"]
            assert abs(gain[0, 1:].sum() - ref) < 0.011


def main():
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--audit", action="store_true")
    args = parser.parse_args()
    if args.audit:
        audit()
    g = campaigns()
    p = campaigns(pn=True)
    assert (len(g), len(p)) == (20, 5)
    assert g.mjd.is_monotonic_increasing and g.coverage.min() > 0.82
    np.testing.assert_allclose(
        g.tail(4).oc, [99.503, 97.563, 96.805, 88.701], atol=0.001
    )
    np.testing.assert_allclose(
        campaigns(split=True).tail(2).oc, [88.983, 88.548], atol=0.001
    )
    assert g.iloc[-4:].n.sum() == 173652
    assert abs(uncertainty(g.iloc[:16]) - 2.76655) < 0.0001
    train = g[g.mjd < 59200]
    forecast(g)
    forecast_sensitivity(g)
    for key, expected in {
        "X2": [90.97, 89.79, 88.38, 83.0, 82.73],
        "X3": [97.66, 98.19, 98.81, 101.10, 101.21],
        "opt2": [90.82, 89.61, 88.18, 82.63, 82.36],
        "opt3": [95.33] * 5,
        "S2": [94.06, 93.52, 92.83, 89.88, 89.72],
        "S3": [100.43, 101.65, 103.08, 108.39, 108.64],
    }.items():
        np.testing.assert_allclose(predict(train)[key][0], expected, atol=0.006)
    scores = results(g)
    for k, delta in zip(["X", "opt", "S"], [9.47, 23.46, -50.24], strict=True):
        gain = scores[k + "2"][0] - scores[k + "3"][0]
        assert gain[-1] < 0 and abs(gain.sum() - delta) < 0.01
    print("background sensitivity")
    results(campaigns(quiet=True))
    print("phase changes", shifts(g).round(3))
    np.testing.assert_allclose(
        shifts(g)[:, 0],
        [-10.802, -10.845, -10.613, -11.081, -10.527, -11.101],
        atol=0.002,
    )
    drift_checks(g)
    print("profile translation", shift())
    assert abs(shift()[0] + 11.19) < 0.01
    assert aliases(g).min() > 1025 and len(aliases(g)) == 12
    np.testing.assert_allclose(check_pn(g, p)[:, 1], [7.861, 2.762], atol=0.001)
    a = combined(g, p)
    assert len(a) == 87
    np.testing.assert_allclose(detail(a)[0], [-4.177, 1.099, 83.198], atol=0.002)
    np.testing.assert_allclose(sensitivity(a), [-6.047, -3.628, 2.135], atol=0.002)
    assert abs(wobble(a)[0] - 83.009) < 0.002
    stats(g, p)
    stress(g, p)
    optical_checks()
    print(
        "PASS · timing, competing forecasts, ground photometry, instrument and physical checks."
    )


if __name__ == "__main__":
    main()
