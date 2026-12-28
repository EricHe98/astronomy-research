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


def campaigns(nice_only=False, quiet=False):
    v = pd.read_csv("visits.csv")
    v = v[v.counts > 0].sort_values("bmjd")
    if nice_only:
        v = v[v.instrument == "NICER"]
    out = []
    with np.load("folds.npz") as f:
        for _, g in v.groupby((v.bmjd.diff() > 30).cumsum()):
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
