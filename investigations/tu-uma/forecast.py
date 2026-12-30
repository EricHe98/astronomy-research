"""Predict the 1991 sky position using only the later Gaia crossings."""

import numpy as np, pandas as pd
from sky import YEAR, ROOT, read, plate, phi, REF
from motion import L1, L2, Orbit, sini, apparent
from calibrate import HIP_EPOCH, pos, diff

MASS = [None, 0.55, 0.7, 1.2, 1.4, 1.98]


def fit_at(model, mass=None, m1=0.60, hemi=0):
    if mass is None:
        return model.fit(hemi=hemi)
    s = sini(mass, m1, model.orbit)
    if s > 1 + 1e-10:
        raise ValueError("Below timing mass function minimum")
    return model.fit(np.arcsin(min(s, 1.0)), hemi)


def blocks(d, span=YEAR / 2):
    t = d.mjd.values
    k = np.floor((t - REF) / span)
    return [d[k != j] for j in np.unique(k)]


def jk(x):
    x = np.asarray(x)
    return np.cov(x.T, ddof=0) * (len(x) - 1)


def ensembles(d, orbit=L2, mass=None, hemi=0):
    return [fit_at(Orbit(z, orbit=orbit), mass, hemi=hemi) for z in blocks(d)]


def absolute(fit, orbit=L2):
    _, i, node, b, _ = fit
    return pos(b) + b[4] * apparent([HIP_EPOCH], orbit, i, node)[0]


def forecast(d):
    rows = []
    for name, orbit in [("L2", L2), ("L1", L1)]:
        m = Orbit(d, orbit=orbit)
        for mass in MASS:
            for hemi in (1, -1):
                fit = fit_at(m, mass, hemi=hemi)
                draws = ensembles(d, orbit, mass, hemi)
                sig = np.sqrt(np.diag(jk([absolute(z, orbit) for z in draws])))
                a = m.describe(fit)
                vec = diff(m, fit)
                rows.append(
                    [
                        name,
                        hemi,
                        "free" if mass is None else str(mass),
                        *a,
                        *vec,
                        np.linalg.norm(vec),
                        *sig,
                    ]
                )
    return pd.DataFrame(
        rows,
        columns="timing hemi fixed linear cost i node parallax mass axis rms east north norm jk_e jk_n".split(),
    )


def hip_test(d, u, cal):
    # Compare the scans against the same straight Gaia extrapolation. Match
    # finite Hipparcos sampling for each forecast, including parallax leakage.
    b = Orbit(d).zero[1]
    a = phi(u)
    t = (u.mjd.values - HIP_EPOCH) / YEAR
    A = np.c_[a, a * t[:, None]]
    w = 1.3 * u.err.values
    X = A / w[:, None]
    inv = np.linalg.pinv(X) / w[None, :]
    cov = np.linalg.inv(X.T @ X) + np.diag([1.0, 1.0, 0.4**2, 0.4**2])
    obs = inv @ (u.al.values - plate(u) @ b)

    def predict(fit, orbit):
        _, i, node, c, _ = fit
        sky = c[4] * apparent(u.mjd.values, orbit, i, node)
        return inv @ (plate(u) @ (c - b) + np.sum(a * sky, axis=1))

    rows = []
    for name, orbit in [("L2", L2), ("L1", L1)]:
        m = Orbit(d, orbit=orbit)
        for mass in MASS:
            for hemi in (1, -1):
                fit = fit_at(m, mass, hemi=hemi)
                draws = ensembles(d, orbit, mass, hemi)
                S = jk([predict(z, orbit) for z in draws])
                pred = predict(fit, orbit)
                r = (obs - pred)[:2]
                total = cov[:2, :2] + S[:2, :2]
                score = lambda q: np.sqrt(r @ np.linalg.solve(q, r))
                stressed = total + np.eye(2) * cal**2
                rows.append(
                    [
                        name,
                        hemi,
                        "free" if mass is None else str(mass),
                        *pred,
                        *np.sqrt(np.diag(total)),
                        np.linalg.norm(r),
                        score(total),
                        score(stressed),
                    ]
                )
    return (
        obs,
        np.sqrt(np.diag(cov)),
        pd.DataFrame(
            rows,
            columns="model hemi fixed east north mu_e mu_n se sn residual stat conservative".split(),
        ),
    )


def calibration_floor(df):
    d = df[df.used]
    return max(np.percentile(d[x + "_same"], 84) for x in ["low", "high"])


if __name__ == "__main__":
    result = forecast(read("target"))
    print(result.round(4).to_string(index=False))
    result.to_csv(
        ROOT / "prediction.csv", lineterminator="\n", index=False, float_format="%.9g"
    )
