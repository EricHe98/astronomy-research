"""Predictions for the unopened red spectra, with a full covariance per clock."""

import json
from pathlib import Path

import pandas as pd
from orbit import BAY, PE, PR, fit, np, rv
from scipy.optimize._numdiff import approx_derivative


def errors(a):
    return np.where(a.split.to_numpy() < 15, 5.0, 1.0)


def predict(a, t):
    m = {}
    for key, p, anch in [
        ("short", PE, False),
        ("long", PR, False),
        ("eclipse", PE, True),
        ("free", None, False),
    ]:
        u, g, j = fit(a.bjd.to_numpy(), a.split.to_numpy(), errors(a), p=p, anchor=anch)

        def f(x):
            z = u.copy()
            if key == "eclipse":
                from orbit import ephem

                z = ephem(PE, *x)
            else:
                z[0 if p is None else 1 : 5] = x
            return abs(rv(t, z))

        x = u[2:5] if anch else u[0 if p is None else 1 : 5]
        assert np.allclose(f(x), abs(rv(t, u)))
        h = approx_derivative(f, x, abs_step=1e-6)
        cov = h @ np.linalg.inv(j.T @ j) @ h.T
        m[key] = dict(
            params=u.tolist(), train=float(g @ g), forecast=f(x).tolist(), cov=cov.tolist()
        )
    m["published"] = dict(params=BAY, forecast=abs(rv(t, BAY)).tolist())
    return m


def early():
    a = pd.read_csv("velocities.csv")
    return a[(a.start < 60000) & (a.target == "S1510A")]


if __name__ == "__main__":
    from archive import bjd, roster

    r = roster().query("t_min>60000")
    t = bjd((r.t_min + r.t_exptime / 172800).to_numpy()) - 2400000
    info = predict(early(), t)
    for k, y in info.items():
        print(k, np.round(y["params"], 5), np.round(y["forecast"], 2))
    Path("forecast.json").write_text(
        json.dumps(dict(id=r.id.tolist(), time=t.tolist(), model=info), indent=1, allow_nan=False)
        + "\n"
    )
