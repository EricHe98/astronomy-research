"""Held-out early dates. Joint draws preserve clock and shape correlations."""

import json
from pathlib import Path

import numpy as np
from calibrate import center, early
from forecast import predict
from scipy.optimize import minimize_scalar
from scipy.special import logsumexp

F = Path(__file__).with_name("predictions.json")


def arrays(d, forecasts, m=13, seed=725, lag=10.0):
    return {
        k: predict(d.t.to_numpy(), d.expTime.to_numpy(), v, m, seed, lag)
        for k, v in forecasts.items()
    }


def loss(y, x):
    # Project out the same filter means for every draw, a common fixed
    # nuisance subspace. Fit one nonnegative amplitude OUTSIDE the integral.
    dot = x @ y
    power = np.einsum("ij,ij->i", x, x)

    def cost(a):
        h = a * dot - 0.5 * a * a * power
        return -2 * (logsumexp(h) - np.log(len(h)))

    z = minimize_scalar(cost, bounds=(0.0, 3.0), method="bounded")
    assert z.success
    return (-float(z.fun), float(z.x)) if z.fun < 0 else (0.0, 0.0)


def assess(d, templates):
    g = d.filterID.to_numpy()
    s = d.s.to_numpy()
    y = center(d.y, s, g) / s
    out = {}
    for k, p in templates.items():
        x = center(p, s, g) / s
        gain, amp = loss(y, x)
        mean = x.mean(0)
        z = (mean @ y) / np.linalg.norm(mean)
        out[k] = dict(gain=gain, scale=amp, mean_z=float(z), mean_gain=float(max(0, z) ** 2))
    return out


def evaluate(d, f, **kw):
    p = arrays(d, f, **kw)
    base = assess(d, p)
    delete = {}
    for j in sorted(d.season.unique()):
        m = d.season.to_numpy() != j
        s = assess(d[m], {k: u[:, m] for k, u in p.items()})
        delete[int(j)] = {k: s["quadratic"]["gain"] - v["gain"] for k, v in s.items()}
    return dict(n=len(d), nights=d.night.nunique(), fit=base, drop=delete)


if __name__ == "__main__":
    from obtain import ps

    f = json.loads(F.read_text())
    print(json.dumps(evaluate(early(ps("J0526")), f), indent=2))
