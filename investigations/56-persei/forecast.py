"""Freeze sky and line-of-scan predictions using only the early ledger."""

import json
import numpy as np
from calibrate import ROOT, read, phi, YEAR, REF, plate, noise, reference, forecast
from orbit import Fit, relative, predict, gravity
from physical import constrained

DATE = 52264.54


def straight(d, accel=False):
    x = plate(d)
    if accel:
        x = np.c_[x, phi(d) * (0.5 * ((d.mjd.to_numpy() - REF) / YEAR) ** 2)[:, None]]
    return x


def solve(d, x, s=0):
    w = noise(d)
    return np.linalg.lstsq(x / w[:, None], (d.al.to_numpy() - s) / w, rcond=None)[0]


def paper(d):
    return -np.sum(phi(d) * reference(d.mjd.to_numpy()), axis=1)


def pack(sol):
    c, p, b, q = sol
    return dict(
        cost=c,
        elements=p.tolist(),
        coeff=b.tolist(),
        derived=q.tolist(),
        GO9072=relative([DATE], sol)[0].tolist(),
    )


def unpack(a):
    return (a["cost"], *[np.array(a[k]) for k in ("elements", "coeff", "derived")])


def lock():
    d = read("early")
    f = Fit(d)
    results = f.search()
    best = results[0]
    others = [x for x in results if abs(x[1][0] - best[1][0]) > 0.05]
    modes = dict(free=best, alias=others[0])
    for mass in [0.40, 0.443, 0.50, 0.53, 0.6, 0.8]:
        modes[str(mass)] = constrained(f, best, mass)
    baselines = dict(
        linear=solve(d, plate(d)),
        acceleration=solve(d, straight(d, True)),
        published_shape=solve(d, np.c_[plate(d), paper(d)], gravity(d)),
    )
    return dict(
        epoch=DATE,
        orbit={k: pack(z) for k, z in modes.items()},
        baselines={k: b.tolist() for k, b in baselines.items()},
    )


def apply(d, a):
    ans = {}
    for k, b in a["baselines"].items():
        if k == "published_shape":
            y = np.c_[plate(d), paper(d)] @ b + gravity(d)
        else:
            y = straight(d, k == "acceleration") @ b
        ans[k] = y
    for k, m in a["orbit"].items():
        sol = unpack(m)
        ans[k] = plate(d) @ sol[2][:5] + predict(d, sol)
    return ans


def controls(a):
    sol = unpack(a["orbit"]["free"])
    return np.array(
        [forecast(d, predict(d, sol)) for sid, d in read("field").groupby("source_id")]
    )


if __name__ == "__main__":
    a = lock()
    print(a["orbit"]["free"], a["baselines"])
    print("field maximum", controls(a).max())
    # Print the recomputation only. Never rewrite the original prediction.
    print(json.dumps(a, indent=2, allow_nan=False))
