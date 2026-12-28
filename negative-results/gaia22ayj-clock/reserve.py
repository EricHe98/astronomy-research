"""Prospective scoring of the early Gaia visits conditional on late G shape."""

import json
from itertools import product

import numpy as np
import pandas as pd
from model import BASE, HERE, RATE, RATES, basis, clock


def nodes(o, k, size=7):
    u = np.array(o["grid"][k][0][:2])
    v, U = np.linalg.eigh(o["uncertainty"][k]["cov"])
    root = U[:, v > 0] * np.sqrt(v[v > 0])
    z, w = np.polynomial.hermite_e.hermegauss(size)
    for ix in product(range(size), repeat=root.shape[1]):
        yield u + root @ z[list(ix)], np.prod(w[list(ix)] / np.sqrt(2 * np.pi))


def group(t):
    return np.cumsum(np.r_[0, np.diff(t) > 1])


def predict(d, o, key, h=2, size=7, split=58119.0, floor=0.15):
    t, y = d.t.to_numpy(), d.mag.to_numpy()
    err = np.hypot(d.magerr.to_numpy(), floor)
    late = t >= split
    assert late.sum() >= 12 and (~late).sum() >= 12
    y0, s = y[~late], err[~late]
    # Hold the entire pre-2018 block aside. Each quadrature node learns a new
    # G shape in the overlap. No early visit fits the phase, level or amplitude.
    curves, variances, weights, loglikes = [], [], [], []
    for (x, q), weight in nodes(o, key, size):
        p = BASE + 0.001 * x
        phase = clock(t, x, q)
        a = basis(phase, d.exptime.to_numpy(), p, h)
        X = a[late] / err[late, None]
        z = y[late] / err[late]
        u = np.linalg.lstsq(X, z, rcond=None)[0]
        cov = np.linalg.inv(X.T @ X) * max(1, np.sum((z - X @ u) ** 2) / (len(z) - len(u)))
        # Predictive uncertainty includes correlated shape errors for the full
        # vector, with a single mean and one pair of coefficients per harmonic.
        H = a[~late]
        pred = H @ u
        V = H @ cov @ H.T + np.diag(s * s)
        loglikes.append(
            np.log(weight)
            - 0.5 * (np.linalg.slogdet(V)[1] + (y0 - pred) @ np.linalg.solve(V, y0 - pred))
        )
        weights.append(weight)
        variances.append(np.diag(V) - s * s)
        # Store a compact trig polynomial so a common phase scramble for the
        # two clocks can be scored without repeated fitting.
        cc = [np.full(len(H), u[0])]
        for k in range(1, h + 1):
            i = 2 * k - 1
            cc.extend(
                (H[:, i] * u[i] + H[:, i + 1] * u[i + 1], H[:, i] * u[i + 1] - H[:, i + 1] * u[i])
            )
        curves.append(np.column_stack(cc))
    means = np.average(curves, axis=0, weights=weights)
    active = [0, *range(1, 2*h, 2)]  # zero phase: constant and cosines
    estimate = means[:, active].sum(axis=1)
    mu = np.asarray(curves)[:, :, active].sum(axis=2)
    sd = np.sqrt(np.average(variances + (mu - estimate) ** 2, axis=0, weights=weights))
    return means, estimate, sd, np.logaddexp.reduce(loglikes)


def gain(d, o, split=58119.0, h=2, size=7, floor=0.15, reps=4096):
    pred = {k: predict(d, o, k, h, size, split, floor) for k in RATES}
    a = d[d.t < split]
    e = np.hypot(a.magerr.to_numpy(), floor)
    b = group(a.t.to_numpy())
    w = 1 / (e**2 * np.bincount(b)[b])
    y = a.mag.to_numpy()
    loss = {k: w * (y - v[1]) ** 2 for k, v in pred.items()}
    delta = loss["steady"] - loss["reported"]
    vals = {k: round(float(v.sum()), 5) for k, v in loss.items()}
    out = {
        "n_early": len(a),
        "n_late": len(d) - len(a),
        "n_groups": int(max(b) + 1),
        "score": vals,
        "gain": float(delta.sum()),
        "logratio": pred["reported"][3] - pred["steady"][3],
        "scale_sensitivity": {k: float(np.median(v[2])) for k, v in pred.items()},
    }
    out["deletions"] = {str(j): delta[a.season.to_numpy() != j].sum() for j in a.season.unique()}
    if reps:
        r = np.random.default_rng(1420).random((reps, max(b) + 1))[:, b]
        shift = basis(r, 0, BASE, h)

        def costs(k):
            ypred = np.einsum("ijk,jk->ij", shift, pred[k][0])
            return np.sum(w * (ypred - y) ** 2, axis=1)

        null = costs("steady") - costs("reported")
        out.update(
            beaten_by=int(sum(null >= delta.sum() - 1e-9)),
            draws=reps,
            null99=np.percentile(null, 99),
        )
    return out


def summary(d, o):
    for kw in [{}, {"size": 1}, {"size": 13}, {"floor": 0.30}, {"h": 3}, {"split": 58204.0}]:
        print(kw, json.dumps(gain(d, o, **kw), default=float), flush=True)


def simulate(z, g, o, n=256):
    """Cadence-conditional false selections, using the frozen forecast widths."""
    from inject import inject
    from model import Fit, mesh

    y = inject(
        Fit(
            pd.concat(
                [z, g.assign(oid=0, filtercode="G", night=np.floor(g.t - 0.5).astype(int) + 100000)]
            )
        ),
        n,
    )
    a = g.t.to_numpy() < 58119
    s = Fit(z)
    x = mesh()[0]
    qs = np.array([0.0, RATE])
    scores = s.grid(x, qs, y[: len(z)])
    t, dt, e = g.t.to_numpy(), g.exptime.to_numpy(), np.hypot(g.magerr.to_numpy(), 0.15)
    b = group(t[a])
    w = 1 / (e[a] ** 2 * np.bincount(b)[b])
    yg = y[len(z) :].T
    losses = []
    for col, k in enumerate(["steady", "reported"]):
        j = scores[:, col, :].argmin(axis=0)
        assert np.all((j > 0) & (j < len(x) - 1))
        l, m, r = [scores[j + i, col, np.arange(3 * n)] for i in (-1, 0, 1)]
        best = x[j] + 0.025 * (l - r) / (l - 2 * m + r)
        pred = np.zeros_like(yg[:, a])
        for (u, q), weight in nodes(o, k):
            p = (best + u - o["grid"][k][0][0])[:, None]
            X = basis(clock(t, p, q), dt, BASE + 0.001 * p)
            L = X[:, ~a] / e[~a, None]
            beta = np.linalg.pinv(L) @ (yg[:, ~a] / e[~a])[:, :, None]
            pred += weight * (X[:, a] @ beta)[:, :, 0]
        losses.append(((yg[:, a] - pred) ** 2) @ w)
    delta = losses[0] - losses[1]
    observed = gain(g, o, reps=0)["gain"]
    for k, label in enumerate(["steady", "reported", "moving_spots"]):
        d = delta[k * n : (k + 1) * n]
        print(
            label,
            "positive",
            sum(d > 0),
            "at least observed",
            sum(d >= observed),
            "gain percentiles",
            np.percentile(d, [5, 50, 95]),
        )


if __name__ == "__main__":
    d = pd.read_csv(HERE / "gaia.csv")
    o = json.loads((HERE / "forecast.json").read_text())
    summary(d, o)
    from calibrate import photometry
    from model import setup
    from obtain import TARGET

    z = setup(photometry(*next(iter(TARGET.items()))))
    simulate(z[~z.event], d, o)
